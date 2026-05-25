# ============================================================
# LASSO risk model (Discovery) + External validation (GSE68465)
# EcoTyper adverse-state markers -> Univariate Cox -> LASSO Cox
# Base plots only (no ggplot/patchwork/gridGraphics/ggplotify)
# ============================================================

options(stringsAsFactors = FALSE)

# ---------------------------
# Auto install packages
# ---------------------------
AUTO_INSTALL <- TRUE
req_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (!AUTO_INSTALL) stop("Missing package: ", pkg)
    install.packages(pkg, dependencies = TRUE)
  }
}

req_pkg("data.table")
req_pkg("survival")
req_pkg("glmnet")
req_pkg("timeROC")

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(glmnet)
  library(timeROC)
})

# ---------------------------
# Parameters (edit here)
# ---------------------------
BASE_DIR <- "C:/Users/JY/Desktop/LC_eco/Lasso"

# discovery
DISCOVERY_OUTPUT_DIR <- file.path(BASE_DIR, "Discovery/DiscoveryOutput")
DISCOVERY_CLIN_FILE  <- file.path(BASE_DIR, "Discovery/lung_cancer_gpl570_combat_intersect_EcoTyper_annotation.csv")
DISCOVERY_EXPR_FILE  <- file.path(BASE_DIR, "Discovery/lung_cancer_gpl570_combat_intersect_for_EcoTyper.txt")

# validation (GSE68465)
VAL_DIR       <- file.path(BASE_DIR, "validation/GSE68465")
VAL_CLIN_FILE <- file.path(VAL_DIR, "GSE68465_annotation.txt")
VAL_EXPR_FILE <- file.path(VAL_DIR, "GSE68465.txt")

# output
OUT_DIR <- file.path(BASE_DIR, "LassoRiskModel_FigS8_Discovery_GSE68465")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# adverse state definition (discovery only): HR>1 & FDR<cutoff
STATE_FDR_CUTOFF <- 0.05
# BH-FDR scope: "global" or "celltype"
STATE_FDR_SCOPE  <- "global"

# marker genes per (celltype,state)
TOP_N_MARKERS_PER_STATE <- 100

# univariate Cox gene filter in discovery
UNI_COX_P_CUTOFF <- 0.05

# glmnet
N_FOLDS  <- 10
SET_SEED <- 20260123

# ROC time points (months) -> 1/3/5 years
ROC_TIMES_MONTHS <- c(12, 36, 60)

# glmnet Cox requires time>0
DROP_NONPOSITIVE_TIME <- TRUE
TIME_EPS <- 1e-3

# impute NA using discovery(train) gene medians
IMPUTE_BY_DISCOVERY_MEDIAN <- TRUE

# KM cutoff mode:
# "discovery_median" -> BOTH cohorts use discovery median
# "cohort_median"    -> each cohort uses its own median
RISK_CUTOFF_MODE <- "discovery_median"

# plot output dpi
DPI <- 300

# ---------------------------
# Helpers
# ---------------------------
safe_filename <- function(x) gsub('[<>:"/\\\\|?*]', "_", x)

normalize_GSE68465_id <- function(ids) {
  ids <- as.character(ids)
  ids <- gsub("\\.", "-", ids)
  out <- vapply(ids, function(z) {
    if (!grepl("^GSE68465", z)) return(z)
    sp <- strsplit(z, "-", fixed = TRUE)[[1]]
    if (length(sp) >= 4) paste(sp[1:4], collapse = "-") else z
  }, FUN.VALUE = character(1))
  out
}

# save base plot in pdf/png/tiff (LZW)
save_base_3fmt <- function(draw_fun, out_prefix, width = 6, height = 5, dpi = 300) {
  # pdf
  pdf(paste0(out_prefix, ".pdf"), width = width, height = height)
  draw_fun()
  dev.off()

  # png
  png(paste0(out_prefix, ".png"), width = width, height = height, units = "in", res = dpi)
  draw_fun()
  dev.off()

  # tiff (LZW)
  tiff(paste0(out_prefix, ".tiff"), width = width, height = height, units = "in", res = dpi, compression = "lzw")
  draw_fun()
  dev.off()
}

# -------- robust clinical reader ----------
read_clinical_any <- function(path, cohort_name = "cohort") {
  dt <- fread(path, data.table = FALSE, check.names = TRUE)

  nms0 <- names(dt)
  nms  <- tolower(nms0)

  # ---- ID column ----
  pick_col <- function(cands_lower) {
    hit <- which(nms %in% cands_lower)
    if (length(hit) > 0) return(nms0[hit[1]])
    return(NA_character_)
  }

  id_col <- pick_col(c("sampleid","id","submitter_id","barcode","bcr_patient_barcode","patient_id"))
  if (is.na(id_col)) {
    # sometimes first col is ID / rowname-like
    id_col <- nms0[1]
  }

  ids_raw  <- as.character(dt[[id_col]])
  ids_norm <- normalize_GSE68465_id(ids_raw)

  # ---- TIME column (months preferred) ----
  time_col <- pick_col(c("overall.survival.month","overall.survival.months","overall_survival_month","os_month","os_months"))
  if (is.na(time_col)) {
    time_col <- pick_col(c("overall.survival.time","os.time","os_time","time","survival_time"))
  }

  # If still NA: try days_to_death/last_contact_days_to
  if (is.na(time_col)) {
    dd_col <- pick_col(c("death_days_to","days_to_death"))
    lc_col <- pick_col(c("last_contact_days_to","days_to_last_follow_up","last_follow_up_days_to","days_to_last_followup"))
    if (!is.na(dd_col) || !is.na(lc_col)) {
      dd <- if (!is.na(dd_col)) suppressWarnings(as.numeric(dt[[dd_col]])) else rep(NA_real_, nrow(dt))
      lc <- if (!is.na(lc_col)) suppressWarnings(as.numeric(dt[[lc_col]])) else rep(NA_real_, nrow(dt))
      # use death days if exists else last contact
      time_days <- ifelse(!is.na(dd), dd, lc)
      # convert to months
      time_months <- time_days / 30.4375
      dt$.__time_months__ <- time_months
      time_col <- ".__time_months__"
    }
  }

  if (is.na(time_col)) stop(sprintf("[%s] Cannot find survival time column.", cohort_name))

  time <- suppressWarnings(as.numeric(dt[[time_col]]))

  # ---- STATUS column (IMPORTANT: prioritize overall.survival.status) ----
  status_col <- pick_col(c("overall.survival.status","overall.survival","overall_survival_status","vital_status","os_status","status"))
  # DO NOT accidentally pick DSS/DFI/PFI if OS status exists
  if (is.na(status_col)) {
    # only if OS status really absent, fallback to something else
    status_col <- pick_col(c("event","os_event","death_event"))
  }

  if (is.na(status_col)) stop(sprintf("[%s] Cannot find survival status column.", cohort_name))

  status_raw <- dt[[status_col]]

  # parse event
  parse_event <- function(x) {
    if (is.numeric(x) || is.integer(x)) {
      v <- suppressWarnings(as.numeric(x))
      v <- ifelse(is.na(v), NA_real_, v)
      # assume 1=event,0=censor
      return(as.integer(v == 1))
    } else {
      s <- tolower(trimws(as.character(x)))
      ev <- rep(NA_integer_, length(s))
      ev[s %in% c("dead","deceased","death","died","1","true","yes")] <- 1L
      ev[s %in% c("alive","living","0","false","no")] <- 0L
      # if still NA, use regex hint
      idx_na <- which(is.na(ev) & !is.na(s) & nchar(s) > 0)
      if (length(idx_na) > 0) {
        ev[idx_na] <- as.integer(grepl("dead|deceas|died|death", s[idx_na]))
      }
      return(ev)
    }
  }

  event <- parse_event(status_raw)

  df <- data.frame(
    SampleID = ids_norm,
    time     = time,
    event    = event,
    Cohort   = cohort_name,
    stringsAsFactors = FALSE
  )

  # clean NA
  df <- df[!is.na(df$SampleID) & !is.na(df$time) & !is.na(df$event), , drop = FALSE]

  # glmnet requires time>0
  n_bad <- sum(df$time <= 0, na.rm = TRUE)
  if (n_bad > 0) {
    if (DROP_NONPOSITIVE_TIME) {
      warning(sprintf("[%s] Found %d samples with time<=0; removing them.", cohort_name, n_bad))
      df <- df[df$time > 0, , drop = FALSE]
    } else {
      warning(sprintf("[%s] Found %d samples with time<=0; set them to %g.", cohort_name, n_bad, TIME_EPS))
      df$time[df$time <= 0] <- TIME_EPS
    }
  }

  # ---- diagnostics (CRITICAL) ----
  s_show <- tolower(trimws(as.character(status_raw)))
  s_tab  <- sort(table(s_show), decreasing = TRUE)
  message(sprintf("[%s] Clinical parsed. ID_col=%s; time_col=%s; status_col=%s; N=%d; events=%d",
                  cohort_name, id_col, time_col, status_col, nrow(df), sum(df$event, na.rm = TRUE)))
  message(sprintf("[%s] Top status values: %s",
                  cohort_name,
                  paste(names(s_tab)[1:min(6, length(s_tab))], as.integer(s_tab[1:min(6, length(s_tab))]), sep=":", collapse=" | ")))

  # If GSE68465 has 0 events -> STOP (avoid silent wrong plots)
  if (grepl("GSE68465", cohort_name, ignore.case = TRUE) && sum(df$event, na.rm = TRUE) == 0) {
    stop(sprintf("[%s] event is ALL 0 after parsing. This means status column was not parsed correctly. status_col=%s; unique_status=%s",
                 cohort_name, status_col, paste(head(unique(s_show), 10), collapse = ",")))
  }

  df
}

# ---------------------------
# State files helpers
# ---------------------------
find_state_assignments <- function(dir0) {
  files <- list.files(dir0, pattern = "state_assignment\\.(csv|txt)$", recursive = TRUE, full.names = TRUE)
  if (length(files) == 0) stop("No state_assignment.csv/txt found under: ", dir0)
  files
}

infer_celltype_from_path <- function(f) {
  parts <- strsplit(gsub("\\\\", "/", f), "/")[[1]]
  idx <- which(parts == "DiscoveryOutput")
  if (length(idx) == 1 && idx + 1 <= length(parts)) return(parts[idx + 1])
  basename(dirname(f))
}

read_state_assignment <- function(f) {
  sa <- fread(f, data.table = FALSE, check.names = TRUE)
  nms0 <- names(sa)
  nms  <- tolower(nms0)

  # common variants
  id_col <- nms0[which(nms %in% c("id","sampleid","sample","barcode","patient","x1","v1"))[1]]
  st_col <- nms0[which(nms %in% c("state","stateid","cluster","x2","v2"))[1]]

  # fallback: try find by partial match
  if (is.na(id_col) || is.na(st_col)) {
    id_col2 <- nms0[grep("id", nms)][1]
    st_col2 <- nms0[grep("state", nms)][1]
    if (!is.na(id_col2)) id_col <- id_col2
    if (!is.na(st_col2)) st_col <- st_col2
  }

  if (is.na(id_col) || is.na(st_col)) {
    # fallback: take last two cols
    if (ncol(sa) >= 2) {
      id_col <- nms0[ncol(sa) - 1]
      st_col <- nms0[ncol(sa)]
    } else {
      stop("Cannot parse state_assignment file columns: ", f)
    }
  }

  out <- data.frame(
    ID    = as.character(sa[[id_col]]),
    State = as.character(sa[[st_col]]),
    stringsAsFactors = FALSE
  )
  out$ID <- normalize_GSE68465_id(out$ID)
  out
}

# ---------------------------
# Adverse states (Discovery): Cox + BH-FDR
# ---------------------------
infer_adverse_states_by_cox_fdr <- function(clin_discovery, state_files) {
  res_list <- list()

  for (f in state_files) {
    ct <- infer_celltype_from_path(f)
    sa <- read_state_assignment(f)

    df <- merge(
      clin_discovery[, c("SampleID", "time", "event")],
      sa[, c("ID", "State")],
      by.x = "SampleID", by.y = "ID", all = FALSE
    )
    if (nrow(df) < 20) next

    states <- sort(unique(df$State))
    for (s in states) {
      df$in_state <- as.integer(df$State == s)
      if (length(unique(df$in_state)) < 2) next
      fit <- try(coxph(Surv(time, event) ~ in_state, data = df), silent = TRUE)
      if (inherits(fit, "try-error")) next
      sm <- summary(fit)
      hr <- as.numeric(sm$coefficients[,"exp(coef)"][1])
      p  <- as.numeric(sm$coefficients[,"Pr(>|z|)"][1])

      res_list[[length(res_list) + 1]] <- data.frame(
        CellType = ct, State = s, N = nrow(df), HR = hr, P = p,
        stringsAsFactors = FALSE
      )
    }
  }

  res <- rbindlist(res_list, fill = TRUE)
  if (nrow(res) == 0) stop("No valid Cox results from state_assignment files.")

  if (STATE_FDR_SCOPE == "celltype") {
    res$FDR <- ave(res$P, res$CellType, FUN = function(x) p.adjust(x, method = "BH"))
  } else {
    res$FDR <- p.adjust(res$P, method = "BH")
  }

  res$Adverse <- (res$HR > 1) & (res$FDR <= STATE_FDR_CUTOFF)
  res[order(res$CellType, res$FDR, res$P), ]
}

# ---------------------------
# Collect marker genes of adverse states
# ---------------------------
find_gene_info_files <- function(dir0) {
  files <- list.files(dir0, pattern = "_gene_info\\.csv$", recursive = TRUE, full.names = TRUE)
  if (length(files) == 0) stop("No *_gene_info.csv found under: ", dir0)
  files
}

collect_marker_genes <- function(discovery_dir, adverse_tbl, top_n = 100) {
  gene_files <- find_gene_info_files(discovery_dir)
  bad_map <- adverse_tbl[adverse_tbl$Adverse == TRUE, c("CellType", "State")]
  bad_map$CellType <- as.character(bad_map$CellType)
  bad_map$State <- as.character(bad_map$State)

  all_markers <- list()
  for (gf in gene_files) {
    ct <- infer_celltype_from_path(gf)
    bad_states <- bad_map$State[bad_map$CellType == ct]
    if (length(bad_states) == 0) next

    gi <- fread(gf, data.table = FALSE, check.names = TRUE)
    if (!all(c("Gene","State") %in% names(gi))) next
    gi$Gene  <- as.character(gi$Gene)
    gi$State <- as.character(gi$State)
    if (!("MaxFC" %in% names(gi))) gi$MaxFC <- NA_real_

    sub <- gi[gi$State %in% bad_states, , drop = FALSE]
    if (nrow(sub) == 0) next

    sub$MaxFC <- suppressWarnings(as.numeric(sub$MaxFC))
    sub <- sub[order(sub$State, -sub$MaxFC), , drop = FALSE]
    if (!is.null(top_n)) {
      sub <- sub[ave(seq_len(nrow(sub)), sub$State, FUN = seq_along) <= top_n, , drop = FALSE]
    }

    sub$CellType <- ct
    all_markers[[length(all_markers) + 1]] <- sub[, c("CellType","State","Gene","MaxFC")]
  }

  mk <- rbindlist(all_markers, fill = TRUE)
  if (nrow(mk) == 0) stop("No marker genes extracted (adverse states empty or naming mismatch).")
  mk
}

# ---------------------------
# Expression subset reader
# supports:
#   - genes as rows, samples as columns
#   - samples as rows, genes as columns
# GSE68465 IDs normalization supported
# ---------------------------
read_expression_subset <- function(expr_file, genes_needed, samples_needed, cohort_name = "cohort") {
  message(sprintf("[%s] Reading expression matrix (subset)...", cohort_name))
  dt <- fread(expr_file, data.table = TRUE, check.names = FALSE)

  first_col  <- colnames(dt)[1]
  first_vals <- as.character(dt[[1]][1:min(5, nrow(dt))])

  # normalize samples_needed if GSE68465-like
  samples_needed_norm <- normalize_GSE68465_id(samples_needed)

  looks_like_samples_in_rows <- all(grepl("^GSM\\d+$", first_vals)) || all(grepl("^GSE68465", normalize_GSE68465_id(first_vals)))

  if (looks_like_samples_in_rows) {
    # rows = samples, columns = genes
    sample_id_col <- first_col
    dt[[sample_id_col]] <- normalize_GSE68465_id(as.character(dt[[sample_id_col]]))

    dt <- dt[dt[[sample_id_col]] %in% samples_needed_norm, ]
    keep_genes <- intersect(colnames(dt), genes_needed)
    if (length(keep_genes) == 0) stop(sprintf("[%s] No needed genes found in columns.", cohort_name))

    sub <- dt[, c(sample_id_col, keep_genes), with = FALSE]
    mat <- as.matrix(sub[, -1, with = FALSE])
    rownames(mat) <- sub[[sample_id_col]]
    storage.mode(mat) <- "double"
    return(mat) # samples x genes
  } else {
    # rows = genes, columns = samples
    gene_col <- first_col
    dt[[gene_col]] <- as.character(dt[[gene_col]])

    keep_rows <- dt[[gene_col]] %in% genes_needed
    if (!any(keep_rows)) stop(sprintf("[%s] No needed genes found in rows.", cohort_name))
    sub <- dt[keep_rows, ]

    # normalize sample columns to GSE68465-..-01A style for matching
    col_raw <- colnames(sub)
    sample_cols_raw <- setdiff(col_raw, gene_col)
    sample_cols_norm <- normalize_GSE68465_id(sample_cols_raw)

    # choose columns whose normalized name is in needed
    keep_idx <- which(sample_cols_norm %in% samples_needed_norm)
    if (length(keep_idx) < 10) {
      stop(sprintf("[%s] Too few matched samples columns (%d). Check expression colnames vs clinical SampleID.",
                   cohort_name, length(keep_idx)))
    }

    use_cols_raw  <- sample_cols_raw[keep_idx]
    use_cols_norm <- sample_cols_norm[keep_idx]

    sub_num <- sub[, c(gene_col, use_cols_raw), with = FALSE]
    for (cc in use_cols_raw) sub_num[[cc]] <- suppressWarnings(as.numeric(sub_num[[cc]]))

    # collapse duplicated genes
    if (anyDuplicated(sub_num[[gene_col]]) > 0) {
      sub2 <- sub_num[, lapply(.SD, mean, na.rm = TRUE), by = gene_col, .SDcols = use_cols_raw]
      setnames(sub2, gene_col, "Gene")
      mat_gxs <- as.matrix(sub2[, ..use_cols_raw])
      rownames(mat_gxs) <- sub2$Gene
    } else {
      mat_gxs <- as.matrix(sub_num[, ..use_cols_raw])
      rownames(mat_gxs) <- sub_num[[gene_col]]
    }

    storage.mode(mat_gxs) <- "double"
    mat <- t(mat_gxs) # samples x genes
    rownames(mat) <- use_cols_norm
    return(mat)
  }
}

calc_gene_medians <- function(x) apply(x, 2, function(v) median(v, na.rm = TRUE))

impute_by_medians <- function(x, med) {
  for (g in colnames(x)) {
    v <- x[, g]
    if (anyNA(v)) {
      m <- med[[g]]
      if (!is.finite(m)) m <- median(v, na.rm = TRUE)
      v[is.na(v)] <- m
      x[, g] <- v
    }
  }
  x
}

align_to_training_features <- function(x_val, train_genes) {
  x_full <- matrix(NA_real_, nrow = nrow(x_val), ncol = length(train_genes))
  rownames(x_full) <- rownames(x_val)
  colnames(x_full) <- train_genes
  common <- intersect(colnames(x_val), train_genes)
  x_full[, common] <- x_val[, common, drop = FALSE]
  x_full
}

# ---------------------------
# Cox + LASSO
# ---------------------------
run_univariate_cox <- function(x_mat, clin_df) {
  common_ids <- intersect(rownames(x_mat), clin_df$SampleID)
  x <- x_mat[common_ids, , drop = FALSE]
  clin <- clin_df[match(common_ids, clin_df$SampleID), , drop = FALSE]
  y <- Surv(clin$time, clin$event)

  genes <- colnames(x)
  out <- data.frame(Gene = genes, HR = NA_real_, P = NA_real_)

  for (i in seq_along(genes)) {
    g <- genes[i]
    v <- x[, g]
    if (all(is.na(v)) || sd(v, na.rm = TRUE) == 0) next
    fit <- try(coxph(y ~ v), silent = TRUE)
    if (inherits(fit, "try-error")) next
    sm <- summary(fit)
    out$HR[i] <- as.numeric(sm$coefficients[,"exp(coef)"][1])
    out$P[i]  <- as.numeric(sm$coefficients[,"Pr(>|z|)"][1])
  }

  out <- out[order(out$P), ]
  out
}

fit_lasso_cox <- function(x_mat, clin_df) {
  common_ids <- intersect(rownames(x_mat), clin_df$SampleID)
  x <- x_mat[common_ids, , drop = FALSE]
  clin <- clin_df[match(common_ids, clin_df$SampleID), , drop = FALSE]

  bad <- which(!is.na(clin$time) & clin$time <= 0)
  if (length(bad) > 0) {
    if (DROP_NONPOSITIVE_TIME) {
      x <- x[-bad, , drop = FALSE]
      clin <- clin[-bad, , drop = FALSE]
    } else {
      clin$time[bad] <- TIME_EPS
    }
  }

  y <- Surv(clin$time, clin$event)

  set.seed(SET_SEED)
  cvfit <- cv.glmnet(x = x, y = y, family = "cox", alpha = 1, nfolds = N_FOLDS)

  coef_min <- as.matrix(coef(cvfit, s = "lambda.min"))
  sel <- which(coef_min[, 1] != 0)
  sel_df <- data.frame(Gene = rownames(coef_min)[sel], Coef = as.numeric(coef_min[sel, 1]))
  sel_df <- sel_df[order(-abs(sel_df$Coef)), ]

  list(cvfit = cvfit, selected = sel_df, x = x, clin = clin)
}

compute_risk <- function(cvfit, x) {
  rs <- as.numeric(predict(cvfit, newx = x, s = "lambda.min", type = "link"))
  names(rs) <- rownames(x)
  rs
}

# ---------------------------
# Plot panels (base; paper-like)
# ---------------------------
plot_km_base <- function(clin, risk, cohort_label, panel_letter, cutoff_value) {
  df <- clin
  df$risk <- risk[df$SampleID]
  df <- df[!is.na(df$risk), , drop = FALSE]

  df$RiskGroup <- ifelse(df$risk >= cutoff_value, "High riskscore", "Low riskscore")
  df$RiskGroup <- factor(df$RiskGroup, levels = c("High riskscore","Low riskscore"))

  fit <- survfit(Surv(time, event) ~ RiskGroup, data = df)
  sd0 <- survdiff(Surv(time, event) ~ RiskGroup, data = df)
  pval <- 1
  if (!is.null(sd0$chisq) && is.finite(sd0$chisq)) {
    pval <- 1 - pchisq(sd0$chisq, df = length(sd0$n) - 1)
  }

  cols <- c("red3", "steelblue")
  plot(fit, col = cols, lwd = 3, mark.time = TRUE,
       xlab = "Overall Survival", ylab = "Survival Proportion",
       main = cohort_label, cex.main = 1.8, cex.lab = 1.6, cex.axis = 1.4)

  legend("topright", legend = levels(df$RiskGroup), col = cols, lwd = 3, bty = "n", cex = 1.6)
  # mtext(panel_letter, side = 3, adj = 0, line = 0.2, font = 2, cex = 2.0)

  # ---- p-value text (不会再被左侧裁掉；p不会显示成0) ----
  ptxt <- paste0("p = ", format.pval(pval, digits = 3, eps = 1e-16))  # 小于1e-16会显示成 p < 1e-16
  usr  <- par("usr")

  text(
    x = usr[1] + 0.04 * diff(usr[1:2]),
    y = usr[3] + 0.06 * diff(usr[3:4]),
    labels = ptxt,
    adj = c(0, 0),   # 左下对齐！避免 “p =” 被截只剩 “= 3.7e-06”
    xpd = NA,        # 允许画到边距里（不再被plot区域裁剪）
    cex = 1.8
  )

  df[, c("SampleID","time","event","Cohort","risk","RiskGroup")]
}

compute_timeROC_safe <- function(clin, risk, times_months, cohort_name = "cohort") {
  df <- clin
  df$risk <- risk[df$SampleID]
  df <- df[!is.na(df$risk), , drop = FALSE]

  evn <- sum(df$event == 1, na.rm = TRUE)
  if (evn == 0) {
    warning(sprintf("[%s] Too few events for timeROC: events=0", cohort_name))
    return(list(roc = NULL, times = numeric(0), data = df))
  }

  tmax <- max(df$time, na.rm = TRUE)
  times_use <- times_months[times_months < tmax]
  if (length(times_use) == 0) {
    # pick a safe single time point
    times_use <- min(tmax * 0.7, times_months[1])
  }

  roc <- try(timeROC(T = df$time, delta = df$event, marker = df$risk,
                     cause = 1, times = times_use, iid = TRUE), silent = TRUE)
  if (inherits(roc, "try-error")) {
    warning(sprintf("[%s] timeROC failed: %s", cohort_name, as.character(roc)))
    return(list(roc = NULL, times = times_use, data = df))
  }

  list(roc = roc, times = times_use, data = df)
}

plot_timeROC_base <- function(roc_obj, times_use, cohort_label, panel_letter) {
  plot(0, 0, type = "n", xlim = c(0,1), ylim = c(0,1),
       xlab = "1-Specificity", ylab = "Sensitivity",
       main = paste("riskscore", cohort_label),
       cex.main = 1.8, cex.lab = 1.6, cex.axis = 1.4)
  abline(0, 1, lty = 2, col = "grey60", lwd = 2)
  # mtext(panel_letter, side = 3, adj = 0, line = 0.2, font = 2, cex = 2.0)

  if (is.null(roc_obj) || length(times_use) == 0) {
    legend("bottomright",
           legend = c("AUC of 1-year survival: NA", "AUC of 3-year survival: NA", "AUC of 5-year survival: NA"),
           col = c("steelblue","tomato","goldenrod"),
           lwd = 3, bty = "n", cex = 1.4)
    return(invisible(NULL))
  }

  cols <- c("steelblue", "tomato", "goldenrod")
  # draw curves
  for (i in seq_along(times_use)) {
    tt <- times_use[i]
    if (i == 1) {
      plot(roc_obj, time = tt, col = cols[i], lwd = 3)
    } else {
      plot(roc_obj, time = tt, add = TRUE, col = cols[i], lwd = 3)
    }
  }

  # legend: always show 1/3/5-year even if some times dropped
  # map time->label
  get_auc_label <- function(target_m) {
    if (!target_m %in% times_use) return(NA_real_)
    roc_obj$AUC[which(times_use == target_m)][1]
  }
  auc1 <- get_auc_label(12)
  auc3 <- get_auc_label(36)
  auc5 <- get_auc_label(60)

  legend("bottomright",
         legend = c(
           paste0("AUC of 1-year survival: ", ifelse(is.na(auc1), "NA", sprintf("%.3f", auc1))),
           paste0("AUC of 3-year survival: ", ifelse(is.na(auc3), "NA", sprintf("%.3f", auc3))),
           paste0("AUC of 5-year survival: ", ifelse(is.na(auc5), "NA", sprintf("%.3f", auc5)))
         ),
         col = cols, lwd = 3, bty = "n", cex = 1.4)
}

# ============================================================
# Main workflow
# ============================================================
message("1) Read discovery & validation clinical...")
clin_dis <- read_clinical_any(DISCOVERY_CLIN_FILE, cohort_name = "Discovery")
clin_val <- read_clinical_any(VAL_CLIN_FILE, cohort_name = "GSE68465")

fwrite(clin_dis, file.path(OUT_DIR, "clinical_discovery_cleaned.csv"))
fwrite(clin_val, file.path(OUT_DIR, "clinical_GSE68465_cleaned.csv"))

message("2) Define adverse states in discovery (Cox + BH-FDR)...")
state_files <- find_state_assignments(DISCOVERY_OUTPUT_DIR)
state_assoc <- infer_adverse_states_by_cox_fdr(clin_dis, state_files)
fwrite(state_assoc, file.path(OUT_DIR, "state_survival_association_discovery_all.csv"))

bad_states <- state_assoc[state_assoc$Adverse == TRUE, ]
message(sprintf("Adverse states (HR>1 & %s-FDR<%.2f): %d", STATE_FDR_SCOPE, STATE_FDR_CUTOFF, nrow(bad_states)))
if (nrow(bad_states) == 0) stop("No adverse states detected. Relax cutoff or check matching.")

message("3) Collect marker genes of adverse states...")
markers <- collect_marker_genes(DISCOVERY_OUTPUT_DIR, state_assoc, top_n = TOP_N_MARKERS_PER_STATE)
fwrite(markers, file.path(OUT_DIR, "adverse_state_marker_genes_detailed.csv"))
marker_genes <- unique(markers$Gene)
writeLines(marker_genes, file.path(OUT_DIR, "marker_genes_unique.txt"))
message(sprintf("Marker genes (unique): %d", length(marker_genes)))

message("4) Read discovery expression subset (marker genes)...")
x_dis0 <- read_expression_subset(DISCOVERY_EXPR_FILE, marker_genes, clin_dis$SampleID, cohort_name = "Discovery")
common_dis <- intersect(rownames(x_dis0), clin_dis$SampleID)
x_dis0 <- x_dis0[common_dis, , drop = FALSE]
clin_dis2 <- clin_dis[match(common_dis, clin_dis$SampleID), , drop = FALSE]
message(sprintf("Discovery matched samples: %d; matched genes: %d", nrow(x_dis0), ncol(x_dis0)))
if (ncol(x_dis0) < 5) stop("Discovery usable genes too few. Check gene naming consistency.")

# impute discovery
gene_medians_dis <- calc_gene_medians(x_dis0)
x_dis0 <- impute_by_medians(x_dis0, gene_medians_dis)

message("5) Univariate Cox on marker genes in discovery (p<=cutoff)...")
uni <- run_univariate_cox(x_dis0, clin_dis2)
fwrite(uni, file.path(OUT_DIR, "univariate_cox_marker_genes_discovery.csv"))
cand <- uni[!is.na(uni$P) & uni$P <= UNI_COX_P_CUTOFF, ]
fwrite(cand, file.path(OUT_DIR, safe_filename(sprintf("univariate_selected_p_le_%.2f.csv", UNI_COX_P_CUTOFF))))
message(sprintf("Univariate selected genes: %d", nrow(cand)))
if (nrow(cand) < 5) stop("Too few genes after univariate Cox. Consider relaxing UNI_COX_P_CUTOFF.")

genes_for_lasso <- cand$Gene
x_dis1 <- x_dis0[, genes_for_lasso, drop = FALSE]

message("6) LASSO Cox in discovery (glmnet, lambda.min)...")
lasso <- fit_lasso_cox(x_dis1, clin_dis2)
sel <- lasso$selected
fwrite(sel, file.path(OUT_DIR, "lasso_signature_genes_lambda.min.csv"))
message(sprintf("LASSO signature genes (non-zero @ lambda.min): %d", nrow(sel)))
if (nrow(sel) == 0) stop("No genes selected at lambda.min.")

risk_dis <- compute_risk(lasso$cvfit, lasso$x)
discovery_cutoff <- median(risk_dis, na.rm = TRUE)

message("7) Read GSE68465 expression subset (genes used for lasso input)...")
x_val_raw <- read_expression_subset(VAL_EXPR_FILE, genes_for_lasso, clin_val$SampleID, cohort_name = "GSE68465")
common_val <- intersect(rownames(x_val_raw), clin_val$SampleID)
x_val_raw <- x_val_raw[common_val, , drop = FALSE]
clin_val2 <- clin_val[match(common_val, clin_val$SampleID), , drop = FALSE]
message(sprintf("GSE68465 matched samples: %d; matched genes: %d", nrow(x_val_raw), ncol(x_val_raw)))

# align validation to training feature set
train_genes <- colnames(lasso$x)
x_val0 <- align_to_training_features(x_val_raw, train_genes)

# impute using training medians
if (IMPUTE_BY_DISCOVERY_MEDIAN) {
  med_train <- calc_gene_medians(lasso$x)  # already imputed
  x_val0 <- impute_by_medians(x_val0, med_train)
} else {
  # if not using training medians, do local impute
  x_val0 <- impute_by_medians(x_val0, calc_gene_medians(x_val0))
}

risk_val <- compute_risk(lasso$cvfit, x_val0)

# cutoff for KM
cutoff_dis <- discovery_cutoff
cutoff_val <- if (RISK_CUTOFF_MODE == "cohort_median") median(risk_val, na.rm = TRUE) else discovery_cutoff

# ============================================================
# Plot Figure S8 panels (A-F) - all base plots
# ============================================================
message("8) Plot Figure S8 panels (A-F)...")

# A: LASSO coefficient path
save_base_3fmt(
  draw_fun = function() {
    par(mar = c(5,5,3,2))
    plot(lasso$cvfit$glmnet.fit, xvar = "lambda", label = FALSE)
    mtext("", side = 3, adj = 0, line = 0.2, font = 2, cex = 2.0)
  },
  out_prefix = file.path(OUT_DIR, "FigS8_A_LASSO_path"),
  width = 8, height = 6, dpi = DPI
)

# B: CV curve
save_base_3fmt(
  draw_fun = function() {
    par(mar = c(5,5,3,2))
    plot(lasso$cvfit)
    mtext("", side = 3, adj = 0, line = 0.2, font = 2, cex = 2.0)
  },
  out_prefix = file.path(OUT_DIR, "FigS8_B_CV"),
  width = 8, height = 6, dpi = DPI
)

# C: KM discovery
km_dis_df <- NULL
save_base_3fmt(
  draw_fun = function() {
    par(mar = c(6, 6, 3, 2) + 0.1)
    km_dis_df <<- plot_km_base(lasso$clin, risk_dis, cohort_label = "discovery cohort", panel_letter = "C", cutoff_value = cutoff_dis)
  },
  out_prefix = file.path(OUT_DIR, "FigS8_C_KM_discovery"),
  width = 12, height = 9, dpi = DPI
)

# D: ROC discovery
roc_dis <- compute_timeROC_safe(lasso$clin, risk_dis, ROC_TIMES_MONTHS, cohort_name = "Discovery")
save_base_3fmt(
  draw_fun = function() {
    par(mar = c(5,5,3,2))
    plot_timeROC_base(roc_dis$roc, roc_dis$times, cohort_label = "discovery cohort", panel_letter = "D")
  },
  out_prefix = file.path(OUT_DIR, "FigS8_D_ROC_discovery"),
  width = 8, height = 6, dpi = DPI
)

# E: KM validation
km_val_df <- NULL
save_base_3fmt(
  draw_fun = function() {
    par(mar = c(6, 6, 3, 2) + 0.1)
    km_val_df <<- plot_km_base(clin_val2, risk_val, cohort_label = "validation cohort", panel_letter = "E", cutoff_value = cutoff_val)
  },
  out_prefix = file.path(OUT_DIR, "FigS8_E_KM_GSE68465"),
  width = 12, height = 9, dpi = DPI
)

# F: ROC validation
roc_val <- compute_timeROC_safe(clin_val2, risk_val, ROC_TIMES_MONTHS, cohort_name = "GSE68465")
save_base_3fmt(
  draw_fun = function() {
    par(mar = c(6, 6, 3, 2) + 0.1)
    plot_timeROC_base(roc_val$roc, roc_val$times, cohort_label = "validation cohort", panel_letter = "F")
  },
  out_prefix = file.path(OUT_DIR, "FigS8_F_ROC_GSE68465"),
  width = 8, height = 6, dpi = DPI
)

# Combined Figure S8 layout: (A C D) / (B E F)
save_base_3fmt(
  draw_fun = function() {
    op <- par(no.readonly = TRUE)
    par(mfrow = c(2,3), mar = c(4,4,2,1))

    plot(lasso$cvfit$glmnet.fit, xvar = "lambda", label = FALSE)
    mtext("", side = 3, adj = 0, line = 0.2, font = 2, cex = 2.0)

    km_dis_df_tmp <- plot_km_base(lasso$clin, risk_dis, cohort_label = "discovery cohort", panel_letter = "C", cutoff_value = cutoff_dis)

    plot_timeROC_base(roc_dis$roc, roc_dis$times, cohort_label = "discovery cohort", panel_letter = "D")

    plot(lasso$cvfit)
    mtext("", side = 3, adj = 0, line = 0.2, font = 2, cex = 2.0)

    km_val_df_tmp <- plot_km_base(clin_val2, risk_val, cohort_label = "validation cohort", panel_letter = "E", cutoff_value = cutoff_val)

    plot_timeROC_base(roc_val$roc, roc_val$times, cohort_label = "validation cohort", panel_letter = "F")

    par(op)
  },
  out_prefix = file.path(OUT_DIR, "Figure_S8_LASSO_A-F"),
  width = 14, height = 8, dpi = DPI
)

# ---------------------------
# Write outputs
# ---------------------------
message("9) Write outputs...")

risk_dis_df <- data.frame(SampleID = names(risk_dis), RiskScore = as.numeric(risk_dis))
risk_val_df <- data.frame(SampleID = names(risk_val), RiskScore = as.numeric(risk_val))

fwrite(risk_dis_df, file.path(OUT_DIR, "risk_score_discovery.csv"))
fwrite(risk_val_df, file.path(OUT_DIR, "risk_score_GSE68465.csv"))

if (!is.null(km_dis_df)) fwrite(km_dis_df, file.path(OUT_DIR, "KM_group_discovery.csv"))
if (!is.null(km_val_df)) fwrite(km_val_df, file.path(OUT_DIR, "KM_group_GSE68465.csv"))

auc_dis <- if (!is.null(roc_dis$roc)) data.frame(TimeMonths = roc_dis$times, AUC = roc_dis$roc$AUC) else data.frame(TimeMonths = ROC_TIMES_MONTHS, AUC = NA_real_)
auc_val <- if (!is.null(roc_val$roc)) data.frame(TimeMonths = roc_val$times, AUC = roc_val$roc$AUC) else data.frame(TimeMonths = ROC_TIMES_MONTHS, AUC = NA_real_)

fwrite(auc_dis, file.path(OUT_DIR, "timeROC_AUC_discovery.csv"))
fwrite(auc_val, file.path(OUT_DIR, "timeROC_AUC_GSE68465.csv"))

message("DONE. Outputs saved to:")
message(OUT_DIR)
