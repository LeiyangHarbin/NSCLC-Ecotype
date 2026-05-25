# ============================================================
# Ecotype x Treatment interaction analysis (GSE68465) - V5.1 FIXED
# Fix:
# 1) survminer::ggsurvplot crash "x$formula : symbol not subsettable"
#    Root cause: survfit/coxph call stores formula as SYMBOL (formula_obj)
#    Solution: overwrite fit$call[["formula"]] with real formula object + fit$formula
# 2) extract_stage_num replacement-length warnings -> rewritten using capture group
# 3) Keep manual logrank p (survdiff) for stability
# ============================================================

options(stringsAsFactors = FALSE)

# ------------------ 0) PATHS ------------------
ds <- "GSE68465"
base_dir <- "C:/Users/JY/Desktop/LUAD"
if (!dir.exists(base_dir)) {
  message("WARNING: base_dir not found, fallback to getwd(): ", getwd())
  base_dir <- getwd()
}

anno2_path   <- file.path(base_dir, ds, paste0(ds, "_annotation2.txt"))  # recommended
anno1_path   <- file.path(base_dir, ds, paste0(ds, "_annotation.txt"))   # optional
eco_csv_path <- file.path(base_dir, ds, "recovery", "Ecotypes", "ecotype_assignment.csv")

out_dir  <- file.path(base_dir, ds, "ecotype_treatment_interaction_v5_1")
plot_dir <- file.path(out_dir, "plots")
res_dir  <- file.path(out_dir, "results")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(res_dir,  recursive = TRUE, showWarnings = FALSE)

# ------------------ 1) SETTINGS ------------------
eco_levels <- paste0("E", 1:6)
eco_colors <- c(
  E1="#D6372E", E2="#FADD4B", E3="#70B460",
  E4="#E690C1", E5="#985EA8", E6="#A3A3A3"
)

# ggsurvplot palette: UNNAMED (order-match)
pal_ecotype_unnamed <- unname(eco_colors[eco_levels])

# treatment palette
pal_trt_named   <- c(No="#4C78A8", Yes="#F58518")
pal_trt_unnamed <- unname(pal_trt_named[c("No","Yes")])

DPI <- 300
MIN_N_WITHIN_ECOTYPE <- 8   # for KM TRT within each ecotype
LUMP_MIN_N <- 10            # rare cov levels -> Other
IMPUTE_MISSING_AGE <- TRUE
VERBOSE <- TRUE

log_msg <- function(...) {
  if (!VERBOSE) return(invisible(NULL))
  message(sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste(..., collapse=" ")))
}

# ------------------ 2) PACKAGES ------------------
pkgs <- c("data.table","dplyr","tidyr","ggplot2","survival","survminer","grid","gridExtra")
for (p in pkgs) if (!requireNamespace(p, quietly=TRUE)) install.packages(p, repos="https://cloud.r-project.org")
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(survival)
  library(survminer)
  library(grid)
  library(gridExtra)
})

# ------------------ 3) SAVE HELPERS ------------------
.tiff_type <- function() if (capabilities("cairo")) "cairo" else "windows"

save_plot <- function(p, out_base, width=7.2, height=5.2, dpi=DPI) {
  dir.create(dirname(out_base), recursive=TRUE, showWarnings=FALSE)
  
  # PNG / PDF
  ggsave(paste0(out_base, ".png"), plot=p, width=width, height=height, dpi=dpi)
  ggsave(paste0(out_base, ".pdf"), plot=p, width=width, height=height)
  
  # TIFF (LZW 压缩，出版常用)
  tiff(paste0(out_base, ".tiff"),
       width=width, height=height, units="in", res=dpi,
       compression="lzw", type=.tiff_type())
  print(p)
  dev.off()
  
  invisible(NULL)
}

save_ggsurvplot <- function(gsp, out_base, width=8.0, height=6.4, dpi=DPI) {
  if (!is.list(gsp) || is.null(gsp$plot)) {
    warning("save_ggsurvplot: invalid ggsurvplot object. class=", paste(class(gsp), collapse=","))
    return(invisible(NULL))
  }
  dir.create(dirname(out_base), recursive=TRUE, showWarnings=FALSE)
  
  # ---- plot only ----
  ggsave(paste0(out_base, "_plot.png"), plot=gsp$plot, width=width, height=height, dpi=dpi)
  ggsave(paste0(out_base, "_plot.pdf"), plot=gsp$plot, width=width, height=height)
  
  tiff(paste0(out_base, "_plot.tiff"),
       width=width, height=height, units="in", res=dpi,
       compression="lzw", type=.tiff_type())
  print(gsp$plot)
  dev.off()
  
  # ---- table only + combined ----
  if (!is.null(gsp$table) && inherits(gsp$table, "ggplot")) {
    
    ggsave(paste0(out_base, "_table.png"), plot=gsp$table, width=width, height=height*0.35, dpi=dpi)
    ggsave(paste0(out_base, "_table.pdf"), plot=gsp$table, width=width, height=height*0.35)
    
    tiff(paste0(out_base, "_table.tiff"),
         width=width, height=height*0.35, units="in", res=dpi,
         compression="lzw", type=.tiff_type())
    print(gsp$table)
    dev.off()
    
    g_comb <- gridExtra::arrangeGrob(gsp$plot, gsp$table, ncol=1, heights=c(2.2, 1.0))
    
    # combined PNG
    png(paste0(out_base, "_combined.png"), width=width*dpi, height=height*dpi, res=dpi)
    grid::grid.draw(g_comb)
    dev.off()
    
    # combined PDF
    pdf(paste0(out_base, "_combined.pdf"), width=width, height=height)
    grid::grid.draw(g_comb)
    dev.off()
    
    # combined TIFF
    tiff(paste0(out_base, "_combined.tiff"),
         width=width, height=height, units="in", res=dpi,
         compression="lzw", type=.tiff_type())
    grid::grid.draw(g_comb)
    dev.off()
  }
  
  invisible(NULL)
}


# ------------------ 4) UTILS ------------------

# ---- Drop covariates that have <2 non-NA unique values in the CURRENT df ----
filter_covs_for_df <- function(df, covs) {
  ok <- c()
  for (v in covs) {
    if (!(v %in% colnames(df))) next
    x <- df[[v]]
    if (all(is.na(x))) next
    
    if (is.numeric(x)) {
      if (length(unique(x[!is.na(x)])) >= 2) ok <- c(ok, v)
    } else {
      lv <- unique(as.character(x[!is.na(x)]))
      if (length(lv) >= 2) ok <- c(ok, v)
    }
  }
  ok
}

# Make sure kept covariates are proper factors (drop empty levels)
prep_covariates_for_cox <- function(df, covs_use) {
  for (v in covs_use) {
    if (!is.numeric(df[[v]])) df[[v]] <- droplevels(factor(df[[v]]))
  }
  df
}








canon <- function(x) gsub("[^a-z0-9]+", "", tolower(x))

pick_col <- function(df, candidates) {
  cn <- colnames(df)
  key <- canon(cn)
  for (cand in candidates) {
    i <- match(canon(cand), key)
    if (!is.na(i)) return(i)
  }
  return(NA_integer_)
}

to_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

to_event01 <- function(x) {
  y0 <- as.character(x)
  y  <- tolower(trimws(y0))
  out <- rep(NA_integer_, length(y))
  
  out[y %in% c("1","true","t","yes","y","dead","deceased","death","died","event")] <- 1L
  out[y %in% c("0","false","f","no","n","alive","censored","censor","living","nonevent")] <- 0L
  
  num <- suppressWarnings(as.numeric(y))
  idx <- is.na(out) & !is.na(num) & num %in% c(0,1)
  out[idx] <- as.integer(num[idx])
  out
}

to_yesno <- function(x) {
  y <- tolower(trimws(as.character(x)))
  out <- rep(NA_character_, length(y))
  out[grepl("^(y|yes|true|1)$", y)] <- "Yes"
  out[grepl("^(n|no|false|0)$", y)] <- "No"
  out
}

parse_trt_from_text <- function(x, kind=c("ACT","RT")) {
  kind <- match.arg(kind)
  s <- tolower(as.character(x)); s[is.na(s)] <- ""
  
  if (kind=="ACT") {
    yes <- grepl("adjuvant\\s*chemo|chemotherapy|chemo\\b|cisplatin|carboplatin|paclitaxel|docetaxel|gemcitabine", s)
  } else {
    yes <- grepl("radiotherapy|radiation|\\brt\\b|irradiat", s)
  }
  ifelse(yes, "Yes", NA_character_)
}

# FIXED: stable extraction with capture group (no mismatch warnings)
extract_stage_num <- function(stage, what=c("T","N")) {
  what <- match.arg(what)
  s <- toupper(as.character(stage))
  s[is.na(s)] <- ""
  
  if (what=="T") {
    out <- sub(".*\\bT\\s*([0-4]).*", "\\1", s, perl=TRUE)
  } else {
    out <- sub(".*\\bN\\s*([0-3]).*", "\\1", s, perl=TRUE)
  }
  out[out == s] <- NA_character_   # if no match, sub() returns original string
  out
}

impute_age <- function(x) {
  x <- to_num(x)
  if (all(is.na(x))) return(x)
  med <- median(x, na.rm=TRUE)
  x[is.na(x)] <- med
  x
}

sanitize_factor_for_cox <- function(x, event, min_n=LUMP_MIN_N) {
  xx <- trimws(as.character(x))
  xx[is.na(xx) | xx==""] <- "Unknown"
  
  ev <- as.integer(event)
  ev[is.na(ev)] <- 0L
  
  tb <- table(xx)
  rare_levels <- names(tb)[tb < min_n]
  
  sep_levels <- c()
  for (lv in names(tb)) {
    idx <- which(xx == lv)
    if (length(idx) < 2) next
    s1 <- sum(ev[idx] == 1L, na.rm=TRUE)
    s0 <- sum(ev[idx] == 0L, na.rm=TRUE)
    if (s1==0 || s0==0) sep_levels <- c(sep_levels, lv)
  }
  
  to_other <- unique(c(rare_levels, sep_levels))
  to_other <- setdiff(to_other, "Unknown")
  xx[xx %in% to_other] <- "Other"
  
  factor(xx)
}

get_lrt_p <- function(fit_red, fit_full) {
  lrt <- tryCatch(anova(fit_red, fit_full, test="LRT"), error=function(e) NULL)
  if (is.null(lrt) || nrow(lrt) < 2 || !"Pr(>|Chi|)" %in% colnames(lrt)) return(NA_real_)
  as.numeric(lrt[2, "Pr(>|Chi|)"])
}

# Manual log-rank p (no survminer internal eval)
logrank_p <- function(formula_obj, data) {
  tryCatch({
    sd <- survival::survdiff(formula_obj, data = data)
    n <- sd[["n"]]
    chisq <- sd[["chisq"]]
    if (is.null(n) || is.null(chisq) || !is.finite(chisq)) return(NA_real_)
    df <- max(1L, length(n) - 1L)
    as.numeric(1 - stats::pchisq(chisq, df=df))
  }, error=function(e) NA_real_)
}

# ===== KEY FIX: prevent survfit/coxph call storing "formula_obj" as a SYMBOL =====
safe_survfit <- function(formula_obj, data) {
  fit <- survival::survfit(formula_obj, data=data)
  if (!is.null(fit$call) && is.call(fit$call)) {
    fit$call[["formula"]] <- formula_obj
    # 不要改 fit$call[["data"]]
  }
  fit$formula <- formula_obj
  attr(fit, "formula") <- formula_obj
  fit
}

safe_coxph <- function(formula_obj, data) {
  fit <- survival::coxph(formula_obj, data=data, ties="efron")
  if (!is.null(fit$call) && is.call(fit$call)) {
    fit$call[["formula"]] <- formula_obj
    # 不要改 fit$call[["data"]]
  }
  fit$formula <- formula_obj
  attr(fit, "formula") <- formula_obj
  fit
}



cox_coef_table <- function(fit) {
  s <- summary(fit)
  cc <- as.data.frame(s$coefficients)
  ci <- as.data.frame(s$conf.int)
  out <- data.frame(
    term = rownames(cc),
    coef = cc[,"coef"],
    se   = cc[,"se(coef)"],
    z    = cc[,"z"],
    p    = cc[,"Pr(>|z|)"],
    HR   = ci[,"exp(coef)"],
    CI_low  = ci[,"lower .95"],
    CI_high = ci[,"upper .95"],
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  out
}

fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 1e-4) return("<1e-4")
  sprintf("%.4f", p)
}

add_p_to_gsp <- function(gsp, p, label_prefix="Log-rank p") {
  if (is.null(gsp) || !is.list(gsp) || is.null(gsp$plot)) return(gsp)
  lab <- paste0(label_prefix, " = ", fmt_p(p))
  bb <- ggplot_build(gsp$plot)
  xr <- tryCatch(bb$layout$panel_params[[1]]$x.range, error=function(e) NULL)
  x_pos <- if (is.null(xr)) 0 else xr[1] + 0.6*(xr[2]-xr[1])
  gsp$plot <- gsp$plot + annotate("text", x=x_pos, y=0.10, label=lab, hjust=0, size=4)
  gsp
}

# ---- Derive HR of TRT (Yes vs No) within each Ecotype from full model ----
derive_trt_hr_by_ecotype <- function(fit_full, trt_var="TRT", eco_levels=eco_levels, eco_present=NULL) {
  b <- coef(fit_full)
  V <- vcov(fit_full)
  nms <- names(b)
  
  trt_term <- paste0(trt_var, "Yes")
  if (is.null(eco_present)) eco_present <- eco_levels
  
  make_int_name <- function(eco) {
    a <- paste0("Ecotype", eco, ":", trt_term)
    c <- paste0(trt_term, ":Ecotype", eco)
    if (a %in% nms) return(a)
    if (c %in% nms) return(c)
    return(NA_character_)
  }
  
  rows <- list()
  for (eco in eco_levels) {
    if (!(eco %in% eco_present)) {
      rows[[eco]] <- data.frame(Ecotype=eco, HR=NA_real_, CI_low=NA_real_, CI_high=NA_real_, p=NA_real_)
      next
    }
    
    L <- rep(0, length(b)); names(L) <- nms
    if (trt_term %in% nms) L[trt_term] <- 1
    
    if (eco != eco_levels[1]) {
      int_name <- make_int_name(eco)
      if (!is.na(int_name) && int_name %in% nms) L[int_name] <- 1
    }
    
    beta <- sum(L * b)
    se <- sqrt(as.numeric(t(L) %*% V %*% L))
    if (!is.finite(se) || se <= 0) {
      HR <- exp(beta); CI_low <- exp(beta); CI_high <- exp(beta); p <- 1
    } else {
      z <- beta / se
      p <- 2*pnorm(abs(z), lower.tail=FALSE)
      HR <- exp(beta)
      CI_low <- exp(beta - 1.96*se)
      CI_high<- exp(beta + 1.96*se)
    }
    rows[[eco]] <- data.frame(Ecotype=eco, HR=HR, CI_low=CI_low, CI_high=CI_high, p=p)
  }
  do.call(rbind, rows)
}

derive_interaction_hr <- function(fit_full, trt_var="TRT", eco_levels=eco_levels, eco_present=NULL) {
  b <- coef(fit_full)
  V <- vcov(fit_full)
  nms <- names(b)
  trt_term <- paste0(trt_var, "Yes")
  
  if (is.null(eco_present)) eco_present <- eco_levels
  
  make_int_name <- function(eco) {
    a <- paste0("Ecotype", eco, ":", trt_term)
    c <- paste0(trt_term, ":Ecotype", eco)
    if (a %in% nms) return(a)
    if (c %in% nms) return(c)
    return(NA_character_)
  }
  
  rows <- list()
  for (eco in eco_levels) {
    if (!(eco %in% eco_present)) {
      rows[[eco]] <- data.frame(Ecotype=eco, HR=NA_real_, CI_low=NA_real_, CI_high=NA_real_, p=NA_real_)
      next
    }
    if (eco == eco_levels[1]) {
      rows[[eco]] <- data.frame(Ecotype=eco, HR=1, CI_low=1, CI_high=1, p=1)
      next
    }
    int_name <- make_int_name(eco)
    if (is.na(int_name) || !(int_name %in% nms)) {
      rows[[eco]] <- data.frame(Ecotype=eco, HR=NA_real_, CI_low=NA_real_, CI_high=NA_real_, p=NA_real_)
      next
    }
    beta <- b[int_name]
    se <- sqrt(V[int_name, int_name])
    if (!is.finite(se) || se <= 0) {
      HR <- exp(beta); CI_low <- exp(beta); CI_high <- exp(beta); p <- 1
    } else {
      z <- beta / se
      p <- 2*pnorm(abs(z), lower.tail=FALSE)
      HR <- exp(beta)
      CI_low <- exp(beta - 1.96*se)
      CI_high<- exp(beta + 1.96*se)
    }
    rows[[eco]] <- data.frame(Ecotype=eco, HR=HR, CI_low=CI_low, CI_high=CI_high, p=p)
  }
  do.call(rbind, rows)
}

plot_bar_trt_prop <- function(df2, out_base, title) {
  dd <- as.data.frame(table(df2$Ecotype, df2$TRT))
  colnames(dd) <- c("Ecotype","TRT","N")
  dd$Ecotype <- factor(as.character(dd$Ecotype), levels=eco_levels)
  dd$TRT <- factor(as.character(dd$TRT), levels=c("No","Yes"))
  
  p <- ggplot(dd, aes(x=Ecotype, y=N, fill=TRT)) +
    geom_col(position="fill") +
    scale_fill_manual(values=pal_trt_named, drop=FALSE) +
    theme_bw() +
    ggtitle(title) +
    ylab("Proportion") + xlab("Ecotype")
  
  save_plot(p, out_base, width=7.6, height=4.6)
}

plot_forest <- function(df_hr, title, subtitle, out_base, vline_at=1) {
  dfp <- df_hr %>%
    mutate(Ecotype = factor(Ecotype, levels=eco_levels)) %>%
    arrange(Ecotype)
  
  dfp2 <- dfp %>% filter(is.finite(HR) & HR > 0 & is.finite(CI_low) & CI_low > 0 & is.finite(CI_high) & CI_high > 0)
  
  if (nrow(dfp2) == 0) {
    p <- ggplot() + theme_bw() +
      ggtitle(title, subtitle=subtitle) +
      annotate("text", x=1, y=1, label="No valid HR rows to plot", size=6) +
      xlab("Hazard Ratio (log scale)") + ylab("Ecotype")
    save_plot(p, out_base, width=8.2, height=5.8)
    return(invisible(NULL))
  }
  
  xmin <- max(min(dfp2$CI_low, na.rm=TRUE) / 1.2, 1e-3)
  xmax <- min(max(dfp2$CI_high, na.rm=TRUE) * 1.2, 1e3)
  
  p <- ggplot(dfp2, aes(y=Ecotype, x=HR, color=Ecotype)) +
    geom_vline(xintercept=vline_at, linetype="dashed") +
    geom_errorbar(aes(xmin=CI_low, xmax=CI_high), width=0.2, orientation="y") +
    geom_point(size=3) +
    scale_x_log10() +
    coord_cartesian(xlim=c(xmin, xmax)) +
    scale_color_manual(values=eco_colors, breaks=eco_levels, drop=FALSE, guide="none") +
    theme_bw() +
    ggtitle(title, subtitle=subtitle) +
    xlab("Hazard Ratio (log scale)") + ylab("Ecotype")
  
  save_plot(p, out_base, width=8.8, height=5.8)
  invisible(NULL)
}

# ------------------ 5) READ ANNOTATIONS ------------------
if (!file.exists(anno2_path)) stop("找不到 annotation2：", anno2_path)
log_msg("Reading annotation2:", anno2_path)
anno2 <- fread(anno2_path, data.table=FALSE, check.names=FALSE)
if (any(duplicated(colnames(anno2)))) colnames(anno2) <- make.names(colnames(anno2), unique=TRUE)
id2 <- pick_col(anno2, c("ID","id","sample","samples"))
anno2$ID <- if (is.na(id2)) as.character(anno2[[1]]) else as.character(anno2[[id2]])
anno <- anno2

# optional merge annotation1 with prefix a1_
if (file.exists(anno1_path)) {
  log_msg("Reading annotation1 (optional merge):", anno1_path)
  anno1 <- fread(anno1_path, data.table=FALSE, check.names=FALSE)
  if (any(duplicated(colnames(anno1)))) colnames(anno1) <- make.names(colnames(anno1), unique=TRUE)
  id1 <- pick_col(anno1, c("ID","id","sample","samples"))
  anno1$ID <- if (is.na(id1)) as.character(anno1[[1]]) else as.character(anno1[[id1]])
  for (nm in setdiff(colnames(anno1), "ID")) colnames(anno1)[colnames(anno1)==nm] <- paste0("a1_", nm)
  anno <- suppressWarnings(dplyr::left_join(anno, anno1, by="ID"))
}

# ------------------ 6) READ ECOTYPE CSV ------------------
if (!file.exists(eco_csv_path)) stop("找不到 ecotype_assignment.csv：", eco_csv_path)
log_msg("Reading ecotype csv:", eco_csv_path)
eco <- fread(eco_csv_path, data.table=FALSE, check.names=FALSE)
eco_names_lower <- tolower(colnames(eco))
if (!("id" %in% eco_names_lower)) stop("ecotype csv 缺少 ID 列")
if (!("ecotype" %in% eco_names_lower)) stop("ecotype csv 缺少 Ecotype 列")

id_col_name  <- colnames(eco)[which(eco_names_lower=="id")[1]]
eco_col_name <- colnames(eco)[which(eco_names_lower=="ecotype")[1]]

eco_simple <- data.frame(
  ID=as.character(eco[[id_col_name]]),
  Ecotype=as.character(eco[[eco_col_name]]),
  stringsAsFactors=FALSE
)
eco_simple$Ecotype <- gsub("^\"|\"$", "", eco_simple$Ecotype)
eco_simple <- unique(eco_simple[eco_simple$Ecotype %in% eco_levels, , drop=FALSE])
eco_simple$Ecotype <- factor(eco_simple$Ecotype, levels=eco_levels)

log_msg("Ecotype samples:", nrow(eco_simple),
        "; counts:", paste(names(table(eco_simple$Ecotype)), table(eco_simple$Ecotype), sep="=", collapse=", "))

# ------------------ 7) MERGE + BUILD VARIABLES ------------------
dat <- dplyr::inner_join(anno, eco_simple, by="ID")
if (nrow(dat)==0) stop("合并后 0 行：检查 annotation 与 ecotype 的 ID 是否一致。")

dat$Ecotype <- factor(as.character(dat$Ecotype), levels=eco_levels)
dat <- dat[!is.na(dat$Ecotype), , drop=FALSE]

# survival
time_col  <- pick_col(dat, c("overall.survival.month","overall_survival_month","OS.time","OS_time","overall.survival","survival.month"))
event_col <- pick_col(dat, c("overall.survival.status","overall_survival_status","OS","OS.status","OS_event","overall.status","survival.status"))
if (is.na(time_col) || is.na(event_col)) stop("找不到生存列：请确认 annotation2 至少有 overall.survival.month 与 overall.survival.status。")

dat$OS_time  <- to_num(dat[[time_col]])
dat$OS_event <- to_event01(dat[[event_col]])

# treatments (search both normal and a1_ prefixed)
act_col <- pick_col(dat, c("clinical_treatment_adjuvant_chemo","ACT","Chemo","AdjuvantChemo",
                           "a1_clinical_treatment_adjuvant_chemo","a1_ACT","a1_Chemo","a1_AdjuvantChemo"))
rt_col  <- pick_col(dat, c("clinical_treatment_adjuvant_rt","Radiotherapy","RT","AdjuvantRT",
                           "a1_clinical_treatment_adjuvant_rt","a1_Radiotherapy","a1_RT","a1_AdjuvantRT"))

dat$ACT_yn <- if (!is.na(act_col)) to_yesno(dat[[act_col]]) else NA_character_
dat$RT_yn  <- if (!is.na(rt_col))  to_yesno(dat[[rt_col]])  else NA_character_

# fallback parse from free-text
tx_col <- pick_col(dat, c("treatment","clinical_treatment","therapy","a1_treatment","a1_clinical_treatment","a1_therapy"))
if (!is.na(tx_col)) {
  if (all(is.na(dat$ACT_yn))) dat$ACT_yn <- parse_trt_from_text(dat[[tx_col]], "ACT")
  if (all(is.na(dat$RT_yn)))  dat$RT_yn  <- parse_trt_from_text(dat[[tx_col]], "RT")
}

dat$ACT_yn <- factor(dat$ACT_yn, levels=c("No","Yes"))
dat$RT_yn  <- factor(dat$RT_yn,  levels=c("No","Yes"))

# covariates
age_col    <- pick_col(dat, c("age","Age","a1_age","a1_Age"))
gender_col <- pick_col(dat, c("gender","Gender","sex","Sex","a1_gender","a1_Gender","a1_sex","a1_Sex"))
smoke_col  <- pick_col(dat, c("smoker","Smoke","Smoking","smoking_status","a1_smoker","a1_Smoke","a1_Smoking","a1_smoking_status"))
race_col   <- pick_col(dat, c("race","Race","a1_race","a1_Race"))
grade_col  <- pick_col(dat, c("histologic_grade","Grade","histology_grade","a1_histologic_grade","a1_Grade","a1_histology_grade"))
stage_col  <- pick_col(dat, c("disease_stage","Stage","stage","a1_disease_stage","a1_Stage","a1_stage"))

dat$Age_num   <- if (!is.na(age_col)) to_num(dat[[age_col]]) else NA_real_
dat$Gender    <- if (!is.na(gender_col)) as.character(dat[[gender_col]]) else NA_character_
dat$Smoke     <- if (!is.na(smoke_col))  as.character(dat[[smoke_col]])  else NA_character_
dat$Race      <- if (!is.na(race_col))   as.character(dat[[race_col]])   else NA_character_
dat$Grade     <- if (!is.na(grade_col))  as.character(dat[[grade_col]])  else NA_character_
dat$Stage_raw <- if (!is.na(stage_col))  as.character(dat[[stage_col]])  else NA_character_

dat$T_stage <- extract_stage_num(dat$Stage_raw, "T")
dat$N_stage <- extract_stage_num(dat$Stage_raw, "N")

# survival cleanup
dat <- dat[is.finite(dat$OS_time) & !is.na(dat$OS_event) & dat$OS_time > 0, , drop=FALSE]
dat <- dat[!is.na(dat$Ecotype), , drop=FALSE]
log_msg("After survival cleanup: N=", nrow(dat))

if (IMPUTE_MISSING_AGE) dat$Age_num <- impute_age(dat$Age_num)

dat$Gender  <- sanitize_factor_for_cox(dat$Gender,  dat$OS_event, min_n=LUMP_MIN_N)
dat$Smoke   <- sanitize_factor_for_cox(dat$Smoke,   dat$OS_event, min_n=LUMP_MIN_N)
dat$Race    <- sanitize_factor_for_cox(dat$Race,    dat$OS_event, min_n=LUMP_MIN_N)
dat$Grade   <- sanitize_factor_for_cox(dat$Grade,   dat$OS_event, min_n=LUMP_MIN_N)
dat$T_stage <- sanitize_factor_for_cox(dat$T_stage, dat$OS_event, min_n=LUMP_MIN_N)
dat$N_stage <- sanitize_factor_for_cox(dat$N_stage, dat$OS_event, min_n=LUMP_MIN_N)

covs <- c("Age_num","Gender","Grade","T_stage","N_stage","Smoke","Race")
covs <- covs[covs %in% colnames(dat)]

fwrite(dat, file.path(res_dir, "merged_analysis_dataset.tsv"), sep="\t")

lrt_path <- file.path(res_dir, "interaction_LRT.tsv")
if (!file.exists(lrt_path)) {
  fwrite(data.frame(tag=character(), N=integer(), events=integer(), LRT_p=numeric()),
         lrt_path, sep="\t")
}

# ------------------ 8) OVERALL KM: Ecotype ------------------
log_msg("Overall KM: Ecotype")
fit_eco <- safe_survfit(Surv(OS_time, OS_event) ~ Ecotype, data=dat)
p_eco <- logrank_p(Surv(OS_time, OS_event) ~ Ecotype, data=dat)

gsp_eco <- survminer::ggsurvplot(
  fit_eco, data=dat,
  palette=pal_ecotype_unnamed,
  legend.title="Ecotype", legend.labs=eco_levels,
  risk.table=TRUE, pval=FALSE,
  ggtheme=theme_bw(),
  title=paste0(ds, ": Overall survival by Ecotype")
)
gsp_eco <- add_p_to_gsp(gsp_eco, p_eco, "Log-rank p")
save_ggsurvplot(gsp_eco, file.path(plot_dir, "KM_overall_Ecotype"), width=8.4, height=6.8)

# ------------------ 9) RUNNER FOR ONE TREATMENT ------------------
run_one_trt <- function(trt_src_col, trt_label, tag) {
  sub_plot_dir <- file.path(plot_dir, tag)
  dir.create(sub_plot_dir, recursive=TRUE, showWarnings=FALSE)
  
  log_msg("====", trt_label, "interaction analysis ====")
  
  if (!(trt_src_col %in% colnames(dat))) {
    log_msg(tag, ": column not found -> skip:", trt_src_col)
    return(invisible(NULL))
  }
  
  df2 <- dat[!is.na(dat[[trt_src_col]]), , drop=FALSE]
  if (nrow(df2) < 5) {
    log_msg(tag, ": too few non-NA rows -> skip.")
    return(invisible(NULL))
  }
  
  df2$TRT <- factor(as.character(df2[[trt_src_col]]), levels=c("No","Yes"))
  if (length(unique(na.omit(df2$TRT))) < 2) {
    log_msg(tag, ": TRT has <2 levels present -> skip.")
    return(invisible(NULL))
  }
  
  eco_present <- names(table(df2$Ecotype))
  
  # (A) TRT proportion by ecotype
  plot_bar_trt_prop(
    df2,
    out_base=file.path(sub_plot_dir, paste0(tag, "_bar_TRT_prop_by_Ecotype")),
    title=paste0(tag, ": TRT proportion within Ecotype")
  )
  
  # (B) Overall KM by TRT
  fit_trt <- safe_survfit(Surv(OS_time, OS_event) ~ TRT, data=df2)
  p_trt <- logrank_p(Surv(OS_time, OS_event) ~ TRT, data=df2)
  
  gsp_trt <- survminer::ggsurvplot(
    fit_trt, data=df2,
    palette=pal_trt_unnamed,
    legend.title=trt_label, legend.labs=c("No","Yes"),
    risk.table=TRUE, pval=FALSE,
    ggtheme=theme_bw(),
    title=paste0(ds, ": Overall survival by ", trt_label)
  )
  gsp_trt <- add_p_to_gsp(gsp_trt, p_trt, "Log-rank p")
  save_ggsurvplot(gsp_trt, file.path(sub_plot_dir, paste0(tag, "_KM_overall_TRT")), width=8.2, height=6.6)
  
  # (C) KM Ecotype within TRT=No / Yes
  for (lv in c("No","Yes")) {
    df_lv <- df2[df2$TRT == lv, , drop=FALSE]
    if (nrow(df_lv) < 10) next
    if (length(unique(df_lv$Ecotype)) < 2) next
    
    fit_lv <- safe_survfit(Surv(OS_time, OS_event) ~ Ecotype, data=df_lv)
    p_lv <- logrank_p(Surv(OS_time, OS_event) ~ Ecotype, data=df_lv)
    
    gsp_lv <- survminer::ggsurvplot(
      fit_lv, data=df_lv,
      palette=pal_ecotype_unnamed,
      legend.title="Ecotype", legend.labs=eco_levels,
      risk.table=TRUE, pval=FALSE,
      ggtheme=theme_bw(),
      title=paste0(tag, ": OS by Ecotype within TRT = ", lv)
    )
    gsp_lv <- add_p_to_gsp(gsp_lv, p_lv, "Log-rank p")
    save_ggsurvplot(gsp_lv, file.path(sub_plot_dir, paste0(tag, "_KM_Ecotype_within_TRT_", lv)), width=8.2, height=6.6)
  }
  
  # (D) KM TRT within each Ecotype
  for (eco in eco_levels) {
    df_e <- df2[df2$Ecotype == eco, , drop=FALSE]
    if (nrow(df_e) < 10) next
    tb <- table(df_e$TRT)
    if (length(tb) < 2) next
    if (min(tb) < MIN_N_WITHIN_ECOTYPE) next
    
    fit_e <- safe_survfit(Surv(OS_time, OS_event) ~ TRT, data=df_e)
    p_e <- logrank_p(Surv(OS_time, OS_event) ~ TRT, data=df_e)
    
    gsp_e <- survminer::ggsurvplot(
      fit_e, data=df_e,
      palette=pal_trt_unnamed,
      legend.title=trt_label, legend.labs=c("No","Yes"),
      risk.table=TRUE, pval=FALSE,
      ggtheme=theme_bw(),
      title=paste0(tag, ": OS by TRT within Ecotype ", eco)
    )
    gsp_e <- add_p_to_gsp(gsp_e, p_e, "Log-rank p")
    save_ggsurvplot(gsp_e, file.path(sub_plot_dir, paste0(tag, "_KM_TRT_within_", eco)), width=8.2, height=6.6)
  }
  
  # (E) Cox interaction model (drop 1-level covariates in THIS df2)
  df2 <- droplevels(df2)
  df2$TRT <- droplevels(df2$TRT)
  df2$Ecotype <- droplevels(df2$Ecotype)
  

  # DEBUG: check how many unique values each covariate has in THIS df2
  print(sapply(c("Age_num","Gender","Grade","T_stage","N_stage","Smoke","Race"), function(v) {
    if (!v %in% names(df2)) return(NA)
    length(unique(na.omit(as.character(df2[[v]]))))
  }))
  
  if (nlevels(df2$TRT) < 2) {
    log_msg(tag, ": TRT <2 levels after droplevels -> skip Cox.")
    return(invisible(NULL))
  }
  if (nlevels(df2$Ecotype) < 2) {
    log_msg(tag, ": Ecotype <2 levels after droplevels -> skip Cox.")
    return(invisible(NULL))
  }
  
  
  
  
  eco_present <- unique(as.character(df2$Ecotype))
  if (length(eco_present) < 2) {
    log_msg(tag, ": <2 ecotypes present in df2 -> skip Cox interaction model.")
    return(invisible(NULL))
  }
  
  covs_use <- filter_covs_for_df(df2, covs)
  df2 <- prep_covariates_for_cox(df2, covs_use)
  
  rhs_cov <- paste(covs_use, collapse=" + ")
  if (nchar(rhs_cov) > 0) {
    form_full <- as.formula(paste0("Surv(OS_time, OS_event) ~ Ecotype * TRT + ", rhs_cov))
    form_red  <- as.formula(paste0("Surv(OS_time, OS_event) ~ Ecotype + TRT + ", rhs_cov))
  } else {
    form_full <- Surv(OS_time, OS_event) ~ Ecotype * TRT
    form_red  <- Surv(OS_time, OS_event) ~ Ecotype + TRT
  }
  
  log_msg(tag, ": Cox covariates used = ", ifelse(length(covs_use)==0, "(none)", paste(covs_use, collapse=", ")))
  
  fit_full <- safe_coxph(form_full, data=df2)
  fit_red  <- safe_coxph(form_red,  data=df2)
  
  
  p_lrt <- get_lrt_p(fit_red, fit_full)
  log_msg(tag, ": interaction LRT p =", fmt_p(p_lrt))
  
  # append LRT
  lrt_row <- data.frame(tag=tag, N=nrow(df2), events=sum(df2$OS_event==1, na.rm=TRUE), LRT_p=p_lrt)
  lrt_old <- fread(lrt_path, data.table=FALSE)
  fwrite(rbind(lrt_old, lrt_row), lrt_path, sep="\t")
  
  # save coef tables
  fwrite(cox_coef_table(fit_full), file.path(res_dir, paste0(tag, "_cox_full.tsv")), sep="\t")
  fwrite(cox_coef_table(fit_red),  file.path(res_dir, paste0(tag, "_cox_reduced.tsv")), sep="\t")
  
  # derive HRs + forest
  hr_trt_by_eco <- derive_trt_hr_by_ecotype(fit_full, trt_var="TRT", eco_levels=eco_levels, eco_present=eco_present)
  hr_int       <- derive_interaction_hr(fit_full, trt_var="TRT", eco_levels=eco_levels, eco_present=eco_present)
  
  fwrite(hr_trt_by_eco, file.path(res_dir, paste0(tag, "_hr_trt_within_ecotype.tsv")), sep="\t")
  fwrite(hr_int,       file.path(res_dir, paste0(tag, "_hr_interaction.tsv")), sep="\t")
  
  plot_forest(
    hr_trt_by_eco,
    title=paste0(tag, ": Treatment effect (Yes vs No) within each Ecotype"),
    subtitle=paste0("Interaction LRT p = ", fmt_p(p_lrt)),
    out_base=file.path(sub_plot_dir, paste0(tag, "_forest_trt_effect_within_ecotype")),
    vline_at=1
  )
  
  plot_forest(
    hr_int,
    title=paste0(tag, ": Interaction effect (TRT effect vs E1)"),
    subtitle=paste0("Interaction LRT p = ", fmt_p(p_lrt)),
    out_base=file.path(sub_plot_dir, paste0(tag, "_forest_interaction_relative_to_E1")),
    vline_at=1
  )
  
  invisible(NULL)
}

# ------------------ 10) RUN ACT + RT ------------------
if (!all(is.na(dat$ACT_yn))) {
  run_one_trt("ACT_yn", "ACT (Adjuvant chemotherapy)", "ACT")
} else {
  log_msg("ACT column not found / all NA -> skip ACT.")
}

if (!all(is.na(dat$RT_yn))) {
  run_one_trt("RT_yn", "Radiotherapy", "RT")
} else {
  log_msg("Radiotherapy column not found / all NA -> skip RT.")
}

# ------------------ 11) SESSION INFO ------------------
sink(file.path(res_dir, "sessionInfo.txt"))
print(sessionInfo())
sink()

log_msg("ALL DONE. Output folder:", out_dir)
