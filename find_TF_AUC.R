#!/usr/bin/env Rscript
# ============================================================
#  
#  - 论文图（AUC直方图）与阈值线均基于未标准化的 report$AUC (raw)
#  - 仅当 report$AUC 不可用时，才回退到 getAUC()（标准化 0-1），并在日志中标明来源
#  - QC直方图柱形有黑色边框；自适应与轻度平滑，降低“齿感”
#  - 这个脚本的logo画图部分没用，使用的另一个脚本
#
# ============================================================

suppressPackageStartupMessages({ options(stringsAsFactors=FALSE); set.seed(1) })

## ===================== 配置 =====================
# ---- 输入 ----
expr_file      <- "lung_cancer_gpl570_combat_intersect_for_EcoTyper.txt"
ecotype_file   <- "ecotype_assignment.txt"

# ---- RcisTarget 资源 ----
rcistarget_ranking <- "hg19-500bp-upstream-7species.mc9nr.genes_vs_motifs.rankings.feather"
motif_annot_file   <- "motifs-v9-nr.hgnc-m0.001-o0.0.tbl"

# ---- 统计参数----
rcistarget_aucMaxRank <- 20000
nes_threshold         <- 2.5

alpha_fdr     <- 1e-3
sort_floor    <- 3
fallback_topN <- 200

# ---- 开关----
ENABLE_NES_FILTER          <- TRUE
ENABLE_AUC_DYNAMIC_FILTER  <- TRUE   # 使用 mean+2.7*sd（基于 raw AUC）画阈值线并用于后续筛选
REQUIRE_HIGHCONF_TF        <- FALSE  # 高置信
KEEP_SEQ_SPECIFIC_ONLY     <- FALSE  # go筛选

ENABLE_EXPR_TIEBREAK       <- TRUE
ADD_EXPR_TO_MOTIF_TABLE    <- TRUE

# ---- Top TF & 图形 ----
MAKE_TOP_TF_LIST <- TRUE
top_TF_per_CE    <- 2

MAKE_QC_PLOTS    <- TRUE
MAKE_LOGOS       <- TRUE
LOGO_TOP_PER_CE  <- 2

# ---- (未使用)GO 术语（可选）----
GO_SEQSPEC_TERMS <- c("GO:0043565","GO:0000978","GO:0003700","GO:0000981","GO:0000987")

# ---- 输出 ----
out_dir <- "out_TF_motif"

## ===================== 依赖 =====================
safelib <- function(pkgs){
  for(p in pkgs){
    if(!suppressWarnings(require(p, character.only=TRUE))){
      install.packages(p, repos="https://cloud.r-project.org", quiet=TRUE)
      suppressPackageStartupMessages(library(p, character.only=TRUE))
    }
  }
}
ensure_bioc <- function(pkgs){
  if(!requireNamespace("BiocManager", quietly=TRUE))
    install.packages("BiocManager", repos="https://cloud.r-project.org", quiet=TRUE)
  for(p in pkgs){
    if(!suppressWarnings(require(p, character.only=TRUE))){
      BiocManager::install(p, ask=FALSE, update=FALSE, quiet=TRUE)
      suppressPackageStartupMessages(library(p, character.only=TRUE))
    }
  }
}
safelib(c("data.table","dplyr","tidyr","ggplot2"))
ensure_bioc(c("RcisTarget","AnnotationDbi","org.Hs.eg.db","HGNChelper"))
if (MAKE_LOGOS){
  safelib(c("png","ggseqlogo"))
  ensure_bioc(c("JASPAR2022","TFBSTools","MotifDb"))
}

## ===================== 工具函数 =====================
map_genes_to_hgnc <- function(m){
  stopifnot(is.matrix(m) || is.data.frame(m)); m <- as.matrix(m)
  genes <- rownames(m); if(is.null(genes)) stop("表达矩阵缺少行名（基因名）")
  genes <- trimws(genes); genes <- toupper(genes)
  suppressPackageStartupMessages({ library(HGNChelper); library(AnnotationDbi); library(org.Hs.eg.db) })
  ens_mask <- grepl("^ENSG\\d+", genes)
  if(any(ens_mask)){
    sym_from_ens <- AnnotationDbi::mapIds(org.Hs.eg.db, keys=genes[ens_mask], keytype="ENSEMBL",
                                          column="SYMBOL", multiVals="first")
    genes[ens_mask] <- ifelse(!is.na(sym_from_ens), sym_from_ens, genes[ens_mask])
  }
  fix <- suppressMessages(HGNChelper::checkGeneSymbols(genes))
  sugg <- fix$Suggested.Symbol; sugg[is.na(sugg)] <- fix$x[is.na(sugg)]
  rownames(m) <- as.character(sugg)
  m <- m[nzchar(rownames(m)), , drop=FALSE]
  if(anyDuplicated(rownames(m))){
    grp <- factor(rownames(m))
    m <- rowsum(m, grp, reorder=FALSE) / as.integer(table(grp))
    rownames(m) <- levels(grp)
  }
  m
}

try_read_expr <- function(f){
  dt <- suppressWarnings(data.table::fread(f, data.table=FALSE, check.names=FALSE))
  if(ncol(dt) < 2) stop("表达矩阵列过少：", f)
  first <- tolower(colnames(dt)[1])
  first_is_gene <- (!is.numeric(dt[[1]])) || first %in% c("gene","genes","symbol","genesymbol","id","gene_id","geneid","hgnc","ensembl")
  if(first_is_gene){ genes <- as.character(dt[[1]]); dt <- dt[,-1,drop=FALSE] }
  else { genes <- rownames(dt); if(is.null(genes)) genes <- paste0("g",seq_len(nrow(dt))) }
  for(j in seq_len(ncol(dt))) dt[,j] <- suppressWarnings(as.numeric(dt[,j]))
  m <- as.matrix(dt); rownames(m) <- genes
  keep <- rowSums(is.na(m)) < ncol(m); m <- m[keep,,drop=FALSE]
  map_genes_to_hgnc(m)
}

de_one_ce <- function(ce, expr, eco){
  i1 <- which(eco$Ecotype == ce); i2 <- which(eco$Ecotype != ce)
  m1 <- rowMeans(expr[,i1,drop=FALSE]); m2 <- rowMeans(expr[,i2,drop=FALSE])
  logFC <- m1 - m2
  p <- apply(expr,1,function(x) suppressWarnings(wilcox.test(x[i1],x[i2],exact=FALSE)$p.value))
  padj <- p.adjust(p,"BH")
  data.frame(Gene=rownames(expr), logFC, pval=p, FDR=padj,
             Sort = -log10(p + 1e-300) * sign(logFC)) |>
    dplyr::arrange(dplyr::desc(Sort))
}

load_motif_annot_dt <- function(path){
  dt <- data.table::fread(path, data.table=TRUE, sep="\t", quote="", showProgress=FALSE)
  nm  <- tolower(names(dt))
  mcol <- names(dt)[which(nm %in% c("motif","motif_id","#motif_id","motifid","motifname"))[1]]
  if (is.na(mcol)) stop("motif 注释表里找不到 motif 列")
  data.table::setnames(dt, mcol, "motif")
  th <- names(dt)[which(nm %in% c("tf_highconf","tfhighconf","genename","gene_name","tfs","genenames"))[1]]
  tl <- names(dt)[which(nm %in% c("tf_lowconf","tflowconf","tfs_low","orthologous_gene_name","orthologousgenename"))[1]]
  if (!is.na(th)) data.table::setnames(dt, th, "TF_highConf") else dt[, TF_highConf := ""]
  if (!is.na(tl)) data.table::setnames(dt, tl, "TF_lowConf")  else dt[, TF_lowConf  := ""]
  dt[, motif := as.character(motif)]
  dt[, TF_highConf := gsub("^;+|;+$","", gsub("[,\\s;]+",";", TF_highConf))]
  dt[, TF_lowConf  := gsub("^;+|;+$","", gsub("[,\\s;]+",";", TF_lowConf))]
  dt <- dt[, .(TF_highConf = paste(unique(unlist(strsplit(paste(TF_highConf, collapse=";"), ";"))), collapse=";"),
               TF_lowConf  = paste(unique(unlist(strsplit(paste(TF_lowConf , collapse=";"), ";"))), collapse=";")),
           by=motif]
  data.table::setkey(dt, motif)
  dt
}

# ——关闭 addMotifAnnotation 内部 NES 预筛
addMotifAnnotation_compat <- function(auc_obj, motifAnnot){
  fn <- RcisTarget::addMotifAnnotation
  nm <- names(formals(fn))
  args <- list(auc_obj)
  if("motifAnnot"   %in% nm) args$motifAnnot   <- motifAnnot
  if("nesThreshold" %in% nm) args$nesThreshold <- 0
  if("nesThr"       %in% nm) args$nesThr       <- 0
  do.call(fn, args)
}

addSignificantGenes_compat <- function(resultsTable, geneSets, rankings, aucMaxRank=20000, nCores=1){
  fn <- RcisTarget::addSignificantGenes
  nm <- names(formals(fn))
  args <- list(resultsTable=resultsTable)
  if("geneSets"   %in% nm) args$geneSets   <- geneSets else if("geneSet" %in% nm) args$geneSet <- geneSets
  if("rankings"   %in% nm) args$rankings   <- rankings else if("motifRankings" %in% nm) args$motifRankings <- rankings
  if("aucMaxRank" %in% nm) args$aucMaxRank <- aucMaxRank else if("maxRank" %in% nm) args$maxRank <- aucMaxRank
  if("nCores"     %in% nm) args$nCores     <- nCores
  if("method"     %in% nm) args$method     <- "aprox"
  if("plotCurve"  %in% nm) args$plotCurve  <- FALSE
  do.call(fn, args)
}

get_auc_matrix_safe <- function(auc_obj){
  m <- tryCatch(RcisTarget::getAUC(auc_obj), error=function(e) NULL)
  if(!is.null(m)) return(m)
  tryCatch(slot(auc_obj,"AUC"), error=function(e) NULL)
}

ensure_tf_columns <- function(report, motif_annot){
  if(!("TF_highConf" %in% names(report)) && "TF_highConfAnnot" %in% names(report))
    report[, TF_highConf := TF_highConfAnnot]
  if(!("TF_lowConf" %in% names(report))  && "TF_lowConfAnnot"  %in% names(report))
    report[, TF_lowConf  := TF_lowConfAnnot]
  if(!("TF_highConf" %in% names(report))) report[, TF_highConf := ""]
  if(!("TF_lowConf"  %in% names(report))) report[, TF_lowConf  := ""]
  fill <- motif_annot[, .(motif, TF_highConf_fill=TF_highConf, TF_lowConf_fill=TF_lowConf)]
  report <- fill[report, on="motif"]
  report[, TF_highConf := ifelse(nzchar(TF_highConf), TF_highConf,
                                 ifelse(is.na(TF_highConf_fill),"",TF_highConf_fill))]
  report[, TF_lowConf  := ifelse(nzchar(TF_lowConf ), TF_lowConf,
                                 ifelse(is.na(TF_lowConf_fill ),"",TF_lowConf_fill ))]
  report[, c("TF_highConf_fill","TF_lowConf_fill") := NULL]
  report[]
}

flatten_for_csv <- function(dt){
  out <- as.list(dt)
  for(nm in names(out)){
    v <- out[[nm]]
    if(is.list(v)){
      out[[nm]] <- vapply(v, function(x){
        if(is.null(x) || length(x)==0) "" else paste(unique(as.character(x)), collapse=";")
      }, character(1))
    }
  }
  as.data.frame(out, check.names=FALSE, stringsAsFactors=FALSE)
}

expand_to_TF <- function(report_dt){
  split_semicolon <- function(x){
    if(is.null(x) || all(is.na(x))) return(character(0))
    xx <- unique(unlist(strsplit(paste(x, collapse=";"), ";|,|\\s+", perl=TRUE))); xx[nzchar(xx)]
  }
  report_dt[, TF_merged := ifelse(nzchar(TF_highConf), TF_highConf, TF_lowConf)]
  expanded <- report_dt[, {
    tfs <- split_semicolon(TF_merged)
    if(length(tfs)==0) NULL else data.table(TF_merged=tfs,
                                            HighConfTF = tfs %in% split_semicolon(TF_highConf))
  }, by=.(geneSet,motif,NES,AUC,TF_highConf,TF_lowConf,enrichedGenes)]
  expanded[]
}

go_seqspec_mask <- function(tf_symbols, wanted_terms=GO_SEQSPEC_TERMS){
  suppressPackageStartupMessages({ library(AnnotationDbi); library(org.Hs.eg.db) })
  syms <- as.character(tf_symbols); u <- unique(syms[nzchar(syms)])
  if(!length(u)) return(rep(FALSE, length(syms)))
  go <- AnnotationDbi::mapIds(org.Hs.eg.db, keys=u, keytype="SYMBOL", column="GOALL", multiVals="CharacterList")
  ok_u <- vapply(go, function(v) any(v %in% wanted_terms), logical(1))
  ok <- ok_u[ match(syms, names(ok_u)) ]; ok[is.na(ok)] <- FALSE; ok
}

expr_weight_oneCE <- function(ex, ce, expr, eco){
  i1 <- which(eco$Ecotype == ce); i2 <- which(eco$Ecotype != ce)
  expr_p <- numeric(nrow(ex)); expr_lfc <- numeric(nrow(ex)); expr_sort <- numeric(nrow(ex))
  for(i in seq_len(nrow(ex))){
    tf <- ex$TF_merged[i]
    if(!(tf %in% rownames(expr))){ expr_p[i] <- 1; expr_lfc[i] <- 0; expr_sort[i] <- 0
    } else {
      p <- suppressWarnings(wilcox.test(expr[tf,i1], expr[tf,i2], exact=FALSE)$p.value)
      lfc <- mean(expr[tf,i1]) - mean(expr[tf,i2])
      expr_p[i] <- p; expr_lfc[i] <- lfc; expr_sort[i] <- (-log10(p + 1e-300)) * sign(lfc)
    }
  }
  ex$Expr_p <- expr_p; ex$Expr_logFC <- expr_lfc; ex$ExprSort <- expr_sort; ex
}

# ===== 没有用，logo画图用的另一个脚本（Logo 工具（JASPAR 优先，MotifDb 兜底））=====
get_aliases <- function(symbol){
  suppressPackageStartupMessages({ library(org.Hs.eg.db); library(AnnotationDbi) })
  symbol <- toupper(symbol)
  al <- AnnotationDbi::mapIds(org.Hs.eg.db, keys=symbol, keytype="SYMBOL",
                              column="ALIAS", multiVals="CharacterList")
  unique(c(symbol, as.character(al[[1]])))
}
get_logo_by_id <- function(jaspar_id){
  suppressPackageStartupMessages({ library(TFBSTools); library(JASPAR2022); library(ggseqlogo) })
  ms <- tryCatch(JASPAR2022::getMatrixByID(JASPAR2022::JASPAR2022, jaspar_id), error=function(e) NULL)
  if(is.null(ms)) return(NULL)
  pfm <- TFBSTools::toPWM(ms)@profileMatrix
  ggseqlogo::ggseqlogo(pfm)
}
get_best_logo_from_MotifDb <- function(aliases){
  suppressPackageStartupMessages({ library(MotifDb); library(ggseqlogo) })
  pick <- function(m){
    if(is.null(m)) return(NULL)
    tryCatch(ggseqlogo::ggseqlogo(TFBSTools::toPWM(m)@profileMatrix), error=function(e) NULL)
  }
  for(a in aliases){
    cand <- tryCatch(MotifDb::query(MotifDb::MotifDb, a), error=function(e) NULL)
    if(!is.null(cand) && length(cand)>0){
      m <- tryCatch(cand[[1]], error=function(e) NULL)
      p <- pick(m); if(!is.null(p)) return(p)
    }
  }
  NULL
}
make_logo <- function(tf_symbol, motif_id_in_row=NULL, out_png){
  suppressPackageStartupMessages({ library(ggplot2) })
  p <- NULL
  if(!is.null(motif_id_in_row) && grepl("MA\\d{4}\\.\\d", motif_id_in_row)) p <- get_logo_by_id(motif_id_in_row)
  if(is.null(p)){
    aliases <- get_aliases(tf_symbol)
    p <- get_best_logo_from_MotifDb(aliases)
  }
  if(is.null(p)){
    message("  [Logo] 未找到：", tf_symbol, "（", motif_id_in_row %||% "", ")")
    return(invisible(FALSE))
  }
  ggsave(out_png, p, width=3, height=2.2, dpi=300)
  TRUE
}
`%||%` <- function(a, b) if(!is.null(a)) a else b

# ===== 论文级 AUC 直方图（raw）+ 阈值线 =====
# - 镜像边界平滑（不改变阈值/筛选使用的数据，仅影响柱高的视觉展示）
# - 绿色配色、加粗坐标轴与刻度
# - 可选：总数守恒；另存一张未平滑的“原图”作对照
plot_auc_hist_threshold <- function(
    auc_vec,                 # 建议传入 report$AUC（raw）；若回退，会在主流程里提示
    ce_label,                # 图标题（E/CE 名称）
    out_png,                 # 输出文件
    thr_value = NA_real_,    # 若 NA，则用 mean+2.7*sd(auc_vec)
    step_mult = 1.1,         # bin 宽 ≥ step_mult * 离散步距（更小=更细）
    smooth_sigma_bins = 1.8, # 高斯平滑强度（单位=bin；0 关闭）
    overlay_density = FALSE, # 是否叠加 KDE 轮廓
    density_adjust = 1.2,    # KDE 带宽倍率
    fill_col = "#2F9E44",    # 绿色
    xlim_override = NULL,    # c(xmin,xmax) 固定x轴范围（多图并排时很有用）
    ylim_top = NULL,         # 固定 y 上限（可保证多图同尺度）
    conserve_total = TRUE,   # 平滑后把∑柱高缩放回原总数
    also_write_raw = TRUE,  # 是否另存未平滑版本
    raw_suffix = "_raw"      # 未平滑图的文件名后缀
){
  stopifnot(is.numeric(auc_vec))
  suppressPackageStartupMessages(library(ggplot2))
  
  # 预处理
  auc_vec <- auc_vec[is.finite(auc_vec)]
  if (length(auc_vec) < 20) {
    message("[", ce_label, "] AUC向量过短，跳过绘图"); return(invisible(FALSE))
  }
  xr <- range(auc_vec); xspan <- diff(xr)
  
  # 估计离散步距（由排名库与 aucMaxRank 决定）
  u  <- sort(unique(signif(auc_vec, 12)))
  du <- diff(u)
  step_est <- stats::median(du[is.finite(du) & du > 0])
  if (!is.finite(step_est) || step_est <= 0) step_est <- xspan / 1000
  
  # Freedman–Diaconis 作保底
  fd_bw <- 2 * stats::IQR(auc_vec) / (length(auc_vec)^(1/3))
  if (!is.finite(fd_bw) || fd_bw <= 0) fd_bw <- xspan / 200
  
  # 稳健且较细的 bin 宽（三道“闸门”的较宽松版本）
  bw <- max(step_mult * step_est, min(fd_bw, xspan/160), xspan/400)
  bw <- min(bw, xspan / 40)
  if (!is.finite(bw) || bw <= 0) bw <- xspan / 200
  
  # 与 bin 宽对齐的起点，避免齿形错位
  boundary <- floor(min(auc_vec) / bw) * bw
  brks <- seq(boundary, max(auc_vec) + 5*bw, by = bw)
  h <- hist(auc_vec, breaks = brks, plot = FALSE)
  mids <- h$mids
  y_raw <- as.numeric(h$counts)   # 保存原始计数（用于守恒或原图）
  y     <- y_raw
  
  # ——镜像边界平滑：只改变柱高，不改变 X 位置/阈值/筛选
  if (is.finite(smooth_sigma_bins) && smooth_sigma_bins > 0 && length(y) > 3) {
    kx   <- seq(-ceiling(4*smooth_sigma_bins), ceiling(4*smooth_sigma_bins))
    kern <- dnorm(kx, sd = smooth_sigma_bins); kern <- kern / sum(kern)
    pad_n <- min(length(kern), max(1, floor((length(y)-1)/2)))
    # 取相邻点做镜像，避免边缘陡断
    left_ref  <- y[2:(pad_n+1)]
    right_ref <- y[(length(y)-pad_n):(length(y)-1)]
    y_pad <- c(rev(left_ref), y, rev(right_ref))
    y_sm  <- stats::filter(y_pad, filter = kern, sides = 2, method = "convolution")
    y     <- as.numeric(y_sm[(pad_n+1):(pad_n+length(y))])
    if (conserve_total && sum(y) > 0) {
      y <- y * (sum(y_raw) / sum(y))  # 让∑y 与原来一致（数值守恒）
    }
    y[y < 0] <- 0
  }
  
  # 阈值（与作图同量纲）
  thr <- if (is.na(thr_value)) mean(auc_vec) + 2.7*stats::sd(auc_vec) else thr_value
  
  # 视觉留白与坐标
  y_max <- max(y)
  right_extra <- 0.10 * xspan + 4 * bw
  left_extra  <- 0.05 * xspan
  xlim_auto <- c(xr[1] - left_extra, xr[2] + right_extra)
  xlim_use  <- if (is.null(xlim_override)) xlim_auto else as.numeric(xlim_override)
  label_x <- min(thr + 3*bw, xlim_use[2] - 0.06 * (xlim_use[2]-xlim_use[1]))
  label_y <- if (is.null(ylim_top)) y_max * 0.94 else as.numeric(ylim_top) * 0.94
  
  # 画平滑版本
  df_bar <- data.frame(x = mids, y = y)
  p <- ggplot(df_bar, aes(x = x, y = y)) +
    geom_col(width = bw, fill = fill_col, color = "black", linewidth = 0.28) +
    geom_vline(xintercept = thr, color = "red", linewidth = 1) +
    annotate("text", x = label_x, y = label_y,
             label = paste0("AUC = ", formatC(thr, format="f", digits=4)),
             hjust = 0, vjust = 1, size = 4.2) +
    labs(title = ce_label, x = "AUC histogram", y = "Frequency") +
    coord_cartesian(xlim = xlim_use, ylim = c(0, if (is.null(ylim_top)) NA else ylim_top), clip = "off") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    scale_x_continuous(breaks = pretty(xlim_use, n = 6)) +
    theme_classic(base_size = 12) +
    theme(
      plot.title   = element_text(hjust = 0.5, face = "plain"),
      axis.line    = element_line(color = "black", linewidth = 1.05),
      axis.ticks   = element_line(color = "black", linewidth = 0.7),
      axis.ticks.length = grid::unit(3, "pt"),
      axis.text    = element_text(color = "black"),
      axis.title.x = element_text(margin = margin(t = 6)),
      axis.title.y = element_text(margin = margin(r = 6)),
      plot.margin  = margin(10, 46, 10, 10)
    )
  
  if (isTRUE(overlay_density)) {
    den <- density(auc_vec, adjust = density_adjust, kernel = "gaussian")
    if (max(den$y) > 0) {
      scale_fac <- max(1, y_max) / max(den$y)
      p <- p + geom_line(data = data.frame(x = den$x, y = den$y * scale_fac),
                         linewidth = 0.6, color = "black", alpha = 0.9)
    }
  }
  
  ggsave(out_png, p, width = 4.8, height = 3.6, dpi = 600)
  
  out_pdf <- sub("\\.png$", ".pdf", out_png)
  ggsave(out_pdf, p, width = 4.8, height = 3.6)
  
  # 可选：另存未平滑原图（绿柱/无平滑）
  if (isTRUE(also_write_raw)) {
    df_raw <- data.frame(x = mids, y = y_raw)
    p_raw <- ggplot(df_raw, aes(x = x, y = y)) +
      geom_col(width = bw, fill = fill_col, color = "black", linewidth = 0.28) +
      geom_vline(xintercept = thr, color = "red", linewidth = 1) +
      annotate("text", x = label_x, y = min(max(y_raw)*0.94, label_y),
               label = paste0("AUC = ", formatC(thr, format="f", digits=4)),
               hjust = 0, vjust = 1, size = 4.2) +
      labs(title = paste0(ce_label, " (raw bins)"), x = "AUC histogram", y = "Frequency") +
      coord_cartesian(xlim = xlim_use, ylim = c(0, if (is.null(ylim_top)) NA else ylim_top), clip = "off") +
      scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
      scale_x_continuous(breaks = pretty(xlim_use, n = 6)) +
      theme_classic(base_size = 12) +
      theme(
        plot.title   = element_text(hjust = 0.5, face = "plain"),
        axis.line    = element_line(color = "black", linewidth = 1.05),
        axis.ticks   = element_line(color = "black", linewidth = 0.7),
        axis.ticks.length = grid::unit(3, "pt"),
        axis.text    = element_text(color = "black"),
        axis.title.x = element_text(margin = margin(t = 6)),
        axis.title.y = element_text(margin = margin(r = 6)),
        plot.margin  = margin(10, 46, 10, 10)
      )
    ggsave(sub("\\.png$", paste0(raw_suffix, ".png"), out_png), p_raw, width = 4.8, height = 3.6, dpi = 600)
    
    out_raw_png <- sub("\\.png$", paste0(raw_suffix, ".png"), out_png)
    out_raw_pdf <- sub("\\.png$", ".pdf", out_raw_png)
    ggsave(out_raw_pdf, p_raw, width = 4.8, height = 3.6)
    
  }
  
  invisible(list(
    bw = bw, step_est = step_est, fd_bw = fd_bw,
    thr = thr, n = length(auc_vec),
    xlim = xlim_use, ylim_top = if (is.null(ylim_top)) NA_real_ else ylim_top
  ))
}



## ===================== 主流程 =====================
# 目录
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)
DE_dir   <- file.path(out_dir,"DE_tables");           dir.create(DE_dir, FALSE, TRUE)
UP_dir   <- file.path(out_dir,"HighUpGenes_per_CE");  dir.create(UP_dir, FALSE, TRUE)
RC_dir   <- file.path(out_dir,"RcisTarget");          dir.create(RC_dir, FALSE, TRUE)
EXP_dir  <- file.path(out_dir,"RcisTarget_expanded"); dir.create(EXP_dir, FALSE, TRUE)
CNT_dir  <- file.path(out_dir,"Counts_per_CE");       dir.create(CNT_dir, FALSE, TRUE)
LOGO_dir <- file.path(out_dir,"panelA_logos");        if (MAKE_LOGOS) dir.create(LOGO_dir, FALSE, TRUE)
PLOT_dir <- file.path(out_dir,"QC_plots");            if (MAKE_QC_PLOTS) dir.create(PLOT_dir, FALSE, TRUE)

message(">> 读取表达矩阵：", expr_file)
expr <- try_read_expr(expr_file)

message(">> 读取生态型标注：", ecotype_file)
eco  <- suppressWarnings(read.delim(ecotype_file, header=TRUE, sep="\t", check.names=FALSE, quote="\""))
stopifnot("Ecotype" %in% colnames(eco))
colnames(eco)[1] <- "ID"; eco$ID <- as.character(eco$ID); eco$Ecotype <- as.character(eco$Ecotype)

common_samples <- intersect(colnames(expr), eco$ID)
if(length(common_samples) < 10) stop("表达矩阵与生态型样本交集太少")
expr <- expr[,common_samples,drop=FALSE]; eco <- eco[match(common_samples, eco$ID),,drop=FALSE]

CEs <- sort(unique(eco$Ecotype))
message(">> 样本数 / Ecotype："); print(table(eco$Ecotype))

# 1) 差异 → 上调基因
message(">> 差异分析 & 生成上调基因列表")
up_list <- list()
for(ce in CEs){
  de <- de_one_ce(ce, expr, eco)
  write.table(de, file.path(DE_dir, paste0(ce,"_DE_all.tsv")), sep="\t", row.names=FALSE, quote=FALSE)
  up <- de |>
    dplyr::filter(FDR < alpha_fdr, Sort > sort_floor) |>
    dplyr::pull(Gene) |> unique()
  if(length(up) < 30){
    up <- de |>
      dplyr::filter(logFC > 0) |>
      dplyr::arrange(pval) |>
      dplyr::slice_head(n = max(30, fallback_topN)) |>
      dplyr::pull(Gene) |> unique()
  }
  write.table(data.frame(Gene=up), file.path(UP_dir, paste0(ce,"_HighUpGenes.txt")),
              sep="\t", row.names=FALSE, col.names=FALSE, quote=FALSE)
  up_list[[ce]] <- up
}

# 2) RcisTarget 富集（后置过滤）
message(">> 导入 RcisTarget 排名库：", rcistarget_ranking)
if(!file.exists(rcistarget_ranking)) stop("未找到排名库：", rcistarget_ranking)
rankings <- RcisTarget::importRankings(rcistarget_ranking)
rk <- rankings@rankings
gene_universe <- if("motifs" %in% colnames(rk)) setdiff(colnames(rk), "motifs") else colnames(rk)

if(!file.exists(motif_annot_file)) stop("未找到 motif 注释表：", motif_annot_file)
motif_annot <- load_motif_annot_dt(motif_annot_file)

top_list   <- list()
counts_all <- list()

message(">> 每个 Ecotype 进行 motif 富集（阈值与论文图基于 raw AUC）")
for(ce in CEs){
  genes <- intersect(unique(up_list[[ce]]), gene_universe)
  if(length(genes) < 30){ message("[",ce,"] 上调基因 <30，跳过"); next }
  message(sprintf("[ %s ] 基因数：%d", ce, length(genes)))
  
  # 2.1 AUC
  auc_obj <- RcisTarget::calcAUC(
    geneSets   = setNames(list(genes), ce),
    rankings   = rankings,
    nCores     = 1,
    aucMaxRank = rcistarget_aucMaxRank,
    verbose    = FALSE
  )
  
  # 2.2 注释（关闭内部 NES 预筛）
  report <- addMotifAnnotation_compat(auc_obj, motif_annot)
  if (!data.table::is.data.table(report)) report <- data.table::as.data.table(report)
  if (!("geneSet" %in% names(report))) report[, geneSet := ce]
  report <- ensure_tf_columns(report, motif_annot)
  
  # 2.3 —— 关键：优先使用 report$AUC（raw）作为阈值与绘图的来源；若缺失再回退 getAUC()
  auc_vec_full <- NULL; auc_thr <- NA_real_; auc_src <- NA_character_
  
  if ("AUC" %in% names(report)) {
    auc_vec_full <- suppressWarnings(as.numeric(report$AUC))
    auc_src <- "report$AUC (raw)"
  }
  if ((is.null(auc_vec_full) || !any(is.finite(auc_vec_full)))) {
    auc_mat <- get_auc_matrix_safe(auc_obj)
    if (!is.null(auc_mat) && ce %in% colnames(auc_mat)) {
      auc_vec_full <- as.numeric(auc_mat[, ce])
      auc_src <- "getAUC() (normalized 0-1)"
    }
  }
  if (!is.null(auc_vec_full) && any(is.finite(auc_vec_full))){
    auc_vec_full <- auc_vec_full[is.finite(auc_vec_full)]
    if (length(auc_vec_full) > 10){
      auc_thr <- mean(auc_vec_full) + 2.7*sd(auc_vec_full)
      message(sprintf("[ %s ] AUC 阈=%.6f  来源：%s", ce, auc_thr, auc_src))
    } else {
      message(sprintf("[ %s ] AUC 向量过短（来源：%s），阈值线略过。", ce, auc_src))
    }
  } else {
    message(sprintf("[ %s ] WARNING: AUC 向量不可用（report/getAUC均无），阈值线略过。", ce))
  }
  
  # 2.4 标注显著基因（不改变行数）
  report <- addSignificantGenes_compat(
    resultsTable = report,
    geneSets     = setNames(list(genes), ce),
    rankings     = rankings,
    aucMaxRank   = rcistarget_aucMaxRank,
    nCores       = 1
  )
  if (!data.table::is.data.table(report)) report <- data.table::as.data.table(report)
  report <- ensure_tf_columns(report, motif_annot)
  
  # 2.5 逐步计数 + 过滤（AUC筛选基于与阈值同量纲的 report$AUC）
  n0 <- nrow(report)
  report1 <- if (ENABLE_NES_FILTER) report[NES >= nes_threshold] else data.table::copy(report)
  n1 <- nrow(report1)
  if (!is.na(auc_thr) && "AUC" %in% names(report1)) {
    report2 <- report1[AUC >= auc_thr]
  } else {
    report2 <- data.table::copy(report1)
  }
  n2 <- nrow(report2)
  
  # 2.6 写 motif 层（可选聚合表达）
  if (ADD_EXPR_TO_MOTIF_TABLE) {
    ex_tmp <- expand_to_TF(report2)
    if (nrow(ex_tmp) > 0 && ENABLE_EXPR_TIEBREAK) {
      ex_tmp <- expr_weight_oneCE(ex_tmp, ce, expr, eco)
      agg <- ex_tmp[, {
        v <- ExprSort[is.finite(ExprSort)]
        list(MotifExprSort_max = if(length(v)) max(v) else NA_real_,
             MotifExprSort_mean= if(length(v)) mean(v) else NA_real_)
      }, by=.(motif)]
      report2 <- agg[report2, on="motif"]
    } else {
      report2[, MotifExprSort_max := NA_real_]
      report2[, MotifExprSort_mean := NA_real_]
    }
  }
  out_csv <- file.path(RC_dir, paste0(ce,"_motif_TF_enrichment.csv"))
  write.csv(flatten_for_csv(report2), out_csv, row.names=FALSE)
  message(sprintf("[ %s ] 写出 motif 表：%s", ce, out_csv))
  
  # 2.7 展开到 TF（与原逻辑一致）
  ex <- expand_to_TF(report2)
  n_exp0 <- nrow(ex)
  if (n_exp0 > 0 && REQUIRE_HIGHCONF_TF) ex <- ex[HighConfTF==TRUE]
  n_exp1 <- nrow(ex)
  if (n_exp1 > 0 && KEEP_SEQ_SPECIFIC_ONLY) {
    mask <- go_seqspec_mask(ex$TF_merged, GO_SEQSPEC_TERMS); ex <- ex[mask]
  }
  n_exp2 <- nrow(ex)
  if (n_exp2 > 0 && ENABLE_EXPR_TIEBREAK) ex <- expr_weight_oneCE(ex, ce, expr, eco)
  if (nrow(ex) > 0) ex <- if (ENABLE_EXPR_TIEBREAK) ex[order(-NES, -ExprSort)] else ex[order(-NES)]
  out_exp <- file.path(out_dir,"RcisTarget_expanded", paste0(ce,"_motif_TF_enrichment_expanded.csv"))
  write.csv(flatten_for_csv(ex), out_exp, row.names=FALSE)
  message(sprintf("[ %s ] 写出 TF 展开表：%s", ce, out_exp))
  
  # 2.8 计数写出
  cnt_dt <- data.frame(
    CE = ce,
    Genes_input = length(genes),
    Motifs_initial = n0,
    After_NES = n1,
    After_AUC = n2,
    TF_rows_initial = n_exp0,
    TF_rows_highConf = ifelse(REQUIRE_HIGHCONF_TF, n_exp1, NA),
    TF_rows_after_GO = ifelse(KEEP_SEQ_SPECIFIC_ONLY, n_exp2, NA)
  )
  write.table(cnt_dt, file.path(out_dir,"Counts_per_CE", paste0(ce,"_counts.tsv")),
              sep="\t", row.names=FALSE, quote=FALSE)
  counts_all[[ce]] <- cnt_dt
  
  # 2.9 Top TF
  if (MAKE_TOP_TF_LIST && nrow(ex)>0) {
    ex2 <- ex[!duplicated(ex$TF_merged), ]
    k <- min(top_TF_per_CE, nrow(ex2))
    if (k > 0) {
      top_tbl <- ex2[seq_len(k), .(CE=ce, TF=TF_merged, motif, NES, AUC, ExprSort)]
      top_list[[ce]] <- as.data.frame(top_tbl)
    }
  }
  
  # ========== 论文图：AUC 直方图（raw）+ 红线阈值 ==========
  if (MAKE_QC_PLOTS && !is.null(auc_vec_full) && length(auc_vec_full) > 20){
    pngf <- file.path(PLOT_dir, paste0(ce,"_AUC_hist_threshold.png"))
    invisible(plot_auc_hist_threshold(
      auc_vec   = auc_vec_full,  # ——使用 raw report$AUC（若回退，会在日志中提示）
      ce_label  = ce,            # 标题居中显示 E几
      out_png   = pngf,
      thr_value = auc_thr,       # 同一量纲的阈值
      step_mult = 1.6,
      smooth_sigma_bins = 1.2,
      overlay_density = FALSE
    ))
  }
  
  # （可选）NES vs AUC 散点：此处 AUC 列为 report$AUC（raw）
  if(MAKE_QC_PLOTS && nrow(report)>0 && "AUC" %in% names(report)){
    df_sc <- report[, c("NES","AUC")]
    df_sc <- df_sc[is.finite(df_sc$NES) & is.finite(df_sc$AUC), , drop=FALSE]
    if(nrow(df_sc)>0){
      p_sc <- ggplot2::ggplot(df_sc, ggplot2::aes(x=NES, y=AUC)) +
        ggplot2::geom_point(alpha=0.5, size=1.1) +
        ggplot2::geom_vline(xintercept = nes_threshold, linetype=2) +
        { if(!is.na(auc_thr)) ggplot2::geom_hline(yintercept = auc_thr, linetype=2) } +
        ggplot2::ggtitle(sprintf("%s: NES vs AUC (raw)", ce))
      ggplot2::ggsave(file.path(PLOT_dir, paste0(ce,"_NES_vs_AUC.png")), p_sc, width=4.8, height=3.4, dpi=300)
    }
  }
  
  # ========== Logo 绘制 ==========
  if(MAKE_LOGOS && MAKE_TOP_TF_LIST && !is.null(top_list[[ce]])){
    tb <- top_list[[ce]]; k2 <- min(LOGO_TOP_PER_CE, nrow(tb))
    if(k2 > 0){
      for (i in seq_len(k2)){
        tf  <- tb$TF[i]; mid <- tb$motif[i]
        pngf <- file.path(LOGO_dir, paste0(ce,"_", gsub("[^A-Za-z0-9]+","_",tf), "_logo.png"))
        invisible(make_logo(tf, motif_id_in_row = mid, out_png = pngf))
      }
    }
  }
}

# 汇总
if(length(counts_all)){
  all_cnt <- do.call(rbind, counts_all)
  write.table(all_cnt, file.path(out_dir,"Counts_per_CE","all_CEs_counts.tsv"),
              sep="\t", row.names=FALSE, quote=FALSE)
  message(">> 已生成：", file.path(out_dir,"Counts_per_CE","all_CEs_counts.tsv"))
}
if(length(top_list)){
  top_tbl <- dplyr::bind_rows(top_list)
  write.table(top_tbl, file.path(out_dir,"topTF_summary.tsv"),
              sep="\t", row.names=FALSE, quote=FALSE)
  message(">> 已生成：", file.path(out_dir,"topTF_summary.tsv"))
}

message(">> 完成。输出目录：", normalizePath(out_dir))
