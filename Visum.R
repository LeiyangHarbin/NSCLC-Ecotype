options(stringsAsFactors = FALSE)
options(warn = 1)

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat); library(SeuratObject)
  library(dplyr);  library(readr);  library(tibble)
  library(jsonlite); library(png);  library(ggplot2)
  library(infercnv); library(Cottrazm); library(reticulate)
  library(magrittr)
})

`%ni%` <- Negate(`%in%`)
`%||%` <- function(a,b) if (!is.null(a)) a else b
logi   <- function(...) cat(sprintf(...), "\n")

# --------------------------- 可配参数（其余保持不变） ---------------------------
USE_PY_UMAP           <- FALSE
REPAIR_ON_FAIL        <- TRUE
REPAIR_WRITES_CELLANN <- TRUE

## ---- 邻居图参数（新加：用于定位 df_j 无邻居的问题） ----
NEIGHBOR_METHOD        <- "manhattan"
NEIGHBOR_SCALE_FACTOR  <- 1.05
NEIGHBOR_FORCE_FIT     <- "auto"   # "auto" / "normal" / "swapped"
NEIGHBOR_MIN_EDGES_OK  <- 50L      # sum(degree) 最小阈值（0 -> 一定失败）

# NN fallback（当 lm 半径得到的图太稀疏时启用）
NN_FALLBACK_SAMPLE_N   <- 800L
NN_FALLBACK_Q          <- 0.90
NN_FALLBACK_MAX_MULT   <- 2.5
NN_FALLBACK_STEP       <- 0.2
NN_FALLBACK_K          <- 6L

## ---- 路径解析：优先 VISIUM_DIR 环境变量 → 脚本所在目录 → 旧默认值 ----
resolve_script_dir <- function(){
  args <- commandArgs(trailingOnly = FALSE)
  farg <- grep("^--file=", args, value = TRUE)
  if (length(farg)) {
    return(dirname(normalizePath(sub("^--file=", "", farg))))
  }
  return(normalizePath(getwd()))
}
SCRIPT_DIR <- resolve_script_dir()

PROJECT_DIR_DEFAULT <- "/home/data/t130617/LC_eco/Visium"
VISIUM_DIR <- Sys.getenv("VISIUM_DIR", unset = SCRIPT_DIR)
if (!file.exists(file.path(VISIUM_DIR, "filtered_feature_bc_matrix.h5")) &&
    !dir.exists(file.path(VISIUM_DIR, "spatial")) &&
    length(list.files(VISIUM_DIR, pattern = "_processed_spatial_.*\\.gz$", full.names = TRUE)) == 0) {
  VISIUM_DIR <- PROJECT_DIR_DEFAULT
}
PROJECT_DIR <- VISIUM_DIR
logi("[path] VISIUM_DIR = %s", VISIUM_DIR)

OUTDIR      <- file.path(PROJECT_DIR, "results_states")
COT_OUTDIR  <- paste0(normalizePath(OUTDIR, mustWork = FALSE), "/")
SAMPLE      <- ""

STATES_TSV <- file.path(PROJECT_DIR, "state_abundances.txt")
STATE_COLS <- c("Dendritic.cells_S01")
FILTER_IN_TISSUE_ONLY <- TRUE

RES_CLUST <- 1.0
UMAP_DIMS <- 1:50
UMAP_K    <- 30

ASSAY_FOR_CNV <- "Spatial"

MAL_TOPN_INIT        <- 2L
MAL_TOPN_MAX         <- 4L
MAL_MIN_SEEDS_FOR_BD <- 30L

FALLBACK_ALPHA    <- 0.70
FALLBACK_R_FACTOR <- 1.00
MIN_BDY_FRAC      <- 0.03
MAX_R_MULT        <- 2.4
KNN_PER_MAL       <- 3L

# --------------------------- Conda / Python 绑定 ---------------------------
detect_conda <- function() {
  bin <- Sys.which("conda")
  if (!nzchar(bin)) {
    cand <- c("/opt/conda/bin/conda",
              file.path(PROJECT_DIR, "miniconda3", "bin", "conda"))
    cand <- cand[file.exists(cand)]
    if (length(cand)) bin <- cand[[1]]
  }
  if (!nzchar(bin)) stop("未找到 conda；请修正 PATH 或脚本内路径。", call. = FALSE)
  bin
}
CONDA_BIN <- detect_conda()
options(reticulate.conda_binary = CONDA_BIN)
Sys.setenv(RETICULATE_CONDA = CONDA_BIN)
envs <- tryCatch(reticulate::conda_list(), error = function(e) { message(e); NULL })
if (is.null(envs) || !any(envs$name == "TumorBoundary")) {
  stop("找不到 conda 环境 'TumorBoundary'（需安装 stlearn/tensorflow/umap-learn）。", call. = FALSE)
}
reticulate::use_condaenv("TumorBoundary", required = TRUE)

# --------------------------- spatial 解压与标准化 ---------------------------
gunzip_to <- function(src, dst){
  dir.create(dirname(dst), showWarnings = FALSE, recursive = TRUE)
  in_con  <- gzfile(src, "rb")
  out_con <- file(dst,  "wb")
  on.exit({ try(close(in_con), silent=TRUE); try(close(out_con), silent=TRUE) }, add=TRUE)
  repeat {
    buf <- readBin(in_con, what = "raw", n = 1048576L)
    if (!length(buf)) break
    writeBin(buf, out_con)
  }
  invisible(dst)
}

read_positions_any <- function(path_list, path_csv){
  if (file.exists(path_csv)) {
    pos <- suppressMessages(readr::read_csv(path_csv, show_col_types = FALSE))
    need <- c("barcode","in_tissue","array_row","array_col","pxl_row_in_fullres","pxl_col_in_fullres")
    colnames(pos) <- tolower(gsub("\\s+","_",colnames(pos)))
    map <- c("barcode","in_tissue","array_row","array_col","pxl_row_in_fullres","pxl_col_in_fullres")
    if (!all(map %in% colnames(pos))) stop("tissue_positions.csv 列名异常：", paste(colnames(pos), collapse=", "))
    pos <- pos[, map]; colnames(pos) <- need
    return(pos)
  }
  gz <- paste0(path_list, ".gz")
  con <- if (file.exists(path_list)) file(path_list, "rb") else if (file.exists(gz)) gzfile(gz, "rb") else NULL
  if (is.null(con)) stop("未找到 positions 文件：", path_list, " 或 ", gz)
  on.exit(try(close(con), silent=TRUE), add = TRUE)
  pos <- suppressWarnings(readr::read_csv(con, col_names = FALSE, show_col_types = FALSE))
  if (ncol(pos) < 6) stop("tissue_positions_list.csv 列数不足")
  colnames(pos)[1:6] <- c("barcode","in_tissue","array_row","array_col","pxl_row_in_fullres","pxl_col_in_fullres")
  pos <- pos[,1:6]
  return(pos)
}

write_positions_both <- function(pos, sp_dir){
  readr::write_csv(pos, file.path(sp_dir, "tissue_positions.csv"))
  readr::write_csv(pos, file.path(sp_dir, "tissue_positions_list.csv"), col_names = FALSE)
}

harvest_processed_spatial <- function(vis){
  sp <- file.path(vis, "spatial")
  dir.create(sp, showWarnings = FALSE, recursive = TRUE)

  patterns <- list(
    ".*_processed_spatial_tissue_lowres_image\\.png\\.gz$"   = file.path(sp, "tissue_lowres_image.png"),
    ".*_processed_spatial_tissue_hires_image\\.png\\.gz$"    = file.path(sp, "tissue_hires_image.png"),
    ".*_processed_spatial_scalefactors_json\\.json\\.gz$"    = file.path(sp, "scalefactors_json.json"),
    ".*_processed_spatial_tissue_positions_list\\.csv\\.gz$" = file.path(sp, "tissue_positions_list.csv"),
    ".*_processed_spatial_aligned_fiducials\\.jpg\\.gz$"     = file.path(sp, "aligned_fiducials.jpg"),
    ".*_processed_spatial_detected_tissue_image\\.jpg\\.gz$" = file.path(sp, "detected_tissue_image.jpg")
  )

  roots <- list.files(vis, pattern = "_processed_spatial_.*\\.gz$", full.names = TRUE)
  if (length(roots) == 0) return(invisible(sp))

  for (src in roots) {
    for (rx in names(patterns)) {
      if (grepl(rx, basename(src), ignore.case = TRUE)) {
        dst <- patterns[[rx]]
        if (!file.exists(dst)) {
          gunzip_to(src, dst)
          logi("[spatial] 解压: %s → %s", basename(src), dst)
        }
      }
    }
  }
  invisible(sp)
}

ensure_spatial_unpacked_and_standard <- function(vis){
  sp <- file.path(vis, "spatial")
  dir.create(sp, showWarnings = FALSE, recursive = TRUE)

  harvest_processed_spatial(vis)

  p_list <- file.path(sp, "tissue_positions_list.csv")
  p_csv  <- file.path(sp, "tissue_positions.csv")
  has_list <- file.exists(p_list) || file.exists(paste0(p_list, ".gz"))
  has_csv  <- file.exists(p_csv)
  if (!has_list && !has_csv) {
    p_csv_gz <- file.path(sp, "tissue_positions.csv.gz")
    if (file.exists(p_csv_gz)) {
      gunzip_to(p_csv_gz, p_csv)
      has_csv <- TRUE
    }
  }
  if (!has_list || !has_csv) {
    pos <- read_positions_any(p_list, p_csv)
    write_positions_both(pos, sp)
    logi("[spatial] 已标准化 positions：list.csv & .csv 均可用")
  }
  invisible(sp)
}

# --------------------------- 其他小工具 ---------------------------
read_png_any  <- function(path){ if (grepl("\\.gz$", path)) png::readPNG(gzcon(file(path,"rb"))) else png::readPNG(path) }
read_text_any <- function(path){ if (grepl("\\.gz$", path)) readr::read_file(gzcon(file(path,"rb"))) else readr::read_file(path) }
point_cex     <- function(n){ s <- 12000 / max(600, n); pmin(pmax(s/12, 0.25), 1.2) }

ensure_spatial_standard <- function(vis){
  sp <- file.path(vis, "spatial")
  positions_ok <- file.exists(file.path(sp,"tissue_positions_list.csv")) || file.exists(file.path(sp,"tissue_positions.csv"))
  scalef_ok    <- file.exists(file.path(sp,"scalefactors_json.json"))
  image_ok     <- file.exists(file.path(sp,"tissue_lowres_image.png")) || file.exists(file.path(sp,"tissue_hires_image.png"))
  if (!positions_ok || !scalef_ok || !image_ok) {
    stop("spatial/ 关键文件缺失（positions / scalefactors / tissue image）。", call. = FALSE)
  }
  invisible(sp)
}

ensure_resnet_weights <- function(){
  reticulate::py_run_string("
from tensorflow.keras.applications import ResNet50
ResNet50(weights='imagenet', include_top=False)
print('[keras] ResNet50 weights ready')
")
}

ensure_py_umap_env <- function(){
  if (!USE_PY_UMAP) return(invisible(TRUE))
  reticulate::py_run_string("
import importlib, sys
umap = importlib.import_module('umap')
importlib.import_module('umap.umap_')
try:
    pkg_res = importlib.import_module('pkg_resources')
    setattr(umap, 'pkg_resources', pkg_res)
except Exception as e:
    print('[pyUMAP] failed to attach pkg_resources:', e)
print('[pyUMAP]', sys.version.split()[0], '| umap-learn', getattr(umap,'__version__','unknown'))
")
  invisible(TRUE)
}

reembed_umap <- function(obj, assay = "Morph", dims = UMAP_DIMS, n_neighbors = UMAP_K){
  DefaultAssay(obj) <- assay
  obj <- FindNeighbors(obj, reduction = "pca", dims = dims, assay = assay, verbose = TRUE)

  ensure_py_umap_env()
  logi("[UMAP] 使用 Python umap-learn（metric='correlation'）")
  reticulate::py_run_string("import umap, pkg_resources; umap.pkg_resources = pkg_resources")

  obj <- RunUMAP(
    obj, reduction = "pca", dims = dims, assay = assay,
    umap.method = "umap-learn", metric = "correlation",
    n.neighbors = n_neighbors, min.dist = 0.3, verbose = TRUE
  )
  obj
}

# --------------------------- BoundaryDefine 依赖函数（带修复与日志） ---------------------------
# nbrs: 与包内一致
nbrs <- function(df_j, MalCellIDAdd, CellIDRaw) {
  nbrs_of_Mal <- lapply(MalCellIDAdd, function(id) {
    nbs <- df_j[[id]]
    nbs <- nbs[!nbs %in% CellIDRaw]
  })
  names(nbrs_of_Mal) <- MalCellIDAdd
  return(nbrs_of_Mal)
}

# find_neighbors: 改用 lapply 保证返回 list
find_neighbors <- function(position, radius, method = c("manhattan", "euclidean")) {
  method <- match.arg(method)
  pdist <- as.matrix(stats::dist(as.matrix(position[, c("imagecol", "imagerow")]), method = method))
  neighbors <- (pdist <= radius & pdist > 0)
  rn <- rownames(position)
  df_j2 <- lapply(seq_len(nrow(position)), function(i) rn[which(neighbors[i, ])])
  names(df_j2) <- rn
  return(df_j2)
}

.summarize_df_j <- function(df_j, tag = "df_j") {
  deg <- if (length(df_j)) vapply(df_j, length, integer(1)) else integer(0)
  nodes <- length(deg)
  edges <- sum(deg)
  nonzero <- sum(deg > 0)
  zero <- sum(deg == 0)
  med <- if (nodes) stats::median(deg) else 0
  mx  <- if (nodes) max(deg) else 0
  logi("[BD-debug] %s: nodes=%d, edges(sum deg)=%d, nonzero=%d, zero=%d, median_deg=%.1f, max_deg=%d",
       tag, nodes, edges, nonzero, zero, med, mx)
  invisible(list(nodes = nodes, edges = edges, nonzero = nonzero, zero = zero, median_deg = med, max_deg = mx))
}

# compute_interspot_distances: 自动选择 normal vs swapped（关键修复点）
compute_interspot_distances <- function(position, scale.factor = 1.05, force = c("auto","normal","swapped")) {
  force <- match.arg(force)
  need <- c("row", "col", "imagerow", "imagecol")
  if (!all(need %in% colnames(position))) {
    stop("[compute_interspot_distances] position 缺少列：", paste(setdiff(need, colnames(position)), collapse=", "))
  }

  logi("[BD-debug] position cols: %s", paste(colnames(position), collapse = ","))

  rr <- range(position$row, na.rm = TRUE)
  cc <- range(position$col, na.rm = TRUE)
  ir <- range(position$imagerow, na.rm = TRUE)
  ic <- range(position$imagecol, na.rm = TRUE)
  logi("[BD-debug] coord range: row=[%s,%s], col=[%s,%s], imagerow=[%.1f,%.1f], imagecol=[%.1f,%.1f]",
       as.integer(rr[1]), as.integer(rr[2]),
       as.integer(cc[1]), as.integer(cc[2]),
       ir[1], ir[2], ic[1], ic[2])

  safe_lm <- function(y, x){
    out <- tryCatch({
      m <- stats::lm(y ~ x)
      list(slope = unname(stats::coef(m)[2]),
           r2    = unname(summary(m)$r.squared))
    }, error = function(e){
      list(slope = NA_real_, r2 = NA_real_)
    })
    out
  }

  # normal: imagecol ~ col, imagerow ~ row
  fx_n <- safe_lm(position$imagecol, position$col)
  fy_n <- safe_lm(position$imagerow, position$row)
  score_n <- abs(fx_n$slope) + abs(fy_n$slope)
  qn <- mean(c(fx_n$r2, fy_n$r2), na.rm = TRUE)

  # swapped: imagecol ~ row, imagerow ~ col
  fx_s <- safe_lm(position$imagecol, position$row)
  fy_s <- safe_lm(position$imagerow, position$col)
  score_s <- abs(fx_s$slope) + abs(fy_s$slope)
  qs <- mean(c(fx_s$r2, fy_s$r2), na.rm = TRUE)

  logi("[BD-debug] interspot-fit normal : slope(imagecol~col)=%.4f (R2=%.3f), slope(imagerow~row)=%.4f (R2=%.3f), score=%.4f",
       fx_n$slope, fx_n$r2, fy_n$slope, fy_n$r2, score_n)
  logi("[BD-debug] interspot-fit swapped: slope(imagecol~row)=%.4f (R2=%.3f), slope(imagerow~col)=%.4f (R2=%.3f), score=%.4f",
       fx_s$slope, fx_s$r2, fy_s$slope, fy_s$r2, score_s)

  choice <- "normal_row_col"
  xdist <- fx_n$slope
  ydist <- fy_n$slope

  if (force == "normal") {
    choice <- "normal_row_col"
    xdist <- fx_n$slope
    ydist <- fy_n$slope
  } else if (force == "swapped") {
    choice <- "swapped_row_col"
    xdist <- fx_s$slope
    ydist <- fy_s$slope
  } else {
    # auto：优先选拟合质量更高的；若质量接近，选 score 更大的
    if (is.finite(qs) && is.finite(qn)) {
      if (qs > qn + 0.15) {
        choice <- "swapped_row_col"; xdist <- fx_s$slope; ydist <- fy_s$slope
      } else if (qn > qs + 0.15) {
        choice <- "normal_row_col";  xdist <- fx_n$slope; ydist <- fy_n$slope
      } else {
        if (score_s > score_n) {
          choice <- "swapped_row_col"; xdist <- fx_s$slope; ydist <- fy_s$slope
        } else {
          choice <- "normal_row_col";  xdist <- fx_n$slope; ydist <- fy_n$slope
        }
      }
    } else {
      if (is.finite(score_s) && (!is.finite(score_n) || score_s > score_n)) {
        choice <- "swapped_row_col"; xdist <- fx_s$slope; ydist <- fy_s$slope
      }
    }
  }

  radius <- (abs(xdist) + abs(ydist)) * scale.factor
  logi("[BD-debug] interspot-choice=%s (force=%s) => xdist=%.4f, ydist=%.4f, radius=%.4f (scale.factor=%.2f)",
       choice, force, xdist, ydist, radius, scale.factor)

  list(
    xdist = xdist,
    ydist = ydist,
    radius = radius,
    choice = choice,
    scale.factor = scale.factor,
    fit = list(
      normal = list(x = fx_n, y = fy_n, score = score_n, q = qn),
      swapped = list(x = fx_s, y = fy_s, score = score_s, q = qs)
    )
  )
}

# make_neighbor_graph: 先用 lm_auto 半径；若图太稀疏则用 NN fallback
make_neighbor_graph <- function(position,
                                method = NEIGHBOR_METHOD,
                                scale.factor = NEIGHBOR_SCALE_FACTOR,
                                force_fit = NEIGHBOR_FORCE_FIT,
                                nn_sample_n = NN_FALLBACK_SAMPLE_N,
                                nn_q = NN_FALLBACK_Q,
                                nn_max_mult = NN_FALLBACK_MAX_MULT,
                                nn_step = NN_FALLBACK_STEP,
                                min_edges_ok = NEIGHBOR_MIN_EDGES_OK,
                                knn_k = NN_FALLBACK_K) {

  force_fit <- match.arg(force_fit, c("auto","normal","swapped"))

  dists <- compute_interspot_distances(position = position, scale.factor = scale.factor, force = force_fit)
  df_j  <- find_neighbors(position = position, radius = dists$radius, method = method)
  s0    <- .summarize_df_j(df_j, tag = sprintf("df_j(auto,r=%.2f)", dists$radius))

  strategy <- if (force_fit == "auto") "lm_auto" else paste0("lm_force_", force_fit)

  # 判断是否“明显坏图”
  bad <- (s0$edges < min_edges_ok) || (s0$max_deg <= 0) || (s0$nonzero <= 0)

  if (!bad) {
    return(list(df_j = df_j, dists = dists, strategy = strategy))
  }

  logi("[BD-debug] neighbor graph too sparse -> NN fallback (edges=%d, max_deg=%d, nonzero=%d)",
       s0$edges, s0$max_deg, s0$nonzero)

  coords <- as.matrix(position[, c("imagecol", "imagerow")])
  n <- nrow(coords)
  if (n < 10L) {
    warning("[BD-debug] too few spots for NN fallback; returning lm graph anyway")
    return(list(df_j = df_j, dists = dists, strategy = paste0(strategy, "_too_few_for_nn")))
  }

  set.seed(1)
  idx <- sample(seq_len(n), size = min(n, as.integer(nn_sample_n)))
  cs  <- coords[idx, , drop = FALSE]

  dm <- as.matrix(stats::dist(cs, method = method))
  diag(dm) <- Inf

  k <- min(as.integer(knn_k), nrow(dm) - 1L)
  dk <- apply(dm, 1, function(x) sort(x, partial = k)[k])
  base <- as.numeric(stats::quantile(dk, probs = nn_q, na.rm = TRUE, names = FALSE))
  base_r <- base * scale.factor

  logi("[BD-debug] nn-fallback: k=%d, q=%.2f -> base_radius=%.4f (before mult)", k, nn_q, base_r)

  last_df <- df_j
  last_r  <- dists$radius

  mults <- seq(1.0, nn_max_mult, by = nn_step)
  for (m in mults) {
    r <- base_r * m
    df_try <- find_neighbors(position = position, radius = r, method = method)
    s1 <- .summarize_df_j(df_try, tag = sprintf("df_j(nn,r=%.2f,m=%.1f)", r, m))

    last_df <- df_try
    last_r  <- r

    ok <- (s1$edges >= min_edges_ok) && (s1$max_deg > 0) && (s1$nonzero > 0)
    if (ok) {
      d2 <- dists
      d2$radius <- r
      d2$choice <- paste0(dists$choice, "+nn")
      return(list(df_j = df_try, dists = d2, strategy = "nn_fallback"))
    }
  }

  warning("[BD-debug] NN fallback still sparse; using last NN radius anyway.")
  d2 <- dists
  d2$radius <- last_r
  d2$choice <- paste0(dists$choice, "+nn_last")
  return(list(df_j = last_df, dists = d2, strategy = "nn_fallback_last"))
}

# ClusterUpdate: 与包内一致（拷贝保底）
ClusterUpdate <- function(MalCellIDN,
                          position,
                          df_j,
                          UMAPembeddings,
                          NormalCellID,
                          BdyCellID,
                          MalCellID,
                          x) {
  P <- lapply(MalCellIDN, function(i) {
    ncellID <- df_j[[i]]
    cpos <- UMAPembeddings[i, , drop = FALSE]
    npos <- UMAPembeddings[ncellID, , drop = FALSE]

    nMalID <- ncellID[ncellID %in% MalCellID]
    CiMal <- data.frame(t(apply(rbind(npos[nMalID, , drop = FALSE], cpos), 2, mean)))
    rMal <- unlist(lapply(c(nMalID, i), function(id) {
      sqrt(sum((rbind(npos, cpos)[id, ] - CiMal)^2))
    }))

    nBdyID <- ncellID[ncellID %in% BdyCellID]
    nbrsID <- ncellID[!ncellID %in% MalCellID & !ncellID %in% BdyCellID & !ncellID %in% NormalCellID]

    if (length(nbrsID) == 0L) {
      return(data.frame(cellID = character(0), cluster = character(0), stringsAsFactors = FALSE))
    }

    if (length(nBdyID) <= 1) {
      p <- lapply(nbrsID, function(id) sqrt(sum((npos[id, ] - CiMal)^2)))
      d <- data.frame(cellID = nbrsID, p1 = unlist(p), p2 = unlist(p), stringsAsFactors = FALSE)
      d$cluster <- unlist(lapply(nbrsID, function(id) {
        ifelse(d[d$cellID == id, ]$p1 <= 0.8 * max(rMal), "Mal", "Bdy")
      }))
    } else {
      CiBdy <- data.frame(t(apply(npos[nBdyID, , drop = FALSE], 2, mean)))
      rBdy <- unlist(lapply(nBdyID, function(id) sqrt(sum((npos[id, ] - CiBdy)^2))))

      p1 <- lapply(nbrsID, function(id) sqrt(sum((npos[id, ] - CiMal)^2)))
      p2 <- lapply(nbrsID, function(id) sqrt(sum((npos[id, ] - CiBdy)^2)))
      d <- data.frame(cellID = nbrsID, p1 = unlist(p1), p2 = unlist(p2), stringsAsFactors = FALSE)
      d$cluster <- unlist(lapply(nbrsID, function(id) {
        ifelse(d[d$cellID == id, ]$p1 <= 0.8 * max(rMal) & d[d$cellID == id, ]$p2 > max(rBdy), "Mal", "Bdy")
      }))
    }
    return(d)
  })
  names(P) <- MalCellIDN

  PDF <- do.call(rbind, lapply(P, data.frame))
  if (is.null(PDF) || nrow(PDF) == 0L) {
    return(data.frame(CellID = character(0), Location = character(0), stringsAsFactors = FALSE))
  }

  rownames(PDF) <- NULL
  Cluster <- as.data.frame.array(table(PDF$cellID, PDF$cluster))

  aa_try <- try(
    aa <- as.character(lapply(rownames(Cluster), function(cellID) {
      ifelse(Cluster[cellID, ]$Mal > 0, paste("Mal", x, sep = ""), "Bdy")
    })),
    silent = TRUE
  )
  if (!inherits(aa_try, "try-error")) {
    Cluster$Location <- aa
  } else {
    Cluster$Location <- rep("Bdy", nrow(Cluster))
  }
  ClusterNew <- data.frame(CellID = rownames(Cluster), Location = as.character(Cluster$Location), stringsAsFactors = FALSE)
  return(ClusterNew)
}

# --------------------------- 最小修复：SME colnames 丢失时从磁盘读回 ---------------------------
find_sme_mtx <- function(outdir, sample){
  cand <- c(
    file.path(outdir, sprintf("%s_raw_SME_normalizeA.mtx", sample)),
    file.path(outdir, sprintf("%s_raw_SME_normalized.mtx", sample))
  )
  cand <- cand[file.exists(cand)]
  if (length(cand)) return(cand[[1]])
  r <- list.files(outdir, pattern = sprintf("^%s.*SME.*\\.mtx$", sample), full.names = TRUE, recursive = TRUE)
  if (length(r)) return(r[[1]])
  NA_character_
}

repair_from_SME <- function(TumorST, InDir, Sample, OutDir, res = RES_CLUST){
  message("[repair] 进入最小修复：忽略返回值，改从磁盘读取 SME 矩阵")
  reticulate::source_python(system.file("python/Rusedtile.py", package = "Cottrazm"))
  invisible(ME_normalize(inDir = InDir, outDir = OutDir, sample = Sample))

  mtx_path <- find_sme_mtx(OutDir, Sample)
  if (is.na(mtx_path)) stop("[repair] 未找到 SME 矩阵 .mtx 文件；请检查 Cottrazm 版本与写入权限。")
  logi("[repair] 读取 SME 矩阵：%s", mtx_path)
  M <- Matrix::readMM(mtx_path)

  cells <- colnames(TumorST@assays$Spatial@counts)
  genes <- rownames(TumorST@assays$Spatial@counts)

  nr <- nrow(M); nc <- ncol(M)
  logi("[repair] SME 读入维度：%dx%d（行×列）", nr, nc)
  logi("[repair] 参考（cells=%d, genes=%d）", length(cells), length(genes))

  orientation <- NA_character_
  if (nr == length(cells) && nc == length(genes)) {
    orientation <- "Spots_by_Genes"
    rownames(M) <- cells; colnames(M) <- genes
    counts_gxspots <- Matrix::t(M)
  } else if (nr == length(genes) && nc == length(cells)) {
    orientation <- "Genes_by_Spots"
    rownames(M) <- genes; colnames(M) <- cells
    counts_gxspots <- M
  } else {
    stop(sprintf("[repair] SME 维度与(细胞=%d, 基因=%d)均不匹配（当前=%dx%d）。",
                 length(cells), length(genes), nr, nc))
  }
  logi("[repair] 判断方向：%s → counts 矩阵维度（Genes×Spots）=%dx%d",
       orientation, nrow(counts_gxspots), ncol(counts_gxspots))

  MorphMatirxSeurat <- CreateSeuratObject(counts = counts_gxspots)
  keep <- intersect(colnames(MorphMatirxSeurat), colnames(TumorST))
  if (length(keep) < 10L) stop("[repair] SME 返回条码数量过少；请核对条码一致性。")
  MorphMatirxSeurat  <- subset(MorphMatirxSeurat, cells = keep)
  TumorST            <- subset(TumorST, cells = keep)
  TumorST@assays$Morph <- MorphMatirxSeurat@assays$RNA
  DefaultAssay(TumorST) <- "Morph"

  TumorST <- NormalizeData(TumorST, assay = "Morph", verbose = TRUE)
  TumorST <- FindVariableFeatures(TumorST, assay = "Morph",
                                  mean.function = ExpMean, dispersion.function = LogVMR, verbose = TRUE)
  TumorST <- ScaleData(TumorST, assay = "Morph", verbose = TRUE)
  TumorST <- RunPCA(TumorST, npcs = max(UMAP_DIMS), verbose = TRUE, assay = "Morph")
  TumorST <- reembed_umap(TumorST, assay = "Morph", dims = UMAP_DIMS, n_neighbors = UMAP_K)
  TumorST <- FindNeighbors(TumorST, reduction = "pca", dims = UMAP_DIMS, assay = "Morph", verbose = TRUE)
  TumorST <- FindClusters(TumorST, resolution = res, algorithm = 1, graph.name = "Morph_snn", verbose = TRUE)
  TumorST@meta.data$seurat_clusters <- TumorST@meta.data[, paste0("Morph_snn_res.", res)]

  Normalfeatures <- c("PTPRC","CD2","CD3D","CD3E","CD3G","CD5","CD7","CD79A","MS4A1","CD19")
  m <- TumorST@assays$Morph@data
  TumorST@meta.data$NormalScore <- colMeans(as.matrix(m[rownames(m) %in% Normalfeatures, , drop=FALSE]), na.rm=TRUE)

  infer_fp <- file.path(OutDir, "InferCNV", "CellAnnotation.txt")
  if (REPAIR_WRITES_CELLANN) {
    dir.create(dirname(infer_fp), recursive = TRUE, showWarnings = FALSE)
    cellAnn <- data.frame(CellID = colnames(TumorST),
                          DefineTypes = as.character(TumorST@meta.data$seurat_clusters),
                          check.names = FALSE)
    write.table(cellAnn, infer_fp, sep="\t", row.names=FALSE, col.names=FALSE, quote=FALSE)
    logi("[repair] 已生成 InferCNV/CellAnnotation.txt ：%s", infer_fp)
  } else {
    logi("[repair] 按要求不代写 CellAnnotation.txt")
  }
  attr(TumorST, "repair_info") <- list(mtx_path = mtx_path, orientation = orientation)
  return(TumorST)
}

infer_mal_labels <- function(TS, n_top = 2L){
  md <- TS@meta.data
  if (!all(c("CNVLabel","cnv_score") %in% colnames(md))) stop("[seed] 缺少 CNVLabel/cnv_score → STCNV/Score 可能未成功。")
  lbl <- if (is.factor(md$CNVLabel)) as.character(md$CNVLabel) else as.character(md$CNVLabel)
  st <- md %>% mutate(CNVLabel = lbl) %>%
    group_by(CNVLabel) %>%
    summarise(m = mean(cnv_score, na.rm=TRUE), n = n(), .groups="drop") %>%
    arrange(desc(m))
  labs <- head(st$CNVLabel, n_top)
  hit  <- sum(lbl %in% labs)
  list(labels = labs, hit = hit, table = st)
}

# ------------------- 修改过的：try_boundary_with_seed_growth -------------------
try_boundary_with_seed_growth <- function(TumorST, OutDir, Sample,
                                          topn_init = MAL_TOPN_INIT,
                                          topn_max  = MAL_TOPN_MAX,
                                          min_seeds = MAL_MIN_SEEDS_FOR_BD){
  last_err   <- NULL
  last_label <- NULL
  last_hit   <- NA_integer_

  for (topn in seq.int(topn_init, topn_max)) {
    iml <- infer_mal_labels(TumorST, n_top = topn)
    MalLabel <- iml$labels
    seed_hit <- iml$hit

    last_label <- MalLabel
    last_hit   <- seed_hit

    logi("[seed] 尝试 Top-%d 恶性标签：%s（命中=%d）",
         topn, paste(MalLabel, collapse=","), seed_hit)
    if (seed_hit < min_seeds) {
      warning(sprintf("[seed] 种子覆盖不足（%d < %d）—— 继续增大 TopN 尝试。",
                      seed_hit, min_seeds))
    }

    bd_try <- tryCatch({
      BoundaryDefine_relaxed(
        TumorST  = TumorST,
        MalLabel = MalLabel,
        OutDir   = OutDir,
        Sample   = Sample
      )
    }, error = function(e){
      last_err <<- conditionMessage(e)
      NULL
    })

    if (!is.null(bd_try)) {
      cols <- intersect(c("Location","Region","Boundary","Group","LabelNew"),
                        colnames(bd_try@meta.data))
      if (length(cols) > 0) {
        logi("[BoundaryDefine_relaxed] 成功（Top-%d）。", topn)
        return(list(ok = TRUE,
                    obj = bd_try,
                    region_col = cols[1],
                    MalLabel   = MalLabel,
                    hit        = seed_hit))
      }
    }
  }
  warning("[BoundaryDefine_relaxed] 经过 TopN 扩张仍失败；最后错误为：\n", last_err)

  return(list(ok = FALSE,
              obj = TumorST,
              region_col = NULL,
              MalLabel = last_label,
              hit = last_hit))
}

# ------------------- BoundaryDefine_relaxed（修复邻居扩张 + 强日志） -------------------
BoundaryDefine_relaxed <- function(TumorST,
                                   MalLabel = NULL,
                                   OutDir = NULL,
                                   Sample = Sample,
                                   cnv_cluster_frac   = 0.30,
                                   umap_ratio         = 0.75,
                                   min_new_mal        = 1L,
                                   min_new_neighbors  = 1L,
                                   max_rounds         = 6L) {
  if (is.null(OutDir)) {
    OutDir <- paste0(getwd(), "/", Sample, "/")
    dir.create(OutDir, showWarnings = FALSE, recursive = TRUE)
  }

  if (!"umap" %in% names(TumorST@reductions)) stop("[BoundaryDefine_relaxed] TumorST 缺少 umap reduction")

  # UMAP
  UMAPembeddings <- as.data.frame(TumorST@reductions$umap@cell.embeddings %>%
                                    set_colnames(c("x", "y")))

  # 空间坐标
  slice <- names(TumorST@images)[1]
  position <- data.frame(TumorST@images[[slice]]@coordinates)
  position$spot.ids <- rownames(position)

  # 邻接图（关键：用 make_neighbor_graph）
  ng <- make_neighbor_graph(
    position     = position,
    method       = NEIGHBOR_METHOD,
    scale.factor = NEIGHBOR_SCALE_FACTOR,
    force_fit    = NEIGHBOR_FORCE_FIT,
    nn_sample_n  = NN_FALLBACK_SAMPLE_N,
    nn_q         = NN_FALLBACK_Q,
    nn_max_mult  = NN_FALLBACK_MAX_MULT,
    nn_step      = NN_FALLBACK_STEP,
    min_edges_ok = NEIGHBOR_MIN_EDGES_OK,
    knn_k        = NN_FALLBACK_K
  )
  df_j <- ng$df_j
  logi("[BD-debug] neighbor graph strategy=%s | final radius=%.3f",
       ng$strategy, ng$dists$radius)

  ## ---------- [debug 3.1] df_j 与 meta.data 的基本对齐情况 ----------
  logi("[BD-debug] #df_j spots = %d", length(df_j))
  logi("[BD-debug] #meta spots = %d", nrow(TumorST@meta.data))
  logi("[BD-debug] overlap(names(df_j), rownames(meta)) = %d",
       sum(names(df_j) %in% rownames(TumorST@meta.data)))
  logi("[BD-debug] example df_j name: %s", head(names(df_j), 1))
  logi("[BD-debug] example meta rowname: %s", head(rownames(TumorST@meta.data), 1))

  # 恶性标签
  if (is.null(MalLabel)) {
    MalLabel <-
      order(unlist(lapply(
        split(
          TumorST@meta.data[, c("CNVLabel", "cnv_score")],
          TumorST@meta.data[, c("CNVLabel", "cnv_score")]$CNVLabel
        ),
        function(test) median(test$cnv_score, na.rm = TRUE)
      )), decreasing = TRUE)[1:2]
  }

  MalCellID <- rownames(TumorST@meta.data[TumorST@meta.data$CNVLabel %in% MalLabel, , drop=FALSE])

  logi("[BD-debug] Mal seeds total = %d", length(MalCellID))
  logi("[BD-debug] Mal seeds that appear in df_j = %d",
       sum(MalCellID %in% names(df_j)))

  # Normal cluster
  NormalCluster <- levels(TumorST$seurat_clusters)[order(unlist(lapply(
    split(
      TumorST@meta.data[, c("seurat_clusters", "NormalScore")],
      TumorST@meta.data[, c("seurat_clusters", "NormalScore")]$seurat_clusters
    ),
    function(test) mean(test$NormalScore, na.rm = TRUE)
  )), decreasing = TRUE)[1]]
  NormalCellID <- rownames(TumorST@meta.data[TumorST@meta.data$seurat_clusters == NormalCluster, , drop=FALSE])

  # 恶性 cluster
  CNV_seurat_df <- as.data.frame.array(
    table(TumorST@meta.data$CNVLabel, TumorST@meta.data$seurat_clusters)
  )[MalLabel, , drop = FALSE]

  ClusterID <- c()
  for (cluster in levels(TumorST@meta.data$seurat_clusters)) {
    sub_cluster_colsum <- sum(CNV_seurat_df[, cluster])
    if (sub_cluster_colsum >
        table(TumorST@meta.data$seurat_clusters)[cluster] * cnv_cluster_frac) {
      ClusterID <- c(ClusterID, cluster)
    }
  }

  CiMal <- tibble::tibble(cluster = ClusterID)
  CiMal <- CiMal %>%
    dplyr::mutate(sub_MalCellID = purrr::map(.x = cluster, .f = function(.x) {
      intersect(MalCellID,
                rownames(TumorST@meta.data[TumorST@meta.data$seurat_clusters == .x, , drop=FALSE]))
    })) %>%
    dplyr::mutate(sub_CiMal = purrr::map(.x = sub_MalCellID, .f = function(.x) {
      if (length(.x) == 0L) return(c(x = NA_real_, y = NA_real_))
      apply(UMAPembeddings[.x, , drop = FALSE], 2, mean)
    }))

  CiNormal <- apply(UMAPembeddings[NormalCellID, , drop = FALSE], 2, mean)

  # 几何过滤
  MalCellIDsi <- purrr::map2(
    .x = CiMal$sub_MalCellID,
    .y = CiMal$sub_CiMal,
    function(.x, .y) {
      if (length(.x) == 0L || any(is.na(.y))) return(character(0))
      sub_MalCellsi <- lapply(.x, function(id) {
        pos <- UMAPembeddings[id, ]
        rt  <- sqrt(sum((pos - .y)^2))
        rn  <- sqrt(sum((pos - CiNormal)^2))
        if (rt < umap_ratio * rn) return(id)
        NULL
      }) %>% unlist()
      return(sub_MalCellsi)
    }
  ) %>% unlist()

  logi("[BoundaryDefine_relaxed] 初始 CNV 种子数 = %d", length(MalCellID))
  logi("[BoundaryDefine_relaxed] UMAP 几何筛选后 MalCellIDsi = %d", length(MalCellIDsi))

  if (length(MalCellIDsi) < 3L) {
    logi("[BoundaryDefine_relaxed] UMAP 筛选后恶性种子过少（%d），回退为纯 CNV 种子。",
         length(MalCellIDsi))
    MalCellIDsi <- MalCellID
  }

  # 处理“孤立点”
  MalCellIDL <- lapply(MalCellIDsi, function(name) {
    ifelse(length(df_j[[name]][df_j[[name]] %in% MalCellIDsi]) == 0, name, NA)
  }) %>% unlist() %>% stats::na.omit()

  BdyCellID <- character(0)

  # 孤立点扩展候选
  nbrs_of_MalL <- if (length(MalCellIDL) > 0L) {
    nbrs(df_j = df_j, MalCellIDAdd = MalCellIDL, CellIDRaw = c(MalCellIDsi, NormalCellID, BdyCellID))
  } else {
    list()
  }
  logi("[BoundaryDefine_relaxed] 孤立恶性种子候选新邻居数 = %d",
       length(unique(unlist(nbrs_of_MalL))))

  # ClusterL 可能为空，需保护
  ClusterL <- data.frame(CellID = character(0), Location = character(0), stringsAsFactors = FALSE)
  if (length(nbrs_of_MalL) > 0L && length(unique(unlist(nbrs_of_MalL))) > 0L) {
    tmp <- do.call(rbind, lapply(names(nbrs_of_MalL), function(celll) {
      sub <- TumorST@meta.data[celll, ]$seurat_clusters
      nbrs_of_celll <- nbrs_of_MalL[[celll]]
      if (length(nbrs_of_celll) == 0L) return(NULL)

      do.call(rbind, lapply(nbrs_of_celll, function(idl) {
        pos <- UMAPembeddings[idl, ]
        rt  <- sqrt(sum((pos - unlist(CiMal[CiMal$cluster == sub, ]$sub_CiMal))^2))
        rn  <- sqrt(sum((pos - CiNormal)^2))
        data.frame(CellID = idl,
                   Location = ifelse(rt < umap_ratio * rn, "Mal", "Bdy"),
                   stringsAsFactors = FALSE)
      }))
    }))

    if (!is.null(tmp) && nrow(tmp) > 0L) {
      tab <- as.data.frame.array(table(tmp$CellID, tmp$Location))
      aa_try <- try(
        aa <- as.character(lapply(rownames(tab), function(spotID) {
          ifelse(tab[spotID, ]$Mal > 0, "Mal", "Bdy")
        })),
        silent = TRUE
      )
      if (!inherits(aa_try, "try-error")) tab$Location <- aa else tab$Location <- rep("Bdy", nrow(tab))
      ClusterL <- data.frame(CellID = rownames(tab), Location = as.character(tab$Location), stringsAsFactors = FALSE)
    }
  }

  # prepare initial IDs for repeat
  MalCellID  <- unique(c(MalCellIDsi, ClusterL[ClusterL$Location == "Mal", ]$CellID))
  BdyCellID  <- unique(as.character(ClusterL[ClusterL$Location == "Bdy", ]$CellID))

  if (length(MalCellID) == 0L) {
    logi("[BoundaryDefine_relaxed] 没有恶性种子（MalCellID=0），直接返回原始对象。")
    print("Stop at n = 0 (no malignant seeds)")
    return(TumorST)
  }

  # debug：孤立扩展后计数
  logi("[BD-debug] after lonely-fix: |Mal|=%d, |Bdy|=%d, |Normal|=%d",
       length(MalCellID), length(BdyCellID), length(NormalCellID))

  # debug：恶性种子 raw 邻居 & 未标记邻居
  raw_nbrs <- unique(unlist(df_j[MalCellID]))
  logi("[BD-debug] raw neighbors of all Mal seeds (no label filter) = %d", length(raw_nbrs))
  cand_nbrs <- setdiff(raw_nbrs, c(MalCellID, NormalCellID, BdyCellID))
  logi("[BD-debug] unlabeled neighbors of Mal seeds (can be expanded) = %d", length(cand_nbrs))

  MalCellIDN <- MalCellID
  n          <- 1L
  TumorSTn   <- TumorST

  logi("[BoundaryDefine_relaxed] 进入迭代前 MalCellIDN = %d", length(MalCellIDN))

  Clustern <- rbind(
    data.frame(CellID = NormalCellID, Location = rep("Normal", length(NormalCellID)), stringsAsFactors = FALSE),
    data.frame(CellID = MalCellID,    Location = rep("Mal",    length(MalCellID)),    stringsAsFactors = FALSE),
    data.frame(CellID = BdyCellID,    Location = rep("Bdy",    length(BdyCellID)),    stringsAsFactors = FALSE)
  )

  repeat {
    if (length(MalCellIDN) < min_new_mal) {
      print(paste("Stop at n = ", (n - 1L), sep = ""))
      return(TumorSTn)
    }

    nbrs_of_Mal <- nbrs(
      df_j         = df_j,
      MalCellIDAdd = MalCellIDN,
      CellIDRaw    = c(MalCellID, NormalCellID, BdyCellID)
    )

    total_new <- length(unique(unlist(nbrs_of_Mal)))
    logi("[BoundaryDefine_relaxed] 本轮候选新邻居数 = %d", total_new)
    logi("[BD-debug] iter %d: |Mal|=%d, |Bdy|=%d, |Normal|=%d, new_neighbors=%d",
         n, length(MalCellID), length(BdyCellID), length(NormalCellID), total_new)

    if (total_new < min_new_neighbors) {
      print(paste("Stop at n = ", (n - 1L), sep = ""))
      return(TumorSTn)
    }

    # 子集化：把新邻居也加进来
    TumorSTn <- subset(TumorST, cells = c(unique(unlist(nbrs_of_Mal)),
                                         MalCellID, NormalCellID, BdyCellID))

    TumorSTn@meta.data$Label <- Clustern$Location[
      match(rownames(TumorSTn@meta.data), Clustern$CellID)
    ]

    if (n == 1L){
      TumorSTn@meta.data$Label <- factor(TumorSTn@meta.data$Label, levels = c("Normal","Bdy","Mal"))
    } else {
      TumorSTn@meta.data$Label <- factor(
        TumorSTn@meta.data$Label,
        levels = c("Normal", "Bdy", "Mal", paste("Mal", c(1:(n-1L)), sep = ""))
      )
    }

    # nbr location define
    ClusterAdd <- ClusterUpdate(
      x = n,
      position = position,
      df_j = df_j,
      UMAPembeddings = UMAPembeddings,
      MalCellIDN = MalCellIDN,
      BdyCellID = BdyCellID,
      NormalCellID = NormalCellID,
      MalCellID = MalCellID
    )

    if (!is.null(ClusterAdd) && nrow(ClusterAdd) > 0L) {
      Clustern <- rbind(Clustern, ClusterAdd)
    }

    TumorSTn@meta.data$LabelNew <- Clustern$Location[
      match(rownames(TumorSTn@meta.data), as.character(Clustern$CellID))
    ]
    TumorSTn@meta.data$LabelNew <- factor(
      TumorSTn@meta.data$LabelNew,
      levels = c("Normal", "Bdy", "Mal", paste("Mal", c(1:n), sep = ""))
    )

    # 画图（去掉 scale_fill_manual，避免重复 scale warning）
    pdf(paste0(OutDir, Sample, "_with_nbrs", n, ".pdf"), width = 7, height = 7)
    print(SpatialDimPlot(TumorSTn,
                         cols = c("#33a02c", "#1f78b4",
                                  rev(c("#fef0d9", "#fdd49e", "#fdbb84",
                                        "#fc8d59", "#ef6548", "#d7301f", "#990000"))[1:n]),
                         group.by = "Label"))
    dev.off()

    pdf(paste0(OutDir, Sample, "_reduction_with_nbrs", n, ".pdf"), width = 7, height = 7)
    print(DimPlot(TumorSTn,
                  cols = c("#33a02c", "#1f78b4",
                           rev(c("#fef0d9", "#fdd49e", "#fdbb84",
                                 "#fc8d59", "#ef6548", "#d7301f", "#990000"))[1:n]),
                  group.by = "Label") +
            theme(axis.title = element_blank(), axis.ticks = element_blank(),
                  axis.line  = element_blank(), axis.text  = element_blank()) +
            labs(title = NULL))
    dev.off()

    pdf(paste0(OutDir, Sample, "_out_", n, ".pdf"), width = 7, height = 7)
    print(SpatialDimPlot(TumorSTn,
                         group.by = "LabelNew",
                         cols = c("#33a02c", "#1f78b4",
                                  rev(c("#fef0d9", "#fdd49e", "#fdbb84",
                                        "#fc8d59", "#ef6548", "#d7301f", "#990000"))[1:(n + 1L)])))
    dev.off()

    pdf(paste0(OutDir, Sample, "_reduction_out_", n, ".pdf"), width = 7, height = 7)
    print(DimPlot(TumorSTn,
                  group.by = "LabelNew",
                  cols = c("#33a02c", "#1f78b4",
                           rev(c("#fef0d9", "#fdd49e", "#fdbb84",
                                 "#fc8d59", "#ef6548", "#d7301f", "#990000"))[1:(n + 1L)])) +
            theme(axis.title = element_blank(), axis.ticks = element_blank(),
                  axis.line  = element_blank(), axis.text  = element_blank()) +
            labs(title = NULL))
    dev.off()

    # 更新集合
    MalCellID  <- rownames(TumorSTn@meta.data[
      TumorSTn@meta.data$LabelNew %in% c("Mal", paste("Mal", c(1:n), sep = "")), , drop=FALSE
    ])
    MalCellIDN <- rownames(TumorSTn@meta.data[
      TumorSTn@meta.data$LabelNew %in% paste("Mal", n, sep = ""), , drop=FALSE
    ])
    BdyCellID  <- rownames(TumorSTn@meta.data[TumorSTn$LabelNew == "Bdy", , drop=FALSE])

    n <- n + 1L
    if (n > max_rounds) {
      print(paste("Stop at n = ", (n - 1L), sep = ""))
      return(TumorSTn)
    }
  }
}

# ------------------- BoundaryPlot_fixed（替代 Cottrazm::BoundaryPlot） -------------------
BoundaryPlot_fixed <- function(TumorSTn, TumorST, OutDir, Sample){
  if (is.null(OutDir)) {
    OutDir <- paste0(getwd(), "/", Sample, "/")
    dir.create(OutDir, showWarnings = FALSE, recursive = TRUE)
  }

  slice <- names(TumorST@images)[1]
  if (is.null(slice) || !nzchar(slice)) stop("[BoundaryPlot_fixed] TumorST@images 为空")
  position <- TumorST@images[[slice]]@coordinates

  # 对齐 meta 与 position
  if (!all(rownames(TumorST@meta.data) %in% rownames(position))) {
    stop("[BoundaryPlot_fixed] position rownames 与 meta.data 不一致（缺失 barcode）")
  }
  position <- position[rownames(TumorST@meta.data), , drop = FALSE]

  # 邻接图：复用同一套修复逻辑（避免包内 BoundaryPlot 再次算错半径）
  ng <- make_neighbor_graph(
    position     = position,
    method       = NEIGHBOR_METHOD,
    scale.factor = NEIGHBOR_SCALE_FACTOR,
    force_fit    = NEIGHBOR_FORCE_FIT,
    nn_sample_n  = NN_FALLBACK_SAMPLE_N,
    nn_q         = NN_FALLBACK_Q,
    nn_max_mult  = NN_FALLBACK_MAX_MULT,
    nn_step      = NN_FALLBACK_STEP,
    min_edges_ok = NEIGHBOR_MIN_EDGES_OK,
    knn_k        = NN_FALLBACK_K
  )
  df_j <- ng$df_j
  logi("[BoundaryPlot_fixed] neighbor strategy=%s | radius=%.3f", ng$strategy, ng$dists$radius)
  .summarize_df_j(df_j, tag = "df_j@BoundaryPlot_fixed")

  if ("LabelNew" %ni% colnames(TumorSTn@meta.data)) {
    stop("[BoundaryPlot_fixed] TumorSTn@meta.data 缺少 LabelNew（BoundaryDefine_relaxed 没跑出来？）")
  }

  lab <- as.character(TumorSTn@meta.data$LabelNew)
  Mal_barcode <- rownames(TumorSTn@meta.data)[grepl("^Mal", lab)]
  Bdy_barcode <- rownames(TumorSTn@meta.data)[lab == "Bdy"]

  logi("[BoundaryPlot_fixed] Mal_barcode=%d, Bdy_barcode=%d", length(Mal_barcode), length(Bdy_barcode))

  Normal_Bdy_barcode <- unique(unlist(
    nbrs(df_j = df_j,
         MalCellIDAdd = Mal_barcode,
         CellIDRaw = c(Bdy_barcode, Mal_barcode))
  ))
  Bdy_all <- unique(c(Bdy_barcode, Normal_Bdy_barcode))

  all_bc <- rownames(TumorST@meta.data)
  nMal_barcode <- setdiff(all_bc, c(Mal_barcode, Bdy_all))

  logi("[BoundaryPlot_fixed] Normal_Bdy=%d, Bdy_all=%d, nMal=%d (all=%d)",
       length(Normal_Bdy_barcode), length(Bdy_all), length(nMal_barcode), length(all_bc))

  TumorST@meta.data$Location <- NA_character_

  TumorST@meta.data$Location[match(Mal_barcode, all_bc)] <- "Mal"
  TumorST@meta.data$Location[match(Bdy_all, all_bc)]     <- "Bdy"
  TumorST@meta.data$Location[match(nMal_barcode, all_bc)]<- "nMal"

  TumorST@meta.data$Location <- factor(TumorST@meta.data$Location, levels = c("Mal","Bdy","nMal"))
  logi("[BoundaryPlot_fixed] Location NA count = %d", sum(is.na(TumorST@meta.data$Location)))

  pdf(paste0(OutDir, Sample, "_BoundaryDefine_fixed.pdf"), width = 7, height = 7)
  print(SpatialDimPlot(TumorST, group.by = "Location", cols = c("#CB181D", "#1f78b4", "#fdb462")))
  dev.off()

  readr::write_rds(TumorST, paste0(OutDir, Sample, "_BoundaryDefine_fixed.rds.gz"), compress = "gz")
  return(TumorST)
}

# --------------------------- 三分类 fallback（保持不变） ---------------------------
relaxed_regions_BG <- function(TumorST, MalLabel, VISIUM_DIR, scale_low,
                               alpha = FALLBACK_ALPHA, r_factor = FALLBACK_R_FACTOR,
                               min_bdy_frac = MIN_BDY_FRAC, max_r_mult = MAX_R_MULT,
                               knn_per_mal = KNN_PER_MAL){
  stopifnot("umap" %in% names(TumorST@reductions))
  md <- TumorST@meta.data
  um <- Seurat::Embeddings(TumorST, "umap")[rownames(md), , drop = FALSE]
  if ("NormalScore" %ni% colnames(md)) stop("[fallback] 缺少 NormalScore（STModiCluster 产物）")
  nm <- tapply(md$NormalScore, md$seurat_clusters, mean, na.rm = TRUE)
  normal_cluster <- names(which.max(nm))
  CiNormal <- colMeans(um[md$seurat_clusters == normal_cluster, , drop = FALSE])

  if ("CNVLabel" %ni% colnames(md)) stop("[fallback] 缺少 CNVLabel（STCNV 产物）")
  lbl <- if (is.factor(md$CNVLabel)) as.character(md$CNVLabel) else as.character(md$CNVLabel)
  mal_seed <- rownames(md)[lbl %in% MalLabel]
  if (length(mal_seed) < 5) warning("[fallback] 恶性种子过少（<5），Bdy 可能偏弱。")

  CiMal <- colMeans(um[mal_seed, , drop = FALSE])
  dM <- sqrt(rowSums((um - matrix(CiMal, nrow(um), 2, byrow = TRUE))^2))
  dN <- sqrt(rowSums((um - matrix(CiNormal, nrow(um), 2, byrow = TRUE))^2))
  is_mal <- dM < alpha * dN

  pos_path <- file.path(VISIUM_DIR, "spatial", "tissue_positions_list.csv")
  if (!file.exists(pos_path)) pos_path <- file.path(VISIUM_DIR, "spatial", "tissue_positions.csv")
  pos <- suppressMessages(readr::read_csv(pos_path, col_names = FALSE, show_col_types = FALSE))
  colnames(pos)[1:6] <- c("barcode","in_tissue","array_row","array_col","pxl_row_in_fullres","pxl_col_in_fullres")
  if (FILTER_IN_TISSUE_ONLY) pos <- pos[pos$in_tissue == 1L, ]
  sf <- jsonlite::fromJSON(read_text_any(file.path(VISIUM_DIR, "spatial", "scalefactors_json.json")))
  spot_diam_low <- (sf$spot_diameter_fullres %||% 100) * scale_low

  pos$x <- pos$pxl_col_in_fullres * scale_low
  pos$y <- pos$pxl_row_in_fullres * scale_low

  r0 <- spot_diam_low * r_factor
  xy <- as.matrix(pos[, c("x","y")])
  bc <- pos$barcode
  is_m <- is_mal[match(bc, rownames(md))]; is_m[is.na(is_m)] <- FALSE

  mk_bdy <- function(rr){
    bdy <- rep(FALSE, nrow(pos))
    if (sum(is_m) > 0) {
      mal_xy <- xy[is_m, , drop = FALSE]
      nm_idx <- which(!is_m)
      if (length(nm_idx) > 0) {
        for (i in nm_idx) {
          dmin <- min((mal_xy[,1] - xy[i,1])^2 + (mal_xy[,2] - xy[i,2])^2)
          if (is.finite(dmin) && sqrt(dmin) <= rr) bdy[i] <- TRUE
        }
      }
    }
    bdy
  }

  bdy <- mk_bdy(r0)
  frac <- mean(bdy, na.rm = TRUE)

  if (frac < min_bdy_frac) {
    mults <- seq(1.2, max_r_mult, by = 0.2)
    for (m in mults) {
      bdy <- mk_bdy(r0 * m); frac <- mean(bdy, na.rm = TRUE)
      if (frac >= min_bdy_frac) break
    }
  }

  if (frac < min_bdy_frac && sum(is_m) > 0 && knn_per_mal > 0) {
    mal_xy <- xy[is_m, , drop = FALSE]
    nm_idx <- which(!is_m)
    if (length(nm_idx) > 0) {
      for (j in seq_len(nrow(mal_xy))) {
        dx <- (xy[nm_idx,1] - mal_xy[j,1])^2 + (xy[nm_idx,2] - mal_xy[j,2])^2
        k  <- min(knn_per_mal, length(dx))
        bdy[nm_idx[order(dx)[seq_len(k)]]] <- TRUE
      }
    }
  }

  Region <- ifelse(is_m, "Mal", ifelse(bdy, "Bdy", "nMal"))
  data.frame(barcode = bc, Region = Region, x = xy[,1], y = xy[,2], stringsAsFactors = FALSE)
}

plot_fig6B <- function(regions_out2, img, H, W, OUTDIR, SAMPLE){
  cols <- c(Mal="#E64B35", Bdy="#4DBBD5", nMal="#F39B7F")
  regions_out2$col <- cols[ match(regions_out2$Region, names(cols)) ]
  regions_out2$col[is.na(regions_out2$col)] <- "#BBBBBB"
  psize <- point_cex(nrow(regions_out2))
  png(file.path(OUTDIR, sprintf("Fig6B_regions_%s.png", SAMPLE)),
      width = 1800, height = 1800, res = 300, type = "cairo")
  par(mar = c(0,0,0,0)); plot.new()
  plot.window(xlim = c(0, W), ylim = c(H, 0), asp = 1)
  rasterImage(img, 0, H, W, 0)
  points(regions_out2$x, regions_out2$y, pch = 16, cex = psize, col = regions_out2$col)
  legend("topright", legend = c("Mal","Bdy","nMal"),
         col = cols[c("Mal","Bdy","nMal")], pch = 16, pt.cex = 0.8, bty = "n", inset = 0.02)
  dev.off()
}

plot_fig6G <- function(regions_out2, meta, STATE_COLS, img, H, W, OUTDIR, SAMPLE){
  for (scn in STATE_COLS) {
    if (scn %ni% colnames(meta)) {
      warning("State column not found: ", scn)
      next
    }
    sc <- meta[regions_out2$barcode, scn, drop = TRUE]
    if (all(is.na(sc))) {
      warning("All NA in state column: ", scn)
      next
    }
    rng <- range(sc, na.rm = TRUE)
    zs <- (sc - rng[1]) / max(1e-8, diff(rng))
    pal <- grDevices::colorRampPalette(c("#0a2540","#e6e6e6","#d62728"))(256)
    idx <- pmax(1, pmin(256, floor(zs * 255) + 1))
    regions_out2$zcol <- pal[idx]

    png(file.path(OUTDIR, sprintf("Fig6G_%s_%s.png",
                                  gsub("[^A-Za-z0-9_]+","_", scn), SAMPLE)),
        width = 1800, height = 1800, res = 300, type = "cairo")
    par(mar = c(0,0,0,0)); plot.new()
    plot.window(xlim = c(0, W*1.08), ylim = c(H, 0), asp = 1)
    rasterImage(img, 0, H, W, 0)
    points(regions_out2$x, regions_out2$y, pch = 16,
           cex = point_cex(nrow(regions_out2)), col = regions_out2$zcol)

    par(xpd = NA)
    cbx  <- W * 1.02
    cby0 <- 0.1 * H
    cby1 <- 0.9 * H
    rect(cbx,
         seq(cby0, cby1, length.out = 256)[-256],
         cbx + 0.04 * W,
         seq(cby0, cby1, length.out = 256)[-1],
         col = pal, border = NA)
    text(cbx + 0.05 * W, cby0, sprintf("%.3f", rng[1]), adj = c(0,0.5), cex = 0.7)
    text(cbx + 0.05 * W, cby1, sprintf("%.3f", rng[2]), adj = c(0,0.5), cex = 0.7)
    text(cbx + 0.05 * W, (cby0 + cby1)/2, scn, adj = c(0,0.5), cex = 0.8)
    dev.off()
  }
}

# -------------------------------- 主流程 --------------------------------
main <- function(){
  dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

  ensure_spatial_unpacked_and_standard(VISIUM_DIR)
  ensure_spatial_standard(VISIUM_DIR)
  ensure_resnet_weights()

  image <- Read10X_Image(image.dir = file.path(VISIUM_DIR, "spatial"))
  h5_file <- if (file.exists(file.path(VISIUM_DIR, "filtered_feature_bc_matrix.h5"))) {
    "filtered_feature_bc_matrix.h5"
  } else stop("找不到 filtered_feature_bc_matrix.h5", call. = FALSE)

  TumorST <- Load10X_Spatial(
    data.dir = VISIUM_DIR,
    filename = h5_file,
    image = image
  )
  DefaultAssay(TumorST) <- "Spatial"

  logi("[1] 原生 Cottrazm::STModiCluster()")
  TumorST <- tryCatch({
    Cottrazm::STModiCluster(
      InDir = VISIUM_DIR,
      Sample = SAMPLE,
      OutDir = COT_OUTDIR,
      TumorST = TumorST,
      res = RES_CLUST
    )
  }, error = function(e){
    msg <- conditionMessage(e)
    logi("[error@STModiCluster] %s", msg)
    if (REPAIR_ON_FAIL && grepl("No cell names|colnames.*present|CreateAssayObject", msg, ignore.case = TRUE)) {
      warning("检测到典型的“SME->R 稀疏化丢列名”问题 → 启动最小修复（从 .mtx 落盘读回）")
      return(repair_from_SME(
        TumorST, InDir = VISIUM_DIR, Sample = SAMPLE,
        OutDir = COT_OUTDIR, res = RES_CLUST
      ))
    } else {
      stop("STModiCluster 失败且未启用修复（或失败原因非 dimnames）。\n",
           "提示：若为 colnames 丢失，可将 REPAIR_ON_FAIL <- TRUE 再试。",
           call. = FALSE)
    }
  })

  TumorST <- reembed_umap(TumorST, assay = "Morph",
                          dims = UMAP_DIMS, n_neighbors = UMAP_K)

  infer_fp <- file.path(COT_OUTDIR, "InferCNV", "CellAnnotation.txt")
  if (!file.exists(infer_fp)) {
    stop(paste0(
      "未检测到 InferCNV/CellAnnotation.txt（路径：", infer_fp, "）。\n",
      "这意味着 STModiCluster 未按预期生成注释文件；将导致后续 STCNV 失败。\n",
      "如刚才为“colnames 丢失”并启用修复，建议 REPAIR_WRITES_CELLANN=TRUE 代写；",
      "或先检查 Cottrazm 版本与写入权限。"
    ))
  } else {
    logi("[1] InferCNV 注释存在：%s", infer_fp)
  }

  logi("[2] STCNV / STCNVScore (assay = %s)", ASSAY_FOR_CNV)
  Cottrazm::STCNV(
    TumorST = TumorST,
    OutDir = COT_OUTDIR,
    assay = ASSAY_FOR_CNV,
    Sample = SAMPLE
  )
  TumorST <- Cottrazm::STCNVScore(
    TumorST = TumorST,
    assay = ASSAY_FOR_CNV,
    Sample = SAMPLE,
    OutDir = COT_OUTDIR
  )

  ## 把 TumorST@meta.data 写出，方便在容器外查看
  meta_after_cnv <- TumorST@meta.data %>% tibble::rownames_to_column("barcode")
  readr::write_tsv(meta_after_cnv, file.path(OUTDIR, "TumorST_meta_after_STCNV.tsv"))
  logi("[debug] 已写出 TumorST@meta.data 至 %s", file.path(OUTDIR, "TumorST_meta_after_STCNV.tsv"))

  if ("CNVLabel" %in% colnames(TumorST@meta.data)) {
    logi("[debug] CNVLabel 频数分布：\n")
    print(table(TumorST@meta.data$CNVLabel, useNA = "ifany"))
  }
  if ("cnv_score" %in% colnames(TumorST@meta.data)) {
    logi("[debug] cnv_score 数值分布：\n")
    print(summary(TumorST@meta.data$cnv_score))
  }

  logi("[3] BoundaryDefine_relaxed + BoundaryPlot_fixed (若成功)")
  bd <- try_boundary_with_seed_growth(
    TumorST, OutDir = COT_OUTDIR, Sample = SAMPLE,
    topn_init = MAL_TOPN_INIT, topn_max = MAL_TOPN_MAX,
    min_seeds = MAL_MIN_SEEDS_FOR_BD
  )

  BD_ok          <- bd$ok
  TumorSTn       <- bd$obj
  MalLabel_final <- bd$MalLabel

  # 最终用于下游（尽量保持 full object）
  TumorST_final <- TumorST

  if (BD_ok) {
    TumorST_final <- tryCatch(
      BoundaryPlot_fixed(TumorSTn = TumorSTn, TumorST = TumorST, OutDir = COT_OUTDIR, Sample = SAMPLE),
      error = function(e){
        warning("[BoundaryPlot_fixed] failed: ", conditionMessage(e))
        TumorST
      }
    )
  } else {
    warning(paste0(
      "[warn] BoundaryDefine_relaxed 仍失败，准备进入三分类保底。常见原因：\n",
      "  - 恶性种子覆盖不足（已自动尝试 Top2→Top3→Top4）\n",
      "  - 聚类过碎 / 分辨率 RES_CLUST 不合适\n",
      "  - CNV 信噪比不足（已尝试 ASSAY_FOR_CNV='Spatial'）\n"
    ))
  }

  ## --- 下面进入 Fig.6B/6G 的绘图逻辑：先拿 spatial/pos/image ---
  pos_path <- file.path(VISIUM_DIR, "spatial", "tissue_positions_list.csv")
  if (!file.exists(pos_path)) pos_path <- file.path(VISIUM_DIR, "spatial", "tissue_positions.csv")
  sf_path  <- file.path(VISIUM_DIR, "spatial", "scalefactors_json.json")
  img_path <- if (file.exists(file.path(VISIUM_DIR, "spatial", "tissue_lowres_image.png"))) {
    file.path(VISIUM_DIR, "spatial", "tissue_lowres_image.png")
  } else {
    file.path(VISIUM_DIR, "spatial", "tissue_hires_image.png")
  }
  stopifnot(all(file.exists(c(pos_path, sf_path, img_path))))

  pos <- suppressMessages(readr::read_csv(pos_path, col_names = FALSE, show_col_types = FALSE))
  colnames(pos)[1:6] <- c("barcode","in_tissue","array_row","array_col",
                          "pxl_row_in_fullres","pxl_col_in_fullres")
  if (FILTER_IN_TISSUE_ONLY) pos <- pos[pos$in_tissue == 1L, ]
  sf  <- jsonlite::fromJSON(read_text_any(sf_path))
  scale_low <- if (!is.null(sf$tissue_lowres_scalef)) sf$tissue_lowres_scalef else sf$tissue_hires_scalef
  img <- read_png_any(img_path)
  H <- nrow(img); W <- ncol(img)

  # -------- Region 生成：优先用 TumorST_final@meta.data$Location（最稳）--------
  regions_out <- NULL
  regions_out2 <- NULL

  if ("Location" %in% colnames(TumorST_final@meta.data) &&
      any(!is.na(TumorST_final@meta.data$Location))) {

    regions_out <- TumorST_final@meta.data %>%
      tibble::rownames_to_column("barcode") %>%
      dplyr::transmute(barcode, Region = as.character(Location))

    regions_out2 <- regions_out %>%
      dplyr::inner_join(pos, by = "barcode") %>%
      dplyr::mutate(
        x = pxl_col_in_fullres * scale_low,
        y = pxl_row_in_fullres * scale_low
      )

  } else if (BD_ok && "LabelNew" %in% colnames(TumorSTn@meta.data)) {

    # 如果 BoundaryPlot_fixed 失败，退而求其次：从 TumorSTn 的 LabelNew 推三分类
    lab <- as.character(TumorSTn@meta.data$LabelNew)
    reg <- ifelse(grepl("^Mal", lab), "Mal",
                  ifelse(lab == "Bdy", "Bdy",
                         ifelse(lab %in% c("Normal","nMal"), "nMal", "nMal")))
    regions_out <- data.frame(barcode = rownames(TumorSTn@meta.data),
                              Region = reg,
                              stringsAsFactors = FALSE)

    regions_out2 <- regions_out %>%
      dplyr::inner_join(pos, by = "barcode") %>%
      dplyr::mutate(
        x = pxl_col_in_fullres * scale_low,
        y = pxl_row_in_fullres * scale_low
      )

  } else {

    # 彻底 fallback
    regions_out2 <- relaxed_regions_BG(
      TumorST    = TumorST,
      MalLabel   = MalLabel_final %||% character(0),
      VISIUM_DIR = VISIUM_DIR,
      scale_low  = scale_low
    )
    regions_out <- regions_out2[, c("barcode","Region")]
  }

  readr::write_tsv(regions_out[, c("barcode","Region")], file.path(OUTDIR, "spot_regions.tsv"))

  ## 如果有 states（state_abundances.txt），就 merge 到 TumorST_final@meta.data 中
  if (nzchar(STATES_TSV) && file.exists(STATES_TSV)) {
    states <- readr::read_tsv(STATES_TSV, show_col_types = FALSE)
    id_col <- if ("ID" %in% colnames(states)) "ID" else colnames(states)[1]

    states <- states %>%
      dplyr::group_by(.data[[id_col]]) %>%
      dplyr::summarise(
        dplyr::across(where(is.numeric), mean, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      dplyr::mutate(barcode = gsub("\\.1$","-1", .data[[id_col]]))

    meta2 <- TumorST_final@meta.data %>% tibble::rownames_to_column("barcode")
    merged <- meta2 %>%
      dplyr::left_join(states, by = "barcode") %>%
      as.data.frame(check.names = FALSE)

    rn <- merged$barcode
    merged$barcode <- NULL
    rownames(merged) <- rn
    merged <- merged[colnames(TumorST_final), , drop = FALSE]
    TumorST_final@meta.data <- merged

    readr::write_tsv(
      merged %>% tibble::rownames_to_column("barcode"),
      file.path(OUTDIR, "meta_with_states.tsv")
    )
  }

  logi("[5] Plotting Fig.6B / Fig.6G")
  plot_fig6B(regions_out2, img, H, W, OUTDIR, SAMPLE)
  plot_fig6G(regions_out2, TumorST_final@meta.data, STATE_COLS, img, H, W, OUTDIR, SAMPLE)

  ## 简单 summary
  sink(file.path(OUTDIR, "summary.txt"))
  cat("Sample:", SAMPLE, "\n")
  cat("Assay for CNV:", ASSAY_FOR_CNV, "\n")
  cat("UMAP backend:", "py-umap-learn/correlation", "\n")
  cat("Spots (final object):", ncol(TumorST_final), "\n")
  cat("Region counts:\n"); print(table(regions_out$Region))
  cat("CellAnnotation exists:",
      file.exists(file.path(COT_OUTDIR, "InferCNV", "CellAnnotation.txt")), "\n")
  if (!is.null(attr(TumorST, "repair_info"))) {
    info <- attr(TumorST, "repair_info")
    cat("SME repair mtx path:", info$mtx_path, "\n")
    cat("SME repair orientation:", info$orientation, "\n")
  }
  sink()

  logi("[DONE] Outputs at: %s", OUTDIR)
  invisible(OUTDIR)
}

main()
