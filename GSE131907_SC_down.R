#!/usr/bin/env Rscript
# ============================================================
# GSE131907_SC_down.R  (Windows-friendly, Matrix新版本兼容)
# 目标：
# 1) 读取 GSE131907 双层 gzip 的 raw UMI（rds.gz -> data.frame）
# 2) 分块转 dgCMatrix（不使用 cBind，避免 Matrix::cBind defunct）
# 3) 与作者注释按 Barcode_Sample 对齐
# 4) Seurat：QC(按给的阈值) -> NormalizeData -> CellCycleScoring
#            -> ScaleData 回归 S.Score/G2M.Score -> HVG=2000
#            -> PCA/UMAP/聚类
# 5) 作者注释 -> EcoTyper 12 类（结合 marker score 细分）
# 6) 所有图保存：PDF + PNG + TIFF
# 7) 导出 EcoTyper 输入矩阵/注释
#    新增：EcoTyper 导出部分支持“分层下采样（Sample × EcoTyper_CellType）到 target_total”
#         （只影响导出，不影响 Seurat 分析）
# ============================================================

## ================== 0) 路径设置 ==================
root_dir <- "C:/Users/JY/Desktop/SingleCell/GSE131907_downsampling"
out_dir  <- file.path(root_dir, "GSE131907_downsampling_EcoTyper_outputs")
fig_dir  <- file.path(out_dir,  "figs")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

umi_rds_gz <- file.path(root_dir, "GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz")
anno_file  <- file.path(root_dir, "GSE131907_Lung_Cancer_cell_annotation.txt")
stopifnot(file.exists(umi_rds_gz), file.exists(anno_file))

message("[*] Root dir:   ", normalizePath(root_dir))
message("[*] Output dir: ", normalizePath(out_dir))
message("[*] UMI file:   ", normalizePath(umi_rds_gz))
message("[*] Anno file:  ", normalizePath(anno_file))

## ================== 1) 参数 ==================
# ---- QC 阈值 ----
min_features   <- 500    # 剔除表达基因数 < 500
max_features   <- 6000   # 剔除表达基因数 > 6000
max_percent_mt <- 10     # 剔除线粒体比例 > 10%
min_counts     <- 500    # 仅保留总 UMI 计数 > 500（nCount_RNA）

# ---- 下游参数 ----
npcs       <- 30
resolution <- 0.5

# ---- data.frame -> dgCMatrix 分块转换参数 ----
# 每块多少列（细胞）
df_to_sparse_block_cols <- 1000

# ---- 稀疏矩阵缓存 ----
cached_sparse_rds <- file.path(root_dir, "GSE131907_raw_UMI_dgCMatrix.rds")

# ---- EcoTyper 导出（不影响 Seurat 分析）----
export_ecotyper_txt <- TRUE

# 是否对“导出给EcoTyper”的细胞做抽样
export_subsample <- TRUE

# 新增：分层下采样目标总细胞数（只在 export_subsample=TRUE 时生效）
export_target_total <- 100000

# 新增：分层下采样规则（Sample × EcoTyper_CellType）
export_min_per_group  <- 30     # 每个 Sample×CellType 至少保留多少（保护稀有群）
export_max_per_group  <- 5000   # 每个 Sample×CellType 最多保留多少（防止大群独占）
export_max_per_sample <- Inf    # 每个 Sample 最多导出多少；不想限制就 Inf
export_sample_seed    <- 123

# （保留旧参数，不再作为主要逻辑）
export_n_per_sample_celltype <- 200     # 旧逻辑：每个 Sample×CellType 固定抽多少
export_max_cells_total <- Inf           # 可选总上限：默认 Inf（不限制）

# 导出基因：all（全基因，文件大） / hvg（高变基因，文件小很多）
export_genes_mode <- "all"    # "all" or "hvg"
export_hvg_n      <- 2000     # export_genes_mode="hvg" 时导出多少基因

# ---- marker 基因（用于 FeaturePlot）----
marker_genes <- c(
  # 肿瘤/上皮
  "EPCAM","KRT8","KRT18","KRT19","MKI67","TOP2A","ALDH1A1","MUC1","VIM",
  # 免疫-T/NK
  "CD3D","CD3E","TRAC","CD4","IL7R","CCR7","FOXP3","CTLA4","PDCD1",
  "CD8A","CD8B","GZMB","NKG7","GNLY","PRF1",
  # B/浆细胞
  "MS4A1","CD79A","CD79B","CD74","MZB1","JCHAIN","IGHG1",
  # 髓系/单核巨噬/DC/中性粒
  "LYZ","LST1","S100A8","S100A9","FCGR3A","MS4A7","C1QA","C1QB","C1QC",
  "FCER1A","CLEC10A","ITGAX","LILRA4","PPBP","FCGR3B","CSF3R",
  # 成纤维/内皮/肥大细胞
  "COL1A1","COL1A2","DCN","LUM","TAGLN","ACTA2",
  "PECAM1","VWF","KDR",
  "TPSAB1","TPSB2","KIT","MS4A2"
)

set.seed(123)
options(stringsAsFactors = FALSE)

## ================== 2) 安装&加载依赖 ==================
pkgs <- c("Seurat","SeuratObject","Matrix","data.table","ggplot2","patchwork")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) {
  install.packages(p, repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

## ================== 3) 工具函数 ==================

# ---- 统一保存：PDF + PNG + TIFF ----
save_plot_3 <- function(p, base_name, width=8, height=6, dpi=300) {
  ggsave(filename = file.path(fig_dir, paste0(base_name, ".pdf")),
         plot = p, width = width, height = height, device = "pdf",
         limitsize = FALSE)
  ggsave(filename = file.path(fig_dir, paste0(base_name, ".png")),
         plot = p, width = width, height = height, dpi = dpi,
         limitsize = FALSE)
  ggsave(filename = file.path(fig_dir, paste0(base_name, ".tiff")),
         plot = p, width = width, height = height, dpi = dpi,
         device = "tiff", compression = "lzw",
         limitsize = FALSE)
}

# ---- 双层 gzip 的 readRDS（已验证：readRDS(gzcon(gzfile())) 能读出 data.frame）----
readRDS_double_gz <- function(path) {
  # 先试单层；失败再试双层
  x <- tryCatch(readRDS(gzfile(path, "rb")), error = function(e) NULL)
  if (!is.null(x)) return(x)
  # 双层
  readRDS(gzcon(gzfile(path, "rb")))
}

# ---- 合并重复基因名（如存在）----
aggregate_rows_sparse <- function(mat) {
  if (!inherits(mat, "dgCMatrix")) mat <- as(mat, "dgCMatrix")
  rn <- rownames(mat)
  if (is.null(rn) || !anyDuplicated(rn)) return(mat)
  
  message("[*] 检测到重复基因名：将按基因名求和合并 ...")
  sm <- Matrix::summary(mat)
  new_names <- unique(rn)
  idx_map <- match(rn, new_names)
  sm$i <- idx_map[sm$i]
  
  dt <- data.table(i = sm$i, j = sm$j, x = sm$x)
  agg <- dt[, .(x = sum(x)), by = .(i, j)]
  out <- sparseMatrix(
    i = agg$i,
    j = agg$j,
    x = agg$x,
    dims = c(length(new_names), ncol(mat)),
    dimnames = list(new_names, colnames(mat))
  )
  as(out, "dgCMatrix")
}

# ---- 分块把 data.frame(genes x cells) 转成 dgCMatrix（核心：不用 cBind）----
# 说明：
# 1) 不用 Matrix::cBind（已 defunct）
# 2) 不把 209 个块全部存 list 再合并（省内存、稳定）
# 3) 使用 Matrix::cbind2 批量合并（每 batch 合并一次，避免 209 次重分配）
df_to_dgC_blockwise <- function(df, block_cols = 1000, batch_blocks = 10) {
  if (!is.data.frame(df)) stop("df_to_dgC_blockwise: 输入必须是 data.frame")
  ng <- nrow(df); nc <- ncol(df)
  rn <- rownames(df); cn <- colnames(df)
  if (is.null(rn) || is.null(cn)) stop("data.frame 缺少 rownames 或 colnames（必须有基因名/细胞名）")
  
  nblocks <- ceiling(nc / block_cols)
  message(sprintf("[*] data.frame -> dgCMatrix 分块转换：genes=%d, cells=%d, block_cols=%d, blocks=%d",
                  ng, nc, block_cols, nblocks))
  
  pb <- txtProgressBar(min = 0, max = nblocks, style = 3)
  
  mat_all <- NULL
  buf <- vector("list", 0L)  # 缓冲 batch
  for (b in seq_len(nblocks)) {
    st <- (b - 1) * block_cols + 1
    ed <- min(b * block_cols, nc)
    idx <- st:ed
    
    m <- as.matrix(df[, idx, drop = FALSE])
    storage.mode(m) <- "numeric"
    
    sp <- Matrix(m, sparse = TRUE)
    rownames(sp) <- rn
    colnames(sp) <- cn[idx]
    sp <- as(sp, "dgCMatrix")
    
    buf[[length(buf) + 1L]] <- sp
    
    # 到 batch 大小或最后一块：合并一次
    if (length(buf) >= batch_blocks || b == nblocks) {
      # 用 base::cbind 合并 batch（Matrix 会派发 sparse 方法）
      batch_mat <- do.call(cbind, buf)
      batch_mat <- as(batch_mat, "dgCMatrix")
      
      if (is.null(mat_all)) {
        mat_all <- batch_mat
      } else {
        mat_all <- Matrix::cbind2(mat_all, batch_mat)
      }
      rm(batch_mat)
      buf <- vector("list", 0L)
      gc(FALSE)
    }
    
    rm(m, sp)
    setTxtProgressBar(pb, b)
  }
  close(pb)
  
  mat_all <- as(mat_all, "dgCMatrix")
  mat_all
}

# ---- Seurat v5 兼容：优先用 layer，否则退回 slot ----
get_assay_mat <- function(obj, layer_name, slot_fallback) {
  x <- tryCatch(GetAssayData(obj, layer = layer_name), error = function(e) NULL)
  if (!is.null(x)) return(x)
  GetAssayData(obj, slot = slot_fallback)
}

# ---- 生成 EcoTyper 更稳的列名（避免特殊字符）----
safe_ids <- function(x) {
  y <- gsub("[^A-Za-z0-9_]", "_", x)
  y <- ifelse(grepl("^[0-9]", y), paste0("X", y), y)
  make.unique(y, sep = "_")
}

# ---- EcoTyper 12 类 ----
allowed_12 <- c(
  "B.cells","CD4.T.cells","CD8.T.cells","Dendritic.cells",
  "Endothelial.cells","Epithelial.cells","Fibroblasts","Mast.cells",
  "Monocytes.and.Macrophages","NK.cells","PCs","PMNs"
)

# 作者 label -> 粗类
map_author_coarse <- function(x) {
  x0 <- tolower(trimws(as.character(x)))
  out <- rep("Unknown", length(x0))
  
  out[grepl("oligodend", x0)] <- "Unknown"
  out[grepl("undetermined|unknown", x0)] <- "Unknown"
  
  out[grepl("^b", x0) | grepl("b lymph", x0)] <- "B"
  out[grepl("plasma|plasmablast", x0)] <- "PC"
  
  out[grepl("t lymph|^t", x0)] <- "T"
  out[grepl("^nk", x0) | grepl("nk cells", x0)] <- "NK"
  
  out[grepl("endothel", x0)] <- "Endothelial"
  out[grepl("epithel", x0) | grepl("tumor", x0)] <- "Epithelial"
  out[grepl("fibro", x0) | grepl("caf", x0)] <- "Fibro"
  out[grepl("mast", x0)] <- "Mast"
  out[grepl("myeloid|mono|macro|dc|neutro|pmn", x0)] <- "Myeloid"
  
  out
}

# gene set score（在 log-normalized data 上）
score_genes <- function(expr_log, genes) {
  genes <- intersect(genes, rownames(expr_log))
  if (length(genes) == 0) return(rep(NA_real_, ncol(expr_log)))
  Matrix::colMeans(expr_log[genes, , drop = FALSE])
}

# 粗类 -> 12 类（T/Myeloid 细分）
refine_to_eco12 <- function(coarse, expr_log) {
  coarse <- as.character(coarse)
  out <- rep(NA_character_, length(coarse))
  
  # 预计算常用打分
  s_cd4 <- score_genes(expr_log, c("CD4","IL7R","CCR7","LTB"))
  s_cd8 <- score_genes(expr_log, c("CD8A","CD8B","NKG7","GZMB"))
  s_nk  <- score_genes(expr_log, c("NKG7","GNLY","PRF1","FCGR3A"))
  s_b   <- score_genes(expr_log, c("MS4A1","CD79A","CD79B","CD74"))
  s_pc  <- score_genes(expr_log, c("MZB1","JCHAIN","IGHG1","SDC1"))
  s_dc  <- score_genes(expr_log, c("FCER1A","CLEC10A","ITGAX","LILRA4"))
  s_pmn <- score_genes(expr_log, c("S100A8","S100A9","FCGR3B","CSF3R","CXCR2"))
  s_mast<- score_genes(expr_log, c("TPSAB1","TPSB2","KIT","MS4A2"))
  s_mono<- score_genes(expr_log, c("LYZ","LST1","S100A10","FCGR3A","MS4A7","C1QA","C1QB","C1QC"))
  
  # 直接类
  out[coarse == "B"] <- "B.cells"
  out[coarse == "PC"] <- "PCs"
  out[coarse == "NK"] <- "NK.cells"
  out[coarse == "Endothelial"] <- "Endothelial.cells"
  out[coarse == "Epithelial"] <- "Epithelial.cells"
  out[coarse == "Fibro"] <- "Fibroblasts"
  out[coarse == "Mast"] <- "Mast.cells"
  
  # T 细分：先 NK-like，再 CD8，再 CD4
  idxT <- which(coarse == "T")
  if (length(idxT) > 0) {
    out[idxT] <- "CD4.T.cells"
    out[idxT][which(s_nk[idxT] >= pmax(s_cd4[idxT], s_cd8[idxT], na.rm = TRUE))] <- "NK.cells"
    out[idxT][which(s_cd8[idxT] >  s_cd4[idxT])] <- "CD8.T.cells"
    out[idxT][which(s_cd4[idxT] >= s_cd8[idxT])] <- "CD4.T.cells"
  }
  
  # Myeloid 细分：优先 PMN / DC / Mast，其余 Mono+Macro
  idxM <- which(coarse == "Myeloid")
  if (length(idxM) > 0) {
    out[idxM] <- "Monocytes.and.Macrophages"
    out[idxM][which(s_pmn[idxM]  > pmax(s_dc[idxM], s_mast[idxM], s_mono[idxM], na.rm = TRUE))] <- "PMNs"
    out[idxM][which(s_dc[idxM]   > pmax(s_pmn[idxM], s_mast[idxM], s_mono[idxM], na.rm = TRUE))] <- "Dendritic.cells"
    out[idxM][which(s_mast[idxM] > pmax(s_pmn[idxM], s_dc[idxM],  s_mono[idxM], na.rm = TRUE))] <- "Mast.cells"
  }
  
  # 兜底：如果粗类 Unknown，但 PC/B 信号很强，也给个类（可选）
  idxU <- which(is.na(out) | out == "Unknown")
  if (length(idxU) > 0) {
    out[idxU][which(s_pc[idxU] > s_b[idxU])] <- "PCs"
    out[idxU][which(s_b[idxU]  >= s_pc[idxU])] <- out[idxU]  # 不强行改
  }
  
  out[is.na(out)] <- "Unknown"
  out
}

# 新增：EcoTyper 导出分层下采样（Sample × EcoTyper_CellType）只用于导出，不影响Seurat
eco_stratified_sample <- function(meta_df,
                                  sample_col="Sample",
                                  type_col="EcoTyper_CellType",
                                  target_total=100000,
                                  min_per_group=30,
                                  max_per_group=5000,
                                  max_per_sample=Inf,
                                  seed=123) {
  set.seed(seed)
  stopifnot(sample_col %in% colnames(meta_df), type_col %in% colnames(meta_df))
  
  dt <- data.table(
    cell_id = rownames(meta_df),
    Sample  = meta_df[[sample_col]],
    CellType= meta_df[[type_col]]
  )
  dt <- dt[!is.na(Sample) & !is.na(CellType)]
  total_n <- nrow(dt)
  
  if (target_total >= total_n) {
    message("[*] target_total >= 可导出细胞总数，导出全量（不抽样）")
    return(dt$cell_id)
  }
  
  g <- dt[, .N, by=.(Sample, CellType)]
  g[, quota := round(target_total * N / sum(N))]
  
  # clip 到 [min, max]，且不能超过该组实际 N
  g[quota < min_per_group, quota := min_per_group]
  g[quota > max_per_group, quota := max_per_group]
  g[quota > N, quota := N]
  
  # 可选：限制每个样本总配额
  if (is.finite(max_per_sample)) {
    g[, qS := sum(quota), by=Sample]
    g[qS > max_per_sample, quota := pmax(1, floor(quota * max_per_sample / qS))]
    g[quota < min_per_group, quota := min_per_group]
    g[quota > max_per_group, quota := max_per_group]
    g[quota > N, quota := N]
  }
  
  cur <- sum(g$quota)
  message("[*] 初始配额总数 = ", cur, " (目标=", target_total, ")")
  
  # 微调到 target_total：从可削减的大组减；或从有room的大组加
  if (cur > target_total) {
    need_drop <- cur - target_total
    setorder(g, -quota)
    i <- 1
    while (need_drop > 0) {
      can_drop <- g$quota[i] - min_per_group
      if (can_drop > 0) {
        d <- min(can_drop, need_drop)
        g$quota[i] <- g$quota[i] - d
        need_drop <- need_drop - d
      }
      i <- i + 1; if (i > nrow(g)) i <- 1
    }
  } else if (cur < target_total) {
    need_add <- target_total - cur
    g[, room := pmax(0, pmin(max_per_group, N) - quota)]
    setorder(g, -room)
    i <- 1
    while (need_add > 0) {
      if (g$room[i] > 0) {
        a <- min(g$room[i], need_add)
        g$quota[i] <- g$quota[i] + a
        g$room[i]  <- g$room[i] - a
        need_add <- need_add - a
      }
      i <- i + 1; if (i > nrow(g)) i <- 1
    }
  }
  message("[*] 调整后配额总数 = ", sum(g$quota))
  
  dt2 <- merge(dt, g[, .(Sample, CellType, quota)], by=c("Sample","CellType"), all.x=TRUE)
  sampled <- dt2[, sample(cell_id, size=min(.N, unique(quota))), by=.(Sample, CellType)]$V1
  sampled
}

## ================== 4) 读取注释并准备对齐 key（Barcode_Sample） ==================
message("[*] 读取 annotation ...")
anno <- fread(anno_file)
stopifnot(all(c("Barcode","Sample","Cell_type") %in% colnames(anno)))

anno$Barcode <- as.character(anno$Barcode)
anno$Sample  <- as.character(anno$Sample)
anno$Cell_type <- as.character(anno$Cell_type)
anno$Cell_type.refined <- if ("Cell_type.refined" %in% colnames(anno)) as.character(anno$Cell_type.refined) else NA_character_
anno$Cell_subtype <- if ("Cell_subtype" %in% colnames(anno)) as.character(anno$Cell_subtype) else NA_character_

anno$key <- paste0(anno$Barcode, "_", anno$Sample)
expected_cells <- length(unique(anno$key))
message("[*] 注释里 unique(Barcode_Sample) = ", expected_cells)

## ================== 5) 读取 counts（缓存自检 + 自动重建） ==================
need_build <- TRUE
if (file.exists(cached_sparse_rds)) {
  message("[*] 发现缓存稀疏矩阵：", cached_sparse_rds)
  counts0 <- tryCatch(readRDS(cached_sparse_rds), error = function(e) NULL)
  if (!is.null(counts0) && inherits(counts0, "dgCMatrix")) {
    message(sprintf("[*] 缓存矩阵维度：%d genes x %d cells", nrow(counts0), ncol(counts0)))
    if (ncol(counts0) == expected_cells) {
      counts <- counts0
      need_build <- FALSE
    } else {
      message("[!] 缓存矩阵列数 != 注释细胞数（", ncol(counts0), " vs ", expected_cells, "），将删除缓存并重建。")
      rm(counts0)
      unlink(cached_sparse_rds)
      need_build <- TRUE
    }
  } else {
    message("[!] 缓存无法读取为 dgCMatrix，将重建。")
    unlink(cached_sparse_rds)
    need_build <- TRUE
  }
}

if (need_build) {
  message("[*] 读取 raw UMI（double-gz）...")
  x <- readRDS_double_gz(umi_rds_gz)
  message("[*] Loaded object class: ", paste(class(x), collapse = ","))
  if (!is.data.frame(x)) stop("raw UMI 读出来不是 data.frame（当前为：", paste(class(x), collapse=","), "）")
  
  message("[*] dim: ", nrow(x), " x ", ncol(x))
  counts <- df_to_dgC_blockwise(x, block_cols = df_to_sparse_block_cols, batch_blocks = 10)
  
  rm(x); gc(FALSE)
  
  # 如果有重复基因名，合并
  counts <- aggregate_rows_sparse(counts)
  
  message("[*] 保存缓存稀疏矩阵到：", cached_sparse_rds)
  saveRDS(counts, cached_sparse_rds)
}

message(sprintf("[*] counts ready: %d genes x %d cells", nrow(counts), ncol(counts)))

## ================== 6) counts 与 annotation 对齐（按 Barcode_Sample） ==================
cn <- colnames(counts)
cn2 <- sub("-1$", "", cn)  # 以防万一（这份数据看起来没有 -1）

overlap <- sum(cn2 %in% anno$key)
message("[*] overlap counts colnames vs anno$key = ", overlap)
if (overlap < 1000) stop("counts 与 annotation 匹配太少：", overlap, "（理论应接近 ", expected_cells, "）")

idx <- match(cn2, anno$key)
if (any(is.na(idx))) stop("仍有部分 counts 列名在注释中找不到：请检查是否存在重复/拼写差异。")

anno2 <- anno[idx, ]
stopifnot(all(anno2$key == cn2))

## ================== 7) 处理基因名下划线（避免 Seurat 自动替换导致找不到基因） ==================
gene_map_file <- file.path(out_dir, "gene_name_underscore_to_dash_mapping.txt")
orig_genes <- rownames(counts)
new_genes  <- gsub("_", "-", orig_genes)
if (any(orig_genes != new_genes)) {
  fwrite(data.frame(original = orig_genes, seurat_used = new_genes),
         file = gene_map_file, sep = "\t")
  rownames(counts) <- new_genes
  message("[*] 检测到基因名含 '_'：已替换为 '-' 并输出映射：", gene_map_file)
}

## ================== 8) 构建 Seurat 对象 + metadata ==================
message("[*] 创建 Seurat 对象 ...")
obj <- CreateSeuratObject(counts = counts, project = "GSE131907",
                          min.cells = 0, min.features = 0)

meta <- data.frame(
  Barcode = anno2$Barcode,
  Sample  = anno2$Sample,
  AuthorCellType = anno2$Cell_type,
  AuthorCellType_refined = anno2$Cell_type.refined,
  AuthorCellSubtype      = anno2$Cell_subtype,
  stringsAsFactors = FALSE
)
rownames(meta) <- colnames(obj)
obj <- AddMetaData(obj, metadata = meta)

rm(counts, anno, anno2); gc(FALSE)

## ================== 9) QC 计算 + QC 图（before） ==================
message("[*] 计算线粒体比例 percent.mt ...")
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")

p_vln_before <- VlnPlot(obj, features = c("nFeature_RNA","nCount_RNA","percent.mt"),
                        ncol = 3, pt.size = 0.01) +
  ggtitle("QC violin (before)")
save_plot_3(p_vln_before, "QC_violin_before", width = 12, height = 4)

p_sc1_before <- FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "percent.mt") +
  ggtitle("QC scatter: nCount_RNA vs percent.mt (before)")
save_plot_3(p_sc1_before, "QC_scatter_nCount_vs_percentMT_before", width = 7, height = 6)

p_sc2_before <- FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") +
  ggtitle("QC scatter: nCount_RNA vs nFeature_RNA (before)")
save_plot_3(p_sc2_before, "QC_scatter_nCount_vs_nFeature_before", width = 7, height = 6)

## ================== 10) 按指定阈值过滤 ==================
message("[*] 开始按阈值过滤：")
message("    nFeature_RNA: [", min_features, ", ", max_features, "]")
message("    percent.mt <= ", max_percent_mt)
message("    nCount_RNA > ", min_counts)

obj <- subset(
  obj,
  subset = nFeature_RNA >= min_features &
    nFeature_RNA <= max_features &
    percent.mt   <= max_percent_mt &
    nCount_RNA   >  min_counts
)

message(sprintf("[*] 过滤后：%d cells, %d genes", ncol(obj), nrow(obj)))

p_vln_after <- VlnPlot(obj, features = c("nFeature_RNA","nCount_RNA","percent.mt"),
                       ncol = 3, pt.size = 0.01) +
  ggtitle("QC violin (after)")
save_plot_3(p_vln_after, "QC_violin_after", width = 12, height = 4)

p_sc1_after <- FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "percent.mt") +
  ggtitle("QC scatter: nCount_RNA vs percent.mt (after)")
save_plot_3(p_sc1_after, "QC_scatter_nCount_vs_percentMT_after", width = 7, height = 6)

p_sc2_after <- FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") +
  ggtitle("QC scatter: nCount_RNA vs nFeature_RNA (after)")
save_plot_3(p_sc2_after, "QC_scatter_nCount_vs_nFeature_after", width = 7, height = 6)

## ================== 11) Normalize + CellCycleScoring + 回归细胞周期 + HVG=2000 ==================
message("[*] NormalizeData（基于 UMI 计数的 log-normalization）...")
obj <- NormalizeData(obj, verbose = FALSE)

message("[*] CellCycleScoring（计算 S.Score / G2M.Score）...")
obj <- CellCycleScoring(
  obj,
  s.features   = cc.genes.updated.2019$s.genes,
  g2m.features = cc.genes.updated.2019$g2m.genes,
  set.ident    = FALSE
)

message("[*] FindVariableFeatures（n=2000）...")
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)

message("[*] ScaleData：回归 S.Score + G2M.Score（消除细胞周期影响）...")
obj <- ScaleData(
  obj,
  features = VariableFeatures(obj),
  vars.to.regress = c("S.Score","G2M.Score"),
  verbose = FALSE
)

message("[*] RunPCA / UMAP / Clustering ...")
obj <- RunPCA(obj, npcs = npcs, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:npcs, verbose = FALSE)
obj <- FindClusters(obj, resolution = resolution, verbose = FALSE)
obj <- RunUMAP(obj, dims = 1:npcs, verbose = FALSE)

## ================== 12) 作者注释 -> EcoTyper 12 类 ==================
message("[*] 进行 EcoTyper 12 类映射（结合 marker score 细分）...")
expr_log <- get_assay_mat(obj, layer_name = "data", slot_fallback = "data")  # log-normalized

obj$AuthorCoarse <- map_author_coarse(obj$AuthorCellType)
obj$EcoTyper_CellType <- refine_to_eco12(obj$AuthorCoarse, expr_log)

message("[*] EcoTyper 12 类分布（含 Unknown）：")
print(table(obj$EcoTyper_CellType, useNA = "ifany"))

## ================== 13) UMAP 作图（PDF+PNG+TIFF） ==================
p_umap_author <- DimPlot(obj, reduction = "umap", group.by = "AuthorCellType",
                         label = TRUE, repel = TRUE, raster = TRUE) +
  ggtitle("UMAP by AuthorCellType")
save_plot_3(p_umap_author, "UMAP_by_AuthorCellType", width = 10, height = 7)

p_umap_eco <- DimPlot(obj, reduction = "umap", group.by = "EcoTyper_CellType",
                      label = TRUE, repel = TRUE, raster = TRUE) +
  ggtitle("UMAP by EcoTyper 12 classes")
save_plot_3(p_umap_eco, "UMAP_by_EcoTyper12", width = 10, height = 7)

p_umap_sample <- DimPlot(obj, reduction = "umap", group.by = "Sample",
                         label = FALSE, raster = TRUE) +
  ggtitle("UMAP by Sample")
save_plot_3(p_umap_sample, "UMAP_by_Sample", width = 10, height = 7)

## ================== 14) marker FeaturePlot：分批多panel + 单基因（PDF/PNG/TIFF） ==================
marker_genes_use <- intersect(marker_genes, rownames(obj))
message("[*] marker genes found: ", length(marker_genes_use), "/", length(marker_genes))

if (length(marker_genes_use) > 0) {
  # ---- 14.1 多panel：分批输出，避免 ggsave > 50 inches 报错 ----
  chunk_size <- 30   # 每张大图最多放多少个基因（可改 24/30/36）
  ncol_panel <- 6    # 每行几个panel
  chunks <- split(marker_genes_use, ceiling(seq_along(marker_genes_use) / chunk_size))
  
  for (k in seq_along(chunks)) {
    genes_k <- chunks[[k]]
    plist <- lapply(genes_k, function(g) {
      FeaturePlot(obj, features = g, reduction = "umap",
                  order = TRUE, raster = TRUE) +
        ggtitle(g)
    })
    combined <- wrap_plots(plist, ncol = ncol_panel)
    
    # 控制尺寸：每个小图约 2.5 英寸
    w <- 2.5 * ncol_panel
    h <- 2.5 * ceiling(length(genes_k) / ncol_panel)
    
    save_plot_3(combined, paste0("UMAP_marker_FeaturePlot_panel_chunk", k),
                width = w, height = h)
  }
  
  # ---- 14.2 单基因：每个基因一张图（3种格式）----
  for (g in marker_genes_use) {
    p_g <- FeaturePlot(obj, features = g, reduction = "umap",
                       order = TRUE, raster = TRUE) +
      ggtitle(paste0("FeaturePlot: ", g))
    save_plot_3(p_g, paste0("UMAP_marker_", g), width = 6, height = 5)
  }
}

## ================== 15) 保存 Seurat 对象 ==================
seurat_rds <- file.path(out_dir, "GSE131907_seurat.qc.ccregress.rds")
saveRDS(obj, seurat_rds)
message("[*] Seurat object saved: ", seurat_rds)

## ================== 16) （可选）导出 EcoTyper 输入 ==================
# 注意：
# - 全量细胞 + 全基因 导出会非常巨大（可能 TB 级别写盘时间/空间）
# - 若想“尽量保留细胞”，建议至少把 export_genes_mode 改成 "hvg"
# - 或者只对 EcoTyper 导出设置 export_subsample=TRUE（Seurat分析仍用全量细胞）
if (isTRUE(export_ecotyper_txt)) {
  message("[*] 准备导出 EcoTyper 输入 ...")
  eco_dir <- file.path(out_dir, "EcoTyper_inputs")
  dir.create(eco_dir, showWarnings = FALSE, recursive = TRUE)
  
  # 只导出 EcoTyper 支持的 12 类（Unknown 会导致工具不稳定）
  keep_idx <- which(obj$EcoTyper_CellType %in% allowed_12)
  if (length(keep_idx) < 1000) {
    message("[!] 可用于 EcoTyper 的细胞数较少：", length(keep_idx))
  }
  cells_all <- colnames(obj)[keep_idx]
  
  # ★新增：分层下采样（只影响导出，不影响Seurat）
  if (isTRUE(export_subsample)) {
    message("[*] export_subsample=TRUE：按 Sample×EcoTyper_CellType 分层下采样到 ~", export_target_total)
    meta_now <- obj@meta.data[cells_all, , drop = FALSE]
    cells_use <- eco_stratified_sample(
      meta_df        = meta_now,
      sample_col     = "Sample",
      type_col       = "EcoTyper_CellType",
      target_total   = export_target_total,
      min_per_group  = export_min_per_group,
      max_per_group  = export_max_per_group,
      max_per_sample = export_max_per_sample,
      seed           = export_sample_seed
    )
  } else {
    cells_use <- cells_all
  }
  
  # 可选总上限（默认 Inf，不限制）
  if (is.finite(export_max_cells_total) && length(cells_use) > export_max_cells_total) {
    message("[!] 设置了 export_max_cells_total=", export_max_cells_total, "，将随机截断到该上限（仅影响导出）。")
    set.seed(export_sample_seed)
    cells_use <- sample(cells_use, export_max_cells_total)
  }
  
  message("[*] EcoTyper 导出细胞数 = ", length(cells_use))
  
  # 选择导出基因
  genes_use <- rownames(obj)
  if (export_genes_mode == "hvg") {
    hv <- VariableFeatures(obj)
    if (length(hv) > export_hvg_n) hv <- hv[1:export_hvg_n]
    genes_use <- intersect(hv, rownames(obj))
    message("[*] EcoTyper 导出基因模式=HVG，基因数 = ", length(genes_use))
  } else {
    message("[*] EcoTyper 导出基因模式=ALL，基因数 = ", length(genes_use))
  }
  
  # 取 raw counts（用于 CPM）
  counts_use <- get_assay_mat(obj, layer_name = "counts", slot_fallback = "counts")
  counts_use <- counts_use[genes_use, cells_use, drop = FALSE]
  
  # 计算 library size
  lib <- Matrix::colSums(counts_use)
  lib[lib == 0] <- 1
  
  # 处理安全列名（EcoTyper更稳）
  orig_ids <- colnames(counts_use)
  safe <- safe_ids(orig_ids)
  colnames(counts_use) <- safe
  
  mapping_file <- file.path(eco_dir, "cell_id_mapping.txt")
  fwrite(data.frame(original = orig_ids, sanitized = safe),
         file = mapping_file, sep = "\t")
  message("[*] Cell ID mapping saved: ", mapping_file)
  
  # 写注释文件
  meta_use <- obj@meta.data[cells_use, , drop = FALSE]
  annot <- data.frame(
    ID       = safe,
    CellType = meta_use$EcoTyper_CellType,
    Sample   = meta_use$Sample,
    Subtype  = meta_use$AuthorCellSubtype,
    stringsAsFactors = FALSE
  )
  annot_file <- file.path(eco_dir, "scRNA_annotation.txt")
  fwrite(annot, file = annot_file, sep = "\t")
  message("[*] EcoTyper annotation written: ", annot_file)
  
  # 写 CPM 矩阵（按基因分块写，避免一次性占用太大内存）
  mat_out <- file.path(eco_dir, "scRNA_for_ecotyper.txt")
  header  <- paste(c("Gene", safe), collapse = "\t")
  writeLines(header, mat_out)
  
  genes <- rownames(counts_use)
  ng <- length(genes)
  block_size <- 100L   # 如果细胞特别多，建议用 20~100；10万细胞建议 20~80 更稳
  nblocks <- ceiling(ng / block_size)
  message(sprintf("[*] 写 CPM 矩阵：genes=%d, cells=%d, block=%d, blocks=%d",
                  ng, length(safe), block_size, nblocks))
  
  pb <- txtProgressBar(min = 0, max = nblocks, style = 3)
  for (b in seq_len(nblocks)) {
    st <- (b - 1) * block_size + 1
    ed <- min(b * block_size, ng)
    idx <- st:ed
    
    block_counts <- counts_use[idx, , drop = FALSE]
    # CPM：按列归一
    block_cpm <- Matrix::t(Matrix::t(block_counts) / lib) * 1e6
    
    # 注意：这里会把 block 转成 dense 写出；block_size 太大时会吃内存
    block_mat <- as.matrix(block_cpm)
    df <- data.frame(Gene = genes[idx], block_mat, check.names = FALSE)
    
    fwrite(df, file = mat_out, sep = "\t", quote = FALSE,
           row.names = FALSE, col.names = FALSE, append = TRUE)
    
    rm(block_counts, block_cpm, block_mat, df)
    gc(FALSE)
    setTxtProgressBar(pb, b)
  }
  close(pb)
  
  message("[*] EcoTyper CPM matrix written: ", mat_out)
}

message("[*] All done.")
