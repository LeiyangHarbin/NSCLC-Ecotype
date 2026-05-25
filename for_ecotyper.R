# ===================== 配置 =====================
CELL_QS   <- "data/Cell-infiltration-list.qs"  # 免疫浸润 list（可选；不想合并免疫就设为 NA）
SYMBOL_QS <- "data/symbol.qs"                  # 含 total_expr_list / total_clin_list

dataset_to_extract <- "GSE68465"

out_txt  <- paste0(dataset_to_extract, ".txt")
out_anno <- paste0(dataset_to_extract, "_annotation.txt")
out_rda  <- paste0(dataset_to_extract, "_export_backup.rda")

# 输出空间：
# "as_is"   -> 不做反log2（推荐：如果你不确定 EcoTyper 要不要非log，先用这个）
# "nonlog"  -> 若检测到 log2，则做 2^x 或 2^x-1 反变换
OUTPUT_SPACE <- "nonlog"

# 反 log2 方法（仅 OUTPUT_SPACE="nonlog" 时生效）
INVERSE_METHOD <- "2pow"  # "2pow" 或 "minus1"

# NA 删除策略（针对表达矩阵）
# "none" | "columns" | "rows" | "both"
NA_REMOVE_METHOD <- "columns"

# 是否从临床列中移除 normal 样本
REMOVE_NORMALS <- TRUE
NORMAL_COL_CANDIDATES <- c("Tumor.or.normal", "tumor")  # 依次检查这些列是否包含 normal

# annotation 是否合并免疫浸润特征（144列，文件会更大）
ADD_IMMUNE_FEATURES_TO_ANNOT <- TRUE

VERBOSE <- TRUE
log_msg <- function(...) {
  if (!VERBOSE) return(invisible(NULL))
  txt <- paste(..., collapse = " ")
  message(sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), txt))
}

# ===================== 依赖 =====================
if (!requireNamespace("qs", quietly = TRUE)) stop("请先安装 qs")
library(qs)

# ===================== 工具函数 =====================
resolve_name <- function(target, candidates) {
  if (target %in% candidates) return(target)
  hits <- candidates[grepl(target, candidates, ignore.case = TRUE)]
  if (length(hits) == 0) stop("找不到数据集：", target, "；候选示例：", paste(head(candidates, 10), collapse = ", "))
  log_msg("模糊匹配到多个候选，默认用第一个：", paste(hits, collapse = ", "))
  hits[1]
}

as_numeric_matrix <- function(df_or_mat) {
  m <- as.matrix(df_or_mat)
  storage.mode(m) <- "numeric"
  m
}

# 若无行名，尝试把第一列当基因名
ensure_gene_rownames <- function(mat) {
  if (!is.null(rownames(mat))) return(mat)
  cn <- colnames(mat)
  if (!is.null(cn) && length(cn) >= 1 && grepl("gene|symbol", tolower(cn[1]))) {
    rn <- as.character(mat[, 1])
    mat2 <- mat[, -1, drop = FALSE]
    rownames(mat2) <- rn
    return(mat2)
  }
  stop("表达矩阵没有行名（基因），且第一列也不像 Gene/Symbol 列，无法自动处理。")
}

# 去重：同名基因保留 rowMeans 最大那一行
dedup_keep_maxmean <- function(mat) {
  rn <- rownames(mat)
  if (is.null(rn)) stop("表达矩阵缺少行名（基因）。")
  if (!any(duplicated(rn))) return(mat)
  keep_idx <- tapply(seq_along(rn), rn, function(idxs) {
    if (length(idxs) == 1) return(idxs)
    rowmeans <- rowMeans(mat[idxs, , drop = FALSE], na.rm = TRUE)
    idxs[which.max(rowmeans)]
  })
  mat[unlist(keep_idx), , drop = FALSE]
}

# log2 判断（启发式）
is_log2_matrix <- function(mat) {
  v <- as.numeric(mat)
  v <- v[is.finite(v)]
  if (length(v) == 0) return(FALSE)
  qs <- quantile(v, probs = c(0, .01, .25, .5, .75, .99, 1), na.rm = TRUE)
  log_msg("数值分位数(0,1%,25%,50%,75%,99%,100%)：", paste(round(qs, 4), collapse = ", "))
  if (any(v < 0)) return(TRUE)
  if (qs["99%"] <= 25) return(TRUE)
  FALSE
}

remove_normals_by_clin <- function(expr, clin) {
  if (is.null(clin)) return(list(expr = expr, clin = clin, removed = character(0)))
  
  # 尽量设置临床行名 = 样本ID
  clin2 <- as.data.frame(clin, check.names = FALSE, stringsAsFactors = FALSE)
  if ("ID" %in% colnames(clin2) && is.null(rownames(clin2))) rownames(clin2) <- clin2$ID
  
  removed_all <- character(0)
  
  for (colnm in NORMAL_COL_CANDIDATES) {
    if (!(colnm %in% colnames(clin2))) next
    vals <- as.character(clin2[[colnm]])
    idx <- grepl("normal", vals, ignore.case = TRUE)
    if (!any(idx, na.rm = TRUE)) next
    
    cand <- rownames(clin2)[which(idx)]
    cand <- intersect(cand, colnames(expr))
    removed_all <- unique(c(removed_all, cand))
  }
  
  if (length(removed_all) > 0) {
    log_msg("检测到 normal/对照样本并将移除：", length(removed_all), "；示例：", paste(head(removed_all, 5), collapse = ", "))
    expr2 <- expr[, setdiff(colnames(expr), removed_all), drop = FALSE]
    clin2 <- clin2[intersect(rownames(clin2), colnames(expr2)), , drop = FALSE]
    return(list(expr = expr2, clin = clin2, removed = removed_all))
  }
  
  list(expr = expr, clin = clin2, removed = character(0))
}

apply_na_policy <- function(mat, method = "columns") {
  if (!(method %in% c("none", "columns", "rows", "both"))) stop("未知 NA_REMOVE_METHOD：", method)
  if (method == "none") return(mat)
  
  if (method %in% c("columns", "both")) {
    bad_cols <- which(colSums(!is.finite(mat)) > 0)
    if (length(bad_cols) > 0) {
      log_msg("按 NA 策略移除含 NA/Inf 的样本列：", length(bad_cols), "；示例：", paste(head(colnames(mat)[bad_cols], 5), collapse = ", "))
      mat <- mat[, -bad_cols, drop = FALSE]
    }
  }
  if (method %in% c("rows", "both")) {
    bad_rows <- which(rowSums(!is.finite(mat)) > 0)
    if (length(bad_rows) > 0) {
      log_msg("按 NA 策略移除含 NA/Inf 的基因行：", length(bad_rows), "；示例：", paste(head(rownames(mat)[bad_rows], 5), collapse = ", "))
      mat <- mat[-bad_rows, , drop = FALSE]
    }
  }
  
  if (ncol(mat) == 0) stop("NA 删除后无样本列可用；请把 NA_REMOVE_METHOD 改为 'none' 或换策略。")
  if (nrow(mat) == 0) stop("NA 删除后无基因行可用；请把 NA_REMOVE_METHOD 改为 'none' 或换策略。")
  mat
}

# ===================== 读取数据 =====================
log_msg("读取 symbol 数据：", SYMBOL_QS)
symbol_data <- qread(SYMBOL_QS)

expr_list <- symbol_data$total_expr_list
clin_list <- symbol_data$total_clin_list

if (!is.list(expr_list) || length(expr_list) == 0) stop("total_expr_list 不存在或为空。")
all_ds <- names(expr_list)
ds <- resolve_name(dataset_to_extract, all_ds)

log_msg("目标数据集：", ds)

expr <- expr_list[[ds]]
expr <- as_numeric_matrix(expr)
expr <- ensure_gene_rownames(expr)

clin <- NULL
if (is.list(clin_list) && ds %in% names(clin_list)) clin <- clin_list[[ds]]

# 可选：免疫浸润
immune <- NULL
if (!is.na(CELL_QS) && file.exists(CELL_QS)) {
  log_msg("读取 cell_list：", CELL_QS)
  cell_list <- qread(CELL_QS)
  if (is.list(cell_list) && ds %in% names(cell_list)) immune <- cell_list[[ds]]
}

# ===================== 对齐样本 & 处理 normal =====================
# 表达矩阵是 基因×样本
log_msg("原始表达矩阵维度（基因×样本）：", nrow(expr), " x ", ncol(expr))

# 删除 normal（基于临床列）
if (REMOVE_NORMALS) {
  rr <- remove_normals_by_clin(expr, clin)
  expr <- rr$expr
  clin <- rr$clin
  if (length(rr$removed) == 0) log_msg("未检测到 normal 样本（或无法映射），保留全部样本。")
}

# 如果存在免疫数据，转换为 行名=样本ID
if (!is.null(immune)) {
  immune <- as.data.frame(immune, check.names = FALSE, stringsAsFactors = FALSE)
  if ("ID" %in% colnames(immune)) {
    rownames(immune) <- immune$ID
    immune$ID <- NULL
  }
  immune[is.nan(as.matrix(immune))] <- NA
}

# 保留共同样本（推荐：让表达/临床/免疫三者一致）
common <- colnames(expr)
if (!is.null(clin) && !is.null(rownames(clin))) common <- intersect(common, rownames(clin))
if (!is.null(immune) && !is.null(rownames(immune))) common <- intersect(common, rownames(immune))

log_msg("三者可对齐的共同样本数：", length(common))
if (length(common) < 5) log_msg("注意：共同样本很少，可能是样本ID格式不一致（是否被 make.names 改过）。")

expr <- expr[, common, drop = FALSE]
if (!is.null(clin) && !is.null(rownames(clin))) clin <- clin[common, , drop = FALSE]
if (!is.null(immune) && !is.null(rownames(immune))) immune <- immune[common, , drop = FALSE]

# ===================== 表达矩阵清洗：NA策略 + 去重 + 可选反log =====================
expr <- apply_na_policy(expr, NA_REMOVE_METHOD)
expr <- dedup_keep_maxmean(expr)

log_msg("清洗后表达矩阵维度：", nrow(expr), " x ", ncol(expr))

log2_flag <- is_log2_matrix(expr)
log_msg("log2 判定：", log2_flag)

expr_out <- expr
if (OUTPUT_SPACE == "nonlog" && log2_flag) {
  if (INVERSE_METHOD == "2pow") {
    log_msg("执行反log：2^x")
    expr_out <- 2^expr
  } else if (INVERSE_METHOD == "minus1") {
    log_msg("执行反log：2^x - 1（负值截断为0）")
    expr_out <- pmax(0, 2^expr - 1)
  } else stop("未知 INVERSE_METHOD：", INVERSE_METHOD)
} else {
  log_msg("OUTPUT_SPACE='", OUTPUT_SPACE, "'：不做反log输出。")
}

# ===================== 写出表达 txt（首列 GeneSymbol） =====================
df_out <- data.frame(GeneSymbol = rownames(expr_out), expr_out, check.names = FALSE, stringsAsFactors = FALSE)
log_msg("写出表达矩阵：", out_txt)
write.table(df_out, file = out_txt, sep = "\t", quote = FALSE, row.names = FALSE)

# ===================== 写出 annotation =====================
anno <- data.frame(ID = colnames(expr_out), check.names = FALSE, stringsAsFactors = FALSE)

# 加临床
if (!is.null(clin)) {
  clin2 <- as.data.frame(clin, check.names = FALSE, stringsAsFactors = FALSE)
  clin2[] <- lapply(clin2, function(x) if (is.factor(x)) as.character(x) else x)
  keep_cols <- names(clin2)[!vapply(clin2, function(x) all(is.na(x)), logical(1))]
  if (length(keep_cols) > 0) {
    anno <- cbind(anno, clin2[anno$ID, keep_cols, drop = FALSE])
  }
}

# 加免疫浸润（可选）
if (ADD_IMMUNE_FEATURES_TO_ANNOT && !is.null(immune)) {
  immune2 <- as.data.frame(immune, check.names = FALSE, stringsAsFactors = FALSE)
  immune2[] <- lapply(immune2, function(x) if (is.factor(x)) as.character(x) else x)
  anno <- cbind(anno, immune2[anno$ID, , drop = FALSE])
}

log_msg("写出 annotation：", out_anno)
write.table(anno, file = out_anno, sep = "\t", quote = FALSE, row.names = FALSE)

# ===================== 保存备份 =====================
save_obj <- list(
  dataset_name = ds,
  expr_clean = expr,
  expr_export = expr_out,
  clin = clin,
  immune = immune,
  detected_log2 = log2_flag,
  output_space = OUTPUT_SPACE,
  inverse_method = INVERSE_METHOD,
  na_remove_method = NA_REMOVE_METHOD,
  removed_normals = if (exists("rr")) rr$removed else character(0),
  timestamp = Sys.time(),
  sessionInfo = sessionInfo()
)
log_msg("保存备份：", out_rda)
save(save_obj, file = out_rda)

log_msg("完成。输出：", out_txt, "；", out_anno, "；", out_rda)
