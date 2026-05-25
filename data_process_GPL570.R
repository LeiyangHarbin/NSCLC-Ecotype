# ===== GPL570 合并 + ComBat + EcoTyper 导出 + 去重复 =====
# 依次完成：
# 1) 仅合并 GPL570 的数据集，按交集基因合并；
# 2) 以“每个数据集”为批次做 ComBat；
# 3) 导出 EcoTyper 需要的 txt（第一列 Gene），若判断为 log2 则做 2^x 反变换；
# 4) 以“按基因名保留全样本最大行，保持原始出现顺序”的策略去除重复基因；
# 5) 写出重复基因列表 duplicates_list.txt，并保存中间与最终产物。
#
# ===== 新增：基于 pData 汇总表做样本清理 + 详细日志 =====
# - normal 判定：
#   * title / tumor / tissue 任一列出现 "normal" => 标记为 normal 并剔除
#   * histology 列出现 "healthy" => 标记为 normal 并剔除
# - 额外剔除（非 NSCLC）：
#   * title 出现 "Small Cell Lung Carcinoma" => NSCLC_FALSE 并剔除
#   * histology 缺失/空 => NSCLC_FALSE 并剔除
#   * histology 含/为 CARCI / LCNE / Other => NSCLC_FALSE 并剔除
# - GSE30219 特殊规则：
#   * GSE30219 的 SQC 实际是（鳞癌）SCC：注释文件里把 SQC 改成 SCC
#   * GSE30219 的 SCC 实际是 Small Cell Lung Carcinoma：剔除（即使 title 没写出来也剔除）
# - 再剔除：overall.survival.month 或 overall.survival.status 缺失/NA/空 => NSCLC_FALSE
# - keep_flag 仅三类：TRUE / normal / NSCLC_FALSE
# - 输出：
#   * pData_merged.tsv（全量合并注释）
#   * pData_merged_flagged.tsv（全量 + keep_flag）
#   * pData_clean.tsv（仅 keep_flag==TRUE 的样本）
#   * EcoTyper 表达矩阵文件（raw + 去重后）
#   * EcoTyper 注释文件（ID / Sample(数据组) / histology / OS.month / OS.status）

options(stringsAsFactors = FALSE)

# ===== 配置 =====
rda_path    <- "lung_cancer.rda"  # 输入 .rda
GPL570_list <- c("GSE30219","GSE31210","GSE50081","GSE19188","GSE3141","GSE37745","GSE29013")
out_prefix  <- "lung_cancer_gpl570_combat_intersect"

# 输出文件
rda_out_all        <- paste0(out_prefix, "_results.rda")
rda_out_combat     <- "combat_res.rda"
txt_out_raw        <- paste0(out_prefix, "_for_EcoTyper_raw.txt")
txt_out_final      <- paste0(out_prefix, "_for_EcoTyper.txt")
dup_list_file      <- "duplicates_list.txt"

# pData 输出
pData_out_merged   <- paste0(out_prefix, "_pData_merged.tsv")
pData_out_flagged  <- paste0(out_prefix, "_pData_merged_flagged.tsv")
pData_out_clean    <- paste0(out_prefix, "_pData_clean.tsv")

# EcoTyper 注释文件（新增）
ecotyper_anno_out  <- paste0(out_prefix, "_EcoTyper_annotation.txt")

# ===== 依赖 =====
required_pkgs <- c("Biobase", "sva")
for(p in required_pkgs){
  if(!requireNamespace(p, quietly = TRUE)){
    install.packages(p)
  }
  library(p, character.only = TRUE)
}

# ===== 日志/工具函数 =====
msg <- function(...){
  message(sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste0(..., collapse = "")))
}

as_chr <- function(x){
  if(is.factor(x)) x <- as.character(x)
  x <- as.character(x)
  x[is.na(x)] <- ""
  x
}

normalize_ws <- function(x){
  x <- as_chr(x)
  x <- trimws(gsub("\\s+", " ", x))
  x
}

is_missing_val <- function(x){
  x <- as_chr(x)
  xx <- trimws(x)
  xx == "" | tolower(xx) %in% c("na","nan")
}

has_kw <- function(x, pattern){
  x <- as_chr(x)
  grepl(pattern, x, ignore.case = TRUE)
}

get_expr_matrix_from_eset <- function(eset){
  as.matrix(Biobase::exprs(eset))
}

# GSE30219: SQC -> SCC（鳞癌），SCC -> 小细胞（要剔除）
correct_histology_for_anno <- function(ds, x){
  x0 <- toupper(normalize_ws(x))
  if(ds == "GSE30219" && x0 == "SQC") return("SCC")
  normalize_ws(x)  # 保持原样（仅清理空白）
}

# ===== 0) 加载 lung_cancer =====
if(!file.exists(rda_path)) stop("找不到输入 rda: ", rda_path)
load(rda_path)
if(!exists("lung_cancer")) stop("rda 中未找到对象 lung_cancer")

msg("lung_cancer 中的数据集："); print(names(lung_cancer))
missing_in_lung_cancer <- setdiff(GPL570_list, names(lung_cancer))
if(length(missing_in_lung_cancer) > 0){
  stop("下面数据集在 lung_cancer 中缺失：", paste(missing_in_lung_cancer, collapse = ", "))
}

# ===== 1A) 汇总所有数据集 pData 到一个表（列名并集）并输出 =====
msg("Step 1A: 汇总各数据集 pData -> ", pData_out_merged)

pData_list <- list()
for(ds in GPL570_list){
  eset <- lung_cancer[[ds]]
  ph <- Biobase::pData(eset)
  ph <- as.data.frame(ph, stringsAsFactors = FALSE, check.names = FALSE)
  ph[] <- lapply(ph, function(x) if(is.factor(x)) as.character(x) else x)
  ph$dataset <- ds
  ph$sample  <- rownames(ph)
  pData_list[[ds]] <- ph
}

all_cols <- Reduce(union, lapply(pData_list, names))
all_cols <- unique(c("dataset","sample", setdiff(all_cols, c("dataset","sample"))))

pData_list_filled <- lapply(pData_list, function(d){
  miss <- setdiff(all_cols, names(d))
  for(m in miss) d[[m]] <- NA
  d[, all_cols, drop = FALSE]
})

pData_merged <- do.call(rbind, pData_list_filled)
rownames(pData_merged) <- NULL

write.table(pData_merged, file = pData_out_merged, sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE)
msg("Step 1A: 完成 | 行 x 列 = ", nrow(pData_merged), " x ", ncol(pData_merged))

# ===== 1B) 样本清理（keep_flag：TRUE / normal / NSCLC_FALSE） =====
col_title     <- "title"
col_tumor     <- "tumor"
col_tissue    <- "tissue"
col_histology <- "histology.ADC..adenocarcinoma..LCC..large.cell.carcinoma..SCC..squamous.cell.carcinoma."
col_os_month  <- "overall.survival.month"
col_os_status <- "overall.survival.status"

need_cols <- c("dataset","sample", col_title, col_tumor, col_tissue, col_histology, col_os_month, col_os_status)
miss_cols <- setdiff(need_cols, colnames(pData_merged))
if(length(miss_cols) > 0){
  msg("WARNING: pData_merged 缺少下列列，将以 NA/空处理： ", paste(miss_cols, collapse = ", "))
  for(mc in miss_cols) pData_merged[[mc]] <- NA
}

pData_merged$keep_flag <- "TRUE"
pData_merged <- pData_merged[, c("keep_flag", setdiff(colnames(pData_merged), "keep_flag")), drop = FALSE]

n_total <- nrow(pData_merged)
msg("Step 1B: 样本清理开始 | 总样本数 = ", n_total)

count_keep <- function() sum(pData_merged$keep_flag == "TRUE")

# --- B1: normal（title/tumor/tissue 含 normal；或 histology 含 healthy）
normal_kw  <- "\\bnormal\\b"
healthy_kw <- "\\bhealthy\\b"

flag_normal_1 <- has_kw(pData_merged[[col_title]],  normal_kw) |
  has_kw(pData_merged[[col_tumor]],  normal_kw) |
  has_kw(pData_merged[[col_tissue]], normal_kw)

flag_normal_2 <- has_kw(pData_merged[[col_histology]], healthy_kw)

flag_normal <- flag_normal_1 | flag_normal_2
n_normal <- sum(flag_normal, na.rm = TRUE)

if(n_normal > 0){
  pData_merged$keep_flag[flag_normal] <- "normal"
}
msg("Step B1: 剔除 normal = ", n_normal, " | 剩余(TRUE) = ", count_keep())

if(n_normal > 0){
  msg("Step B1: 各数据组剔除 normal 计数：")
  print(table(pData_merged$dataset[flag_normal]))
}

# --- B2: title 含 Small Cell Lung Carcinoma（小细胞） => NSCLC_FALSE
remain_idx <- which(pData_merged$keep_flag == "TRUE")
sclc_pat <- "Small\\s*Cell\\s*Lung\\s*Carcinoma"
flag_sclc <- rep(FALSE, nrow(pData_merged))
flag_sclc[remain_idx] <- has_kw(pData_merged[[col_title]][remain_idx], sclc_pat)

n_sclc <- sum(flag_sclc, na.rm = TRUE)
if(n_sclc > 0){
  pData_merged$keep_flag[flag_sclc] <- "NSCLC_FALSE"
}
msg("Step B2: 剔除 title 含 Small Cell Lung Carcinoma = ", n_sclc, " | 剩余(TRUE) = ", count_keep())

# --- B3: histology 缺失 => NSCLC_FALSE
remain_idx <- which(pData_merged$keep_flag == "TRUE")
h_norm <- normalize_ws(pData_merged[[col_histology]])

flag_h_missing <- rep(FALSE, nrow(pData_merged))
flag_h_missing[remain_idx] <- is_missing_val(h_norm[remain_idx])

n_h_missing <- sum(flag_h_missing, na.rm = TRUE)
if(n_h_missing > 0){
  pData_merged$keep_flag[flag_h_missing] <- "NSCLC_FALSE"
}
msg("Step B3: 剔除 histology 缺失 = ", n_h_missing, " | 剩余(TRUE) = ", count_keep())

# --- B4: histology 含/为 CARCI / LCNE / Other => NSCLC_FALSE
remain_idx <- which(pData_merged$keep_flag == "TRUE")
h_remain <- toupper(normalize_ws(pData_merged[[col_histology]][remain_idx]))

flag_bad_hist <- grepl("\\bCARCI\\b", h_remain, ignore.case = TRUE) |
  grepl("\\bLCNE\\b",  h_remain, ignore.case = TRUE) |
  grepl("\\bOTHER\\b", h_remain, ignore.case = TRUE)

flag_bad_hist_full <- rep(FALSE, nrow(pData_merged))
flag_bad_hist_full[remain_idx] <- flag_bad_hist

n_bad_hist <- sum(flag_bad_hist_full, na.rm = TRUE)
if(n_bad_hist > 0){
  pData_merged$keep_flag[flag_bad_hist_full] <- "NSCLC_FALSE"
}
msg("Step B4: 剔除 histology 含 CARCI/LCNE/Other = ", n_bad_hist, " | 剩余(TRUE) = ", count_keep())

# --- B5: GSE30219 特殊：histology == SCC（小细胞） => NSCLC_FALSE（即使 title 没写出来也剔除）
remain_idx <- which(pData_merged$keep_flag == "TRUE")
is_30219 <- pData_merged$dataset[remain_idx] == "GSE30219"
h_30219 <- toupper(normalize_ws(pData_merged[[col_histology]][remain_idx]))
flag_30219_scc <- rep(FALSE, length(remain_idx))
flag_30219_scc[is_30219] <- (h_30219[is_30219] == "SCC")

flag_30219_scc_full <- rep(FALSE, nrow(pData_merged))
flag_30219_scc_full[remain_idx] <- flag_30219_scc

n_30219_scc <- sum(flag_30219_scc_full, na.rm = TRUE)
if(n_30219_scc > 0){
  pData_merged$keep_flag[flag_30219_scc_full] <- "NSCLC_FALSE"
}
msg("Step B5: 剔除 GSE30219 中 histology==SCC（小细胞）= ", n_30219_scc, " | 剩余(TRUE) = ", count_keep())

# --- B6: NSCLC 保留规则：仅保留 ADC/SQC/SCC；
#         另外：histology 含 "favor/favour"（如 NSCLC-favor ADC）一律剔除
remain_idx <- which(pData_merged$keep_flag == "TRUE")
ds_remain <- pData_merged$dataset[remain_idx]
h_remain <- toupper(normalize_ws(pData_merged[[col_histology]][remain_idx]))

# 允许集合（注意：SQC 仍允许；GSE30219 的 SQC 会在注释文件中改成 SCC）
nsclc_true_exact <- toupper(c("ADC","SQC","SCC","SQC SCC"))

keep_nsclc <- mapply(function(ds, hx){
  if(is_missing_val(hx)) return(FALSE)
  
  # 新增：NSCLC-favor / favour（倾向性、非确定）一律不保留
  if(grepl("\\bFAVOU?R\\b", hx, ignore.case = TRUE)) return(FALSE)
  
  # 不再因为包含 NSCLC 自动保留（已移除原逻辑）
  
  # 精确匹配
  if(hx %in% nsclc_true_exact) return(TRUE)
  
  # 兜底：含关键词也保留（仅 ADC/SQC/SCC）
  if(grepl("\\bADC\\b|\\bSQC\\b|\\bSCC\\b", hx, ignore.case = TRUE)) return(TRUE)
  
  FALSE
}, ds_remain, h_remain, SIMPLIFY = TRUE)

flag_nsclc_drop_full <- rep(FALSE, nrow(pData_merged))
flag_nsclc_drop_full[remain_idx] <- !as.logical(keep_nsclc)

n_nsclc_drop <- sum(flag_nsclc_drop_full, na.rm = TRUE)
if(n_nsclc_drop > 0){
  pData_merged$keep_flag[flag_nsclc_drop_full] <- "NSCLC_FALSE"
}
msg("Step B6: 剔除不满足 NSCLC 保留规则（仅 ADC/SQC/SCC；且 favor 直接剔除）= ",
    n_nsclc_drop, " | 剩余(TRUE) = ", count_keep())



# --- B7: 生存信息缺失 => NSCLC_FALSE
remain_idx <- which(pData_merged$keep_flag == "TRUE")
os_m <- pData_merged[[col_os_month]]
os_s <- pData_merged[[col_os_status]]

flag_surv_missing <- rep(FALSE, nrow(pData_merged))
flag_surv_missing[remain_idx] <- is_missing_val(os_m[remain_idx]) | is_missing_val(os_s[remain_idx])

n_surv_missing <- sum(flag_surv_missing, na.rm = TRUE)
if(n_surv_missing > 0){
  pData_merged$keep_flag[flag_surv_missing] <- "NSCLC_FALSE"
}
msg("Step B7: 剔除 OS 信息缺失 = ", n_surv_missing, " | 剩余(TRUE) = ", count_keep())

# ===== 输出：全量带标记表 + 清理后保留表 =====
write.table(pData_merged, file = pData_out_flagged, sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE)
msg("输出全量带标记表: ", pData_out_flagged, " | 行数 = ", nrow(pData_merged))

pData_clean <- pData_merged[pData_merged$keep_flag == "TRUE", , drop = FALSE]
write.table(pData_clean, file = pData_out_clean, sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE)
msg("输出清理后保留样本表: ", pData_out_clean, " | 保留样本数 = ", nrow(pData_clean))

if(nrow(pData_clean) == 0){
  stop("清理后没有任何样本可用，请检查判定规则与列内容。")
}

# ===== 1C) 用清理后样本构建表达矩阵列表（仅 GPL570） =====
msg("Step 1C: 用保留样本提取表达矩阵并做交集基因合并")

keep_samples_by_ds <- split(pData_clean$sample, pData_clean$dataset)
ds_with_samples <- names(which(vapply(keep_samples_by_ds, length, integer(1)) > 0))
ds_use <- intersect(GPL570_list, ds_with_samples)

if(length(ds_use) < length(GPL570_list)){
  drop_ds <- setdiff(GPL570_list, ds_use)
  msg("WARNING: 下列数据组清理后无可用样本，将不参与后续合并/ComBat： ", paste(drop_ds, collapse = ", "))
}

gpl570_mats <- list()
report <- list()

for(ds in ds_use){
  msg("处理表达矩阵: ", ds)
  eset <- lung_cancer[[ds]]
  expr <- get_expr_matrix_from_eset(eset)
  
  keep_samp <- intersect(keep_samples_by_ds[[ds]], colnames(expr))
  if(length(keep_samp) == 0){
    msg("WARNING: ", ds, " 保留样本在表达矩阵列名中找不到，跳过该数据组")
    next
  }
  
  expr2 <- expr[, keep_samp, drop = FALSE]
  gpl570_mats[[ds]] <- expr2
  
  report[[ds]] <- list(
    n_samples_raw = ncol(expr),
    n_samples_kept = ncol(expr2),
    n_genes = nrow(expr2)
  )
  msg("  基因数: ", nrow(expr2), " | 保留样本数: ", ncol(expr2))
}

if(length(gpl570_mats) == 0){
  stop("没有任何数据组的表达矩阵可用于后续分析。")
}
if(length(gpl570_mats) < 2){
  msg("WARNING: 参与合并的数据组少于 2 个（", length(gpl570_mats), "），ComBat 可能无意义或无法运行。")
}

# ===== 1D) 交集基因 =====
final_genes <- Reduce(intersect, lapply(gpl570_mats, rownames))
msg("GPL570 共同基因数: ", length(final_genes))
if(length(final_genes) == 0) stop("没有共同基因，无法继续。")
if(length(final_genes) < 1000) msg("WARNING: 交集基因较少，请确认行名一致。")

# ===== 1E) 合并表达矩阵并构造 batch =====
combined_list <- list()
batch_vec <- c()
sample_meta <- data.frame(sample=character(), dataset=character(), stringsAsFactors = FALSE)

for(ds in names(gpl570_mats)){
  m <- gpl570_mats[[ds]][final_genes, , drop = FALSE]
  combined_list[[ds]] <- m
  batch_vec <- c(batch_vec, rep(ds, ncol(m)))
  sample_meta <- rbind(sample_meta, data.frame(sample = colnames(m), dataset = ds, stringsAsFactors = FALSE))
}

combined_expr <- do.call(cbind, combined_list)

na_per_gene <- rowMeans(is.na(combined_expr))
combined_expr_filt <- combined_expr[na_per_gene == 0, , drop = FALSE]
msg("合并矩阵（去 NA 后）: ", paste(dim(combined_expr_filt), collapse = " x "))

# ===== 2) ComBat（每个数据集为一批） =====
batch <- as.factor(batch_vec)
sample_meta <- sample_meta[match(colnames(combined_expr_filt), sample_meta$sample), , drop = FALSE]
if(any(is.na(sample_meta$sample))) stop("sample_meta 与列名无法对齐。")

if(length(unique(batch)) >= 2){
  msg("Running ComBat ... 批次数: ", length(unique(batch)))
  combat_res <- sva::ComBat(dat = as.matrix(combined_expr_filt),
                            batch = batch, mod = NULL,
                            par.prior = TRUE, prior.plots = FALSE)
  msg("ComBat 完成。尺寸: ", paste(dim(combat_res), collapse = " x "))
} else {
  msg("WARNING: 仅 1 个批次，跳过 ComBat，直接使用 combined_expr_filt 作为 combat_res")
  combat_res <- as.matrix(combined_expr_filt)
}

# ===== 输出 EcoTyper 注释文件（含 GSE30219 的 SQC->SCC 修正） =====
idx_map <- match(sample_meta$sample, pData_clean$sample)

anno_ds <- as_chr(sample_meta$dataset)
anno_h  <- as_chr(pData_clean[[col_histology]][idx_map])
anno_h2 <- mapply(correct_histology_for_anno, anno_ds, anno_h, SIMPLIFY = TRUE)

anno <- data.frame(
  ID = sample_meta$sample,
  Sample = sample_meta$dataset,
  histology = anno_h2,
  overall.survival.month  = as_chr(pData_clean[[col_os_month]][idx_map]),
  overall.survival.status = as_chr(pData_clean[[col_os_status]][idx_map]),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
write.table(anno, file = ecotyper_anno_out, sep = "\t", quote = FALSE, row.names = FALSE)
msg("已写出 EcoTyper 注释文件: ", ecotyper_anno_out, " | 行数: ", nrow(anno))

# ===== 保存中间结果 =====
save(final_genes, combined_expr_filt, combat_res, sample_meta, report,
     pData_merged, pData_clean,
     file = rda_out_all)
msg("保存结果至: ", rda_out_all)

# ===== 3) 导出 EcoTyper 表达矩阵（第一列 Gene），必要时 2^x 反变换 =====
save(combat_res, file = rda_out_combat)
msg("已保存 combat_res 至: ", rda_out_combat)

rownames(combat_res) <- trimws(rownames(combat_res))
bad_rows <- is.na(rownames(combat_res)) | rownames(combat_res) == ""
if(any(bad_rows)) {
  msg("删除空/NA 行名行数: ", sum(bad_rows))
  combat_res <- combat_res[!bad_rows, , drop = FALSE]
}

q <- as.numeric(quantile(as.numeric(combat_res),
                         probs = c(0,0.01,0.05,0.25,0.5,0.75,0.95,0.99,1),
                         na.rm=TRUE))
names(q) <- c("min","p1","p5","p25","median","p75","p95","p99","max")
print(q)

is_likely_log2 <- (q["max"] < 50 && q["median"] < 20)
if(is_likely_log2) {
  msg("检测到可能为 log2 值 -> 执行 2^x 反变换")
  combat_out <- 2^combat_res
  if(any(!is.finite(combat_out))) stop("反变换后出现非有限值（Inf/NaN）")
} else {
  msg("检测到可能已为线性空间 -> 跳过反变换")
  combat_out <- combat_res
}

if(any(is.na(combat_out))) stop("发现 NA 值（共 ", sum(is.na(combat_out)), " 个），请先处理 NA。")
if(any(duplicated(colnames(combat_out)))) {
  dup_samples <- unique(colnames(combat_out)[duplicated(colnames(combat_out))])
  stop("检测到重复样本名（示例）: ", paste(head(dup_samples, 10), collapse = ", "))
}

out_df_raw <- data.frame(Gene = rownames(combat_out), combat_out, check.names = FALSE)
write.table(out_df_raw, file = txt_out_raw, sep = "\t", quote = FALSE, row.names = FALSE)
msg("已写出（未去重）EcoTyper 文件: ", txt_out_raw, " | 行数: ", nrow(out_df_raw))

# ===== 4) 去重：同名基因保留全样本最大行（保持原始出现顺序） =====
df <- read.delim(txt_out_raw, check.names = FALSE, stringsAsFactors = FALSE)
gene_col <- names(df)[1]
df[[gene_col]] <- trimws(as.character(df[[gene_col]]))

numcols <- setdiff(names(df), gene_col)
if(length(numcols) == 0) stop("找不到数值列。")

row_max <- apply(df[, numcols, drop = FALSE], 1, function(x) {
  xnum <- suppressWarnings(as.numeric(trimws(as.character(x))))
  if(all(is.na(xnum))) return(-Inf)
  max(xnum, na.rm = TRUE)
})

idx_by_gene <- split(seq_len(nrow(df)), df[[gene_col]])
selected_idx <- vapply(idx_by_gene, function(idxs) idxs[which.max(row_max[idxs])], integer(1))
sel_idxs_sorted <- sort(as.integer(selected_idx))

dup_counts <- table(df[[gene_col]])
dups <- dup_counts[dup_counts > 1]
if(length(dups) > 0) {
  dupdf <- data.frame(Gene = names(dups), Count = as.integer(dups), row.names = NULL)
  write.table(dupdf, file = dup_list_file, sep = "\t", quote = FALSE, row.names = FALSE)
  msg("发现重复基因，已写入: ", dup_list_file, "（", nrow(dupdf), " 个基因）")
} else {
  msg("未发现重复基因。")
}

out_df_final <- df[sel_idxs_sorted, , drop = FALSE]
write.table(out_df_final, file = txt_out_final, sep = "\t", quote = FALSE, row.names = FALSE)
msg("完成去重并写出最终 EcoTyper 文件: ", txt_out_final, " | 行数: ", nrow(out_df_final))

# ===== 汇总 =====
msg("===== 汇总 =====")
msg("pData_merged: ", pData_out_merged)
msg("pData_flagged: ", pData_out_flagged)
msg("pData_clean: ", pData_out_clean, " | 保留样本数: ", nrow(pData_clean))
msg("ComBat 输入样本数: ", ncol(combined_expr_filt))
msg("ComBat 输入基因数: ", nrow(combined_expr_filt))
msg("EcoTyper 注释文件: ", ecotyper_anno_out)
msg("EcoTyper 原始（未去重）行数: ", nrow(out_df_raw))
msg("EcoTyper 最终（去重后）行数: ", nrow(out_df_final))
msg("输出：\n  - ", rda_out_all,
    "\n  - ", rda_out_combat,
    "\n  - ", pData_out_merged,
    "\n  - ", pData_out_flagged,
    "\n  - ", pData_out_clean,
    "\n  - ", ecotyper_anno_out,
    "\n  - ", txt_out_raw,
    "\n  - ", txt_out_final,
    if(length(dups) > 0) paste0("\n  - ", dup_list_file) else "")
msg("脚本完成。")
