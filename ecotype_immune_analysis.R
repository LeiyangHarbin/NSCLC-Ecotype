# ============================================================
# Ecotype immune interpretation (GSE68465) - FINAL v5
# - Read: GSE68465_annotation.txt + ecotype_assignment.csv
# - Output: PDF + PNG + TIFF for every plot
# - Heatmap: fixed E1..E6 order + dendrogram preserved (rotated)
# - Heatmap palette: BLUE - WHITE(0) - RED (publication style)
# - PCA/UMAP: styles A/B/C (no ellipse, no centroid X)
# ============================================================

# ------------------ 0) CONFIG ------------------
base_dir <- "C:/Users/JY/Desktop/LUAD"
ds <- "GSE68465"

anno_path    <- file.path(base_dir, ds, paste0(ds, "_annotation.txt"))
eco_csv_path <- file.path(base_dir, ds, "recovery", "Ecotypes", "ecotype_assignment.csv")

out_dir  <- file.path(base_dir, ds, "ecotype_immune_analysis_final")
plot_dir <- file.path(out_dir, "plots")
res_dir  <- file.path(out_dir, "results")

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(res_dir,  recursive = TRUE, showWarnings = FALSE)

dir_box <- file.path(plot_dir, "01_boxplots_individual")
dir_hm  <- file.path(plot_dir, "02_heatmap")
dir_dr  <- file.path(plot_dir, "03_dimred")
dir.create(dir_box, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_hm,  recursive = TRUE, showWarnings = FALSE)
dir.create(dir_dr,  recursive = TRUE, showWarnings = FALSE)

eco_levels <- paste0("E", 1:6)
eco_colors <- c(
  E1 = "#D6372E",
  E2 = "#FADD4B",
  E3 = "#70B460",
  E4 = "#E690C1",
  E5 = "#985EA8",
  E6 = "#A3A3A3"
)

TOP_N_HEATMAP <- 40
TOP_N_BOXPLOT <- 12

HEAT_CLIP <- 1.5

DPI <- 300

UMAP_N_NEIGHBORS <- 15
UMAP_MIN_DIST    <- 0.15     # 想更“分开”，可试 0.05~0.15
UMAP_METRIC      <- "cosine"
UMAP_SEED        <- 1

MAX_NA_FRAC_PER_FEATURE <- 0.2

VERBOSE <- TRUE
log_msg <- function(...) {
  if (!VERBOSE) return(invisible(NULL))
  message(sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste(..., collapse=" ")))
}

# ------------------ 1) PACKAGES ------------------
pkgs <- c("data.table", "dplyr", "tidyr", "ggplot2", "pheatmap", "grid",
          "ggrepel", "dendextend", "uwot")
for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p, repos = "https://cloud.r-project.org")
  }
}
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(grid)
  library(ggrepel)
  library(dendextend)
  library(uwot)
})

# ------------------ 2) SAVE HELPERS (PDF/PNG/TIFF) ------------------
save_plot_3 <- function(p, out_base, width=7, height=5, dpi=DPI) {
  dir.create(dirname(out_base), recursive = TRUE, showWarnings = FALSE)
  ggsave(paste0(out_base, ".pdf"),  plot = p, width = width, height = height, units="in")
  ggsave(paste0(out_base, ".png"),  plot = p, width = width, height = height, units="in", dpi = dpi)
  ggsave(paste0(out_base, ".tiff"), plot = p, width = width, height = height, units="in",
         dpi = dpi, compression="lzw")
}

save_pheatmap_3 <- function(ph, out_base, width=9, height=12, dpi=DPI) {
  dir.create(dirname(out_base), recursive = TRUE, showWarnings = FALSE)
  gt <- ph$gtable
  
  pdf(paste0(out_base, ".pdf"), width=width, height=height)
  grid.newpage(); grid.draw(gt)
  dev.off()
  
  png(paste0(out_base, ".png"), width=width, height=height, units="in", res=dpi)
  grid.newpage(); grid.draw(gt)
  dev.off()
  
  tiff(paste0(out_base, ".tiff"), width=width, height=height, units="in", res=dpi, compression="lzw")
  grid.newpage(); grid.draw(gt)
  dev.off()
}

# ------------------ 3) READ ANNOTATION ------------------
if (!file.exists(anno_path)) stop("找不到 annotation：", anno_path)
log_msg("Reading annotation:", anno_path)

anno <- fread(anno_path, data.table = FALSE, check.names = FALSE)
if (any(duplicated(colnames(anno)))) {
  log_msg("annotation duplicated colnames -> make.names(unique=TRUE)")
  colnames(anno) <- make.names(colnames(anno), unique = TRUE)
}

id_candidates <- which(tolower(colnames(anno)) %in% c("id", "id.1", "sample", "samples"))
if (length(id_candidates) == 0) {
  log_msg("annotation: no ID col found, use first column:", colnames(anno)[1])
  anno$ID <- as.character(anno[[1]])
} else {
  anno$ID <- as.character(anno[[id_candidates[1]]])
}

# ------------------ 4) READ ECOTYPE CSV ------------------
if (!file.exists(eco_csv_path)) stop("找不到 ecotype_assignment.csv：", eco_csv_path)
log_msg("Reading ecotype csv:", eco_csv_path)

eco <- fread(eco_csv_path, data.table = FALSE, check.names = FALSE)
eco_names_lower <- tolower(colnames(eco))

if (!("id" %in% eco_names_lower)) stop("ecotype csv 缺少 ID 列")
if (!("ecotype" %in% eco_names_lower)) stop("ecotype csv 缺少 Ecotype 列")

id_col_name  <- colnames(eco)[which(eco_names_lower == "id")[1]]
eco_col_name <- colnames(eco)[which(eco_names_lower == "ecotype")[1]]

eco_simple <- data.frame(
  ID = as.character(eco[[id_col_name]]),
  Ecotype = as.character(eco[[eco_col_name]]),
  stringsAsFactors = FALSE
)
eco_simple$Ecotype <- gsub("^\"|\"$", "", eco_simple$Ecotype)
eco_simple <- eco_simple[eco_simple$Ecotype %in% eco_levels, , drop = FALSE]
eco_simple <- unique(eco_simple)
eco_simple$Ecotype <- factor(eco_simple$Ecotype, levels = eco_levels)

log_msg("Ecotype csv samples:", nrow(eco_simple),
        "; counts:", paste(names(table(eco_simple$Ecotype)), table(eco_simple$Ecotype), sep="=", collapse=", "))

# ------------------ 5) MERGE ------------------
dat <- anno
dat$ID <- as.character(dat$ID)
dat <- dat %>% inner_join(eco_simple, by = "ID")
if (nrow(dat) == 0) stop("合并后 0 行：请检查 annotation 的 ID 和 ecotype csv 的 ID 是否一致。")
dat$Ecotype <- factor(as.character(dat$Ecotype), levels = eco_levels)

log_msg("Merged samples:", nrow(dat),
        "; counts:", paste(names(table(dat$Ecotype)), table(dat$Ecotype), sep="=", collapse=", "))

# ------------------ 6) IMMUNE FEATURE MATRIX ------------------
exclude_cols <- c("ID","Ecotype",
                  "OS.time","OS","DFS.time","DFS","PFS.time","PFS","DSS.time","DSS","RFS.time","RFS",
                  "Age","Gender","Tissue","Stage","Grade","Subtype","T","N","M","ACT","Radiotherapy","Smoke","Race")
exclude_cols <- intersect(exclude_cols, colnames(dat))
cand_cols <- setdiff(colnames(dat), exclude_cols)

immune_raw <- dat[, cand_cols, drop=FALSE]
immune_num <- as.data.frame(lapply(immune_raw, function(x) {
  if (is.numeric(x)) return(x)
  suppressWarnings(as.numeric(as.character(x)))
}), check.names = FALSE)

na_frac <- colMeans(is.na(immune_num))
immune_num <- immune_num[, names(na_frac)[na_frac <= MAX_NA_FRAC_PER_FEATURE], drop=FALSE]

vars <- sapply(immune_num, function(x) var(x, na.rm=TRUE))
immune_num <- immune_num[, names(vars)[is.finite(vars) & vars > 0], drop=FALSE]
if (ncol(immune_num) < 10) stop("免疫特征列太少：", ncol(immune_num))

log_msg("Immune matrix (samples x features):", nrow(immune_num), "x", ncol(immune_num))

X <- as.matrix(immune_num)
for (j in seq_len(ncol(X))) {
  x <- X[, j]
  if (all(is.na(x))) next
  med <- median(x, na.rm=TRUE)
  x[!is.finite(x) | is.na(x)] <- med
  X[, j] <- x
}
Xz <- as.matrix(scale(X))

saveRDS(list(ID=dat$ID, Ecotype=dat$Ecotype, X=X, Xz=Xz),
        file=file.path(res_dir, "immune_features_matrices.rds"))

# ------------------ 7) KRUSKAL-WALLIS ------------------
grp <- dat$Ecotype
k <- length(levels(grp))

kw_one <- function(y, g) {
  ok <- is.finite(y) & !is.na(g)
  if (sum(ok) < k*3 || length(unique(g[ok])) < 2) return(NULL)
  kt <- kruskal.test(y[ok] ~ g[ok])
  H <- as.numeric(kt$statistic)
  n <- sum(ok)
  eps2 <- max(0, (H - k + 1) / (n - k))
  data.frame(H=H, p=kt$p.value, eps2=eps2)
}

kw_tbl <- lapply(colnames(Xz), function(feat) {
  r <- kw_one(Xz[, feat], grp)
  if (is.null(r)) return(NULL)
  data.frame(feature=feat, r, stringsAsFactors=FALSE)
}) %>% bind_rows()

kw_tbl$FDR <- p.adjust(kw_tbl$p, method="BH")
kw_tbl <- kw_tbl %>% arrange(FDR, desc(eps2), feature)

write.table(kw_tbl, file.path(res_dir, "immune_kw_results.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

top_feats <- kw_tbl$feature[1:min(TOP_N_HEATMAP, nrow(kw_tbl))]
top_box   <- kw_tbl$feature[1:min(TOP_N_BOXPLOT, nrow(kw_tbl))]

writeLines(top_feats, file.path(res_dir, paste0("top_", TOP_N_HEATMAP, "_features.txt")))
writeLines(top_box,   file.path(res_dir, paste0("top_", TOP_N_BOXPLOT, "_features_for_boxplot.txt")))

log_msg("Top features ready. Top1:", top_feats[1])

# ------------------ 8) BOXPLOTS ------------------
for (feat in top_box) {
  dfp <- data.frame(Ecotype=dat$Ecotype, Value=as.numeric(X[, feat]))
  p <- ggplot(dfp, aes(Ecotype, Value, fill=Ecotype)) +
    geom_boxplot(width=0.7, outlier.size=0.4) +
    scale_fill_manual(values=eco_colors, breaks=eco_levels, drop=FALSE) +
    theme_bw() +
    theme(legend.position="none",
          axis.text.x=element_text(angle=0, hjust=0.5, vjust=0.5)) +
    labs(title=paste0(ds, " : ", feat), x="Ecotype", y="Value")
  save_plot_3(p, file.path(dir_box, paste0("boxplot_", feat)), width=5.6, height=4.2)
}
log_msg("Boxplots saved:", dir_box)

# ------------------ 9) HEATMAP (FIXED ORDER + DENDROGRAM + WHITE at 0) ------------------
df_z <- as.data.frame(Xz)
df_z$Ecotype <- grp

grp_mean <- df_z %>%
  group_by(Ecotype) %>%
  summarise(across(where(is.numeric), ~ mean(.x, na.rm=TRUE)), .groups="drop")

mat_mean <- as.matrix(grp_mean[, -1, drop=FALSE])
rownames(mat_mean) <- as.character(grp_mean$Ecotype)

present_rows <- eco_levels[eco_levels %in% rownames(mat_mean)]
mat_mean <- mat_mean[present_rows, , drop=FALSE]

mat_plot <- t(mat_mean[, top_feats, drop=FALSE])   # features x ecotypes

present_cols <- eco_levels[eco_levels %in% colnames(mat_plot)]
mat_plot <- mat_plot[, present_cols, drop=FALSE]

mat_plot <- as.matrix(mat_plot)
storage.mode(mat_plot) <- "double"

# Clip (保持矩阵维度不丢失)
mat_clip <- mat_plot
mat_clip[mat_clip >  HEAT_CLIP] <-  HEAT_CLIP
mat_clip[mat_clip < -HEAT_CLIP] <- -HEAT_CLIP
mat_clip <- as.matrix(mat_clip)
storage.mode(mat_clip) <- "double"

log_msg("Heatmap ecotype columns (final):", paste(colnames(mat_clip), collapse=", "))
log_msg("Heatmap dim:", paste(dim(mat_clip), collapse=" x "))

# 让 0 落在“中间区间”，中间颜色就是白色
# breaks 102个点 -> 101个区间；0 不在 breaks 上，而在中间区间
bk <- seq(-HEAT_CLIP, HEAT_CLIP, length.out = 102)

# 显式指定 蓝-白-红 配色（白色=0）
hm_cols <- grDevices::colorRampPalette(c("#2166AC", "white", "#B2182B"))(length(bk) - 1)

cluster_cols_flag <- (!is.null(dim(mat_clip)) && ncol(mat_clip) >= 2)
cluster_rows_flag <- (!is.null(dim(mat_clip)) && nrow(mat_clip) >= 2)

desired_col_order <- colnames(mat_clip)  # 已经是 E1..E6 顺序（present subset）

# rotate dendrogram to keep leaf order = desired_col_order, but still show "relationships"
cb <- NULL
if (cluster_cols_flag) {
  cb <- function(hc, mat) {
    if (!is.null(hc$labels) &&
        length(hc$labels) == length(desired_col_order) &&
        all(sort(hc$labels) == sort(desired_col_order))) {
      dd <- as.dendrogram(hc)
      dd <- dendextend::rotate(dd, order = desired_col_order)
      return(as.hclust(dd))
    }
    hc
  }
}

ph <- pheatmap(
  mat_clip,
  color = hm_cols,
  breaks = bk,
  cluster_rows = cluster_rows_flag,
  cluster_cols = cluster_cols_flag,
  clustering_callback = cb,
  border_color = NA,
  angle_col = 0,
  legend_breaks = c(-HEAT_CLIP, -HEAT_CLIP/2, 0, HEAT_CLIP/2, HEAT_CLIP),
  legend_labels = c(paste0("-", HEAT_CLIP),
                    paste0("-", HEAT_CLIP/2),
                    "0",
                    paste0(HEAT_CLIP/2),
                    paste0(HEAT_CLIP)),
  show_colnames = TRUE,
  show_rownames = TRUE,
  fontsize = 9,
  fontsize_row = 8,
  fontsize_col = 11,
  cellwidth = 18,
  cellheight = 10,
  main = paste0(ds, ": Top ", TOP_N_HEATMAP,
                " immune features (group mean of sample-z)"),
  silent = TRUE
)

save_pheatmap_3(ph, file.path(dir_hm, paste0("heatmap_top", TOP_N_HEATMAP, "_final")),
                width=9, height=12, dpi=DPI)

write.table(
  cbind(feature=rownames(mat_plot), as.data.frame(mat_plot, check.names=FALSE)),
  file.path(res_dir, paste0("heatmap_matrix_top", TOP_N_HEATMAP, "_groupmean_z.tsv")),
  sep="\t", quote=FALSE, row.names=FALSE
)

log_msg("Heatmap saved:", dir_hm)

# ------------------ 10) PCA A/B/C ------------------
pca <- prcomp(Xz, center=FALSE, scale.=FALSE)
pc_df <- as.data.frame(pca$x)
pc_df$Ecotype <- grp

cent_pca <- pc_df %>%
  group_by(Ecotype) %>%
  summarise(PC1=median(PC1), PC2=median(PC2), .groups="drop")

p_pca_A <- ggplot(pc_df, aes(PC1, PC2, color=Ecotype)) +
  geom_point(size=1.6, alpha=0.8) +
  ggrepel::geom_text_repel(
    data=cent_pca, aes(label=Ecotype),
    color="black", size=3.8,
    box.padding=0.25, point.padding=0.2,
    segment.size=0.2, segment.alpha=0.35,
    show.legend=FALSE
  ) +
  scale_color_manual(values=eco_colors, breaks=eco_levels, drop=FALSE) +
  theme_bw() +
  labs(title=paste0(ds, ": PCA (PC1 vs PC2)"), subtitle="Style A: labels only")
save_plot_3(p_pca_A, file.path(dir_dr, "pca_styleA_labels_only"), width=7.2, height=6.2)

p_pca_B <- ggplot(pc_df, aes(PC1, PC2, color=Ecotype)) +
  geom_point(size=1.6, alpha=0.8) +
  geom_point(data=cent_pca, aes(PC1, PC2, color=Ecotype),
             shape=21, fill="white", stroke=0.6, size=3.2, show.legend=FALSE) +
  geom_text(data=cent_pca, aes(PC1, PC2, label=Ecotype),
            color="black", size=3.2, vjust=-0.9, show.legend=FALSE) +
  scale_color_manual(values=eco_colors, breaks=eco_levels, drop=FALSE) +
  theme_bw() +
  labs(title=paste0(ds, ": PCA (PC1 vs PC2)"), subtitle="Style B: hollow centroid + labels")
save_plot_3(p_pca_B, file.path(dir_dr, "pca_styleB_hollow_centroid"), width=7.2, height=6.2)

p_pca_C <- ggplot(pc_df, aes(PC1, PC2, color=Ecotype)) +
  geom_point(size=1.4, alpha=0.7) +
  stat_density_2d(aes(group=Ecotype), geom="path",
                  linewidth=0.4, alpha=0.35, show.legend=FALSE) +
  scale_color_manual(values=eco_colors, breaks=eco_levels, drop=FALSE) +
  theme_bw() +
  labs(title=paste0(ds, ": PCA (PC1 vs PC2)"), subtitle="Style C: density contours")
save_plot_3(p_pca_C, file.path(dir_dr, "pca_styleC_density_contour"), width=7.2, height=6.2)

log_msg("PCA A/B/C saved:", dir_dr)

# ------------------ 11) UMAP A/B/C ------------------
set.seed(UMAP_SEED)
um <- uwot::umap(
  Xz,
  n_neighbors = UMAP_N_NEIGHBORS,
  min_dist    = UMAP_MIN_DIST,
  metric      = UMAP_METRIC
)

um_df <- data.frame(UMAP1=um[,1], UMAP2=um[,2], Ecotype=grp)

cent_um <- um_df %>%
  group_by(Ecotype) %>%
  summarise(UMAP1=median(UMAP1), UMAP2=median(UMAP2), .groups="drop")

p_um_A <- ggplot(um_df, aes(UMAP1, UMAP2, color=Ecotype)) +
  geom_point(size=1.6, alpha=0.8) +
  ggrepel::geom_text_repel(
    data=cent_um, aes(label=Ecotype),
    color="black", size=3.8,
    box.padding=0.25, point.padding=0.2,
    segment.size=0.2, segment.alpha=0.35,
    show.legend=FALSE
  ) +
  scale_color_manual(values=eco_colors, breaks=eco_levels, drop=FALSE) +
  theme_bw() +
  labs(title=paste0(ds, ": UMAP of immune features"),
       subtitle=paste0("Style A: labels only; metric=", UMAP_METRIC,
                       ", n_neighbors=", UMAP_N_NEIGHBORS, ", min_dist=", UMAP_MIN_DIST))
save_plot_3(p_um_A, file.path(dir_dr, "umap_styleA_labels_only"), width=7.2, height=6.2)

p_um_B <- ggplot(um_df, aes(UMAP1, UMAP2, color=Ecotype)) +
  geom_point(size=1.6, alpha=0.8) +
  geom_point(data=cent_um, aes(UMAP1, UMAP2, color=Ecotype),
             shape=21, fill="white", stroke=0.6, size=3.2, show.legend=FALSE) +
  geom_text(data=cent_um, aes(UMAP1, UMAP2, label=Ecotype),
            color="black", size=3.2, vjust=-0.9, show.legend=FALSE) +
  scale_color_manual(values=eco_colors, breaks=eco_levels, drop=FALSE) +
  theme_bw() +
  labs(title=paste0(ds, ": UMAP of immune features"),
       subtitle="Style B: hollow centroid + labels")
save_plot_3(p_um_B, file.path(dir_dr, "umap_styleB_hollow_centroid"), width=7.2, height=6.2)

p_um_C <- ggplot(um_df, aes(UMAP1, UMAP2, color=Ecotype)) +
  geom_point(size=1.4, alpha=0.7) +
  stat_density_2d(aes(group=Ecotype), geom="path",
                  linewidth=0.4, alpha=0.35, show.legend=FALSE) +
  scale_color_manual(values=eco_colors, breaks=eco_levels, drop=FALSE) +
  theme_bw() +
  labs(title=paste0(ds, ": UMAP of immune features"),
       subtitle="Style C: density contours")
save_plot_3(p_um_C, file.path(dir_dr, "umap_styleC_density_contour"), width=7.2, height=6.2)

log_msg("UMAP A/B/C saved:", dir_dr)

# ------------------ 12) DONE ------------------
log_msg("ALL DONE. Output folder:", out_dir)
