# ============================================================
# Immune-hot / cold phenotype vs Ecotype (GSE68465)
# Input:
#   - GSE68465_annotation.txt
#   - recovery/Ecotypes/ecotype_assignment.csv
# Output (each plot: PDF+PNG+TIFF):
#   - plots/hotcold/ stacked bar, boxplot, heatmap
#   - results/hotcold/ stats tables
# ============================================================

# ------------------ 0) CONFIG ------------------
base_dir <- "C:/Users/JY/Desktop/LUAD"
ds <- "GSE68465"

anno_path    <- file.path(base_dir, ds, paste0(ds, "_annotation.txt"))
eco_csv_path <- file.path(base_dir, ds, "recovery", "Ecotypes", "ecotype_assignment.csv")

out_dir  <- file.path(base_dir, ds, "ecotype_hotcold")
plot_dir <- file.path(out_dir, "plots", "hotcold")
res_dir  <- file.path(out_dir, "results", "hotcold")

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(res_dir,  recursive = TRUE, showWarnings = FALSE)

eco_levels <- paste0("E", 1:6)
eco_colors <- c(
  E1 = "#D6372E",
  E2 = "#FADD4B",
  E3 = "#70B460",
  E4 = "#E690C1",
  E5 = "#985EA8",
  E6 = "#A3A3A3"
)

DPI <- 300

# --- choose immune-hot score definition ---
# option A (recommended, simplest): ImmuneScore_estimate
HOT_SCORE_MODE <- "ImmuneScore_estimate"
# option B: ESTIMATEScore_estimate
# HOT_SCORE_MODE <- "ESTIMATEScore_estimate"
# option C: composite (ImmuneScore + CD8/Tcyto proxies if exist)
# HOT_SCORE_MODE <- "Composite"

# Hot/cold split:
HOT_SPLIT <- "median"   # "median" or "tertile"
# For tertile: top 1/3 = hot, bottom 1/3 = cold, middle removed (or kept as "mid")
TERTILE_KEEP_MID <- FALSE

# Heatmap features (for immune-hot context)
TOP_N_HEATMAP <- 30
HEAT_CLIP <- 2

VERBOSE <- TRUE
log_msg <- function(...) {
  if (!VERBOSE) return(invisible(NULL))
  message(sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste(..., collapse=" ")))
}

# ------------------ 1) PACKAGES ------------------
pkgs <- c("data.table", "dplyr", "tidyr", "ggplot2", "pheatmap", "grid", "forcats")
for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(grid)
  library(forcats)
})

# ------------------ 2) SAVE HELPERS (PDF/PNG/TIFF) ------------------
save_plot_3 <- function(p, out_base, width=7, height=5, dpi=DPI) {
  dir.create(dirname(out_base), recursive = TRUE, showWarnings = FALSE)
  ggsave(paste0(out_base, ".pdf"),  plot = p, width = width, height = height, units="in")
  ggsave(paste0(out_base, ".png"),  plot = p, width = width, height = height, units="in", dpi = dpi)
  ggsave(paste0(out_base, ".tiff"), plot = p, width = width, height = height, units="in", dpi = dpi, compression="lzw")
}

save_pheatmap_3 <- function(ph, out_base, width=9, height=6.5, dpi=DPI) {
  dir.create(dirname(out_base), recursive = TRUE, showWarnings = FALSE)
  gt <- ph$gtable
  pdf(paste0(out_base, ".pdf"), width=width, height=height)
  grid.newpage(); grid.draw(gt); dev.off()
  png(paste0(out_base, ".png"), width=width, height=height, units="in", res=dpi)
  grid.newpage(); grid.draw(gt); dev.off()
  tiff(paste0(out_base, ".tiff"), width=width, height=height, units="in", res=dpi, compression="lzw")
  grid.newpage(); grid.draw(gt); dev.off()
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
eco_simple <- unique(eco_simple[eco_simple$Ecotype %in% eco_levels, , drop = FALSE])
eco_simple$Ecotype <- factor(eco_simple$Ecotype, levels = eco_levels)

# ------------------ 5) MERGE ------------------
dat <- anno
dat$ID <- as.character(dat$ID)
dat <- dat %>% inner_join(eco_simple, by = "ID")
if (nrow(dat) == 0) stop("合并后 0 行：请检查 ID 是否一致。")
dat$Ecotype <- factor(as.character(dat$Ecotype), levels = eco_levels)

log_msg("Merged samples:", nrow(dat),
        "; counts:", paste(names(table(dat$Ecotype)), table(dat$Ecotype), sep="=", collapse=", "))

# ------------------ 6) BUILD IMMUNE-HOT SCORE ------------------
# helper to safely numeric
to_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

if (HOT_SCORE_MODE %in% c("ImmuneScore_estimate", "ESTIMATEScore_estimate")) {
  if (!(HOT_SCORE_MODE %in% colnames(dat))) {
    stop("找不到列：", HOT_SCORE_MODE, "。请检查 annotation 里是否存在该列名。")
  }
  dat$ImmuneHotScore <- to_num(dat[[HOT_SCORE_MODE]])
  score_label <- HOT_SCORE_MODE
} else if (HOT_SCORE_MODE == "Composite") {
  # Composite uses ImmuneScore_estimate + (CD8/Tcyto proxies if exist)
  base <- if ("ImmuneScore_estimate" %in% colnames(dat)) to_num(dat[["ImmuneScore_estimate"]]) else NA_real_
  
  proxies <- c(
    "T_cell_CD8_TIMER",
    "CD8_T_cells_MCPcounter",
    "Cytotoxic_lymphocytes_MCPcounter",
    "T_cells_CD8_CIBERSORT",
    "T_cells_CD8_CIBERSORT_ABS",
    "T_cells_MCPcounter"
  )
  proxies <- proxies[proxies %in% colnames(dat)]
  if (length(proxies) == 0) {
    log_msg("Composite: no CD8/cytotoxic proxy columns found. Fallback to ImmuneScore_estimate only.")
    dat$ImmuneHotScore <- base
    score_label <- "Composite(ImmuneScore)"
  } else {
    M <- sapply(proxies, function(nm) to_num(dat[[nm]]))
    # z-score each proxy and average
    Mz <- scale(M)
    comp <- rowMeans(Mz, na.rm = TRUE)
    dat$ImmuneHotScore <- as.numeric(scale(base)) + as.numeric(comp)
    score_label <- paste0("Composite(", paste(c("ImmuneScore_estimate", proxies), collapse="+"), ")")
  }
} else {
  stop("Unknown HOT_SCORE_MODE: ", HOT_SCORE_MODE)
}

# drop NA score samples
dat2 <- dat %>% filter(is.finite(ImmuneHotScore))
if (nrow(dat2) < 30) stop("有效 ImmuneHotScore 样本太少：", nrow(dat2))

# split hot/cold
if (HOT_SPLIT == "median") {
  cutv <- median(dat2$ImmuneHotScore, na.rm = TRUE)
  dat2$HotCold <- ifelse(dat2$ImmuneHotScore >= cutv, "Hot", "Cold")
  dat2$HotCold <- factor(dat2$HotCold, levels = c("Cold", "Hot"))
  split_note <- "Median split"
} else if (HOT_SPLIT == "tertile") {
  qs <- quantile(dat2$ImmuneHotScore, probs = c(1/3, 2/3), na.rm = TRUE)
  dat2$HotCold <- cut(dat2$ImmuneHotScore,
                      breaks = c(-Inf, qs[1], qs[2], Inf),
                      labels = c("Cold", "Mid", "Hot"),
                      include.lowest = TRUE)
  if (!TERTILE_KEEP_MID) dat2 <- dat2 %>% filter(HotCold != "Mid")
  dat2$HotCold <- factor(as.character(dat2$HotCold), levels = c("Cold", "Hot"))
  split_note <- ifelse(TERTILE_KEEP_MID, "Tertile (keep Mid)", "Tertile (drop Mid)")
} else {
  stop("Unknown HOT_SPLIT: ", HOT_SPLIT)
}

log_msg("Hot/cold split:", split_note, "; N=", nrow(dat2),
        "; Hot=", sum(dat2$HotCold=="Hot"), "; Cold=", sum(dat2$HotCold=="Cold"))

write.table(
  dat2 %>% select(ID, Ecotype, ImmuneHotScore, HotCold),
  file.path(res_dir, "immune_hotcold_assignments.tsv"),
  sep="\t", quote=FALSE, row.names=FALSE
)

# ------------------ 7) CHI-SQUARE: Ecotype x HotCold ------------------
tab <- table(dat2$Ecotype, dat2$HotCold)
write.table(as.data.frame.matrix(tab), file.path(res_dir, "contingency_ecotype_hotcold.tsv"),
            sep="\t", quote=FALSE)

chi <- suppressWarnings(chisq.test(tab))
# Cramer's V
n <- sum(tab)
r <- nrow(tab); c <- ncol(tab)
cramerV <- sqrt(as.numeric(chi$statistic) / (n * (min(r-1, c-1))))

stats_out <- data.frame(
  score = score_label,
  split = split_note,
  chisq = as.numeric(chi$statistic),
  df = as.numeric(chi$parameter),
  p = as.numeric(chi$p.value),
  cramerV = cramerV,
  stringsAsFactors = FALSE
)
write.table(stats_out, file.path(res_dir, "chisq_ecotype_hotcold.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

# ------------------ 8) PLOT 1: STACKED BAR (proportion) ------------------
df_bar <- as.data.frame(tab)
colnames(df_bar) <- c("Ecotype", "HotCold", "Count")
df_bar$Ecotype <- factor(as.character(df_bar$Ecotype), levels = eco_levels)
df_bar$HotCold <- factor(as.character(df_bar$HotCold), levels = c("Cold", "Hot"))

p_bar <- ggplot(df_bar, aes(Ecotype, Count, fill=HotCold)) +
  geom_bar(stat="identity", position="fill", width=0.75, color=NA) +
  scale_y_continuous(labels = function(x) paste0(round(x*100), "%")) +
  scale_fill_manual(values=c(Cold="#4C78A8", Hot="#F58518")) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle=0, hjust=0.5),
    panel.grid.major.x = element_blank()
  ) +
  labs(
    title = paste0(ds, ": Immune-hot vs cold proportions across Ecotypes"),
    subtitle = paste0("Score=", score_label, " | ", split_note,
                      " | Chi-square p=", signif(chi$p.value, 3),
                      " | Cramer's V=", round(cramerV, 3)),
    x = "Ecotype", y = "Proportion", fill = ""
  )

save_plot_3(p_bar, file.path(plot_dir, "01_stackedbar_hotcold_proportion"),
            width=7.2, height=5.2)

# ------------------ 9) PLOT 2: BOXPLOT (ImmuneHotScore by Ecotype) ------------------
p_box <- ggplot(dat2, aes(Ecotype, ImmuneHotScore, fill=Ecotype)) +
  geom_boxplot(width=0.75, outlier.size=0.35) +
  scale_fill_manual(values=eco_colors, breaks=eco_levels, drop=FALSE) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle=0, hjust=0.5),
    legend.position = "none"
  ) +
  labs(
    title = paste0(ds, ": Immune-hot score across Ecotypes"),
    subtitle = paste0("Score=", score_label, " | ", split_note),
    x="Ecotype", y="Immune-hot score"
  )

save_plot_3(p_box, file.path(plot_dir, "02_boxplot_immunhotscore_by_ecotype"),
            width=7.2, height=5.2)

# ------------------ 10) PLOT 3: HEATMAP (Ecotype mean z of selected immune features) ------------------
# Build numeric immune feature matrix from dat (exclude obvious clinical fields)
exclude_cols <- c("ID","Ecotype",
                  "OS.time","OS","DFS.time","DFS","PFS.time","PFS","DSS.time","DSS","RFS.time","RFS",
                  "Age","Gender","Tissue","Stage","Grade","Subtype","T","N","M","ACT","Radiotherapy","Smoke","Race",
                  "ImmuneHotScore","HotCold")
exclude_cols <- intersect(exclude_cols, colnames(dat2))
cand_cols <- setdiff(colnames(dat2), exclude_cols)

immune_raw <- dat2[, cand_cols, drop=FALSE]
immune_num <- as.data.frame(lapply(immune_raw, to_num), check.names = FALSE)

# drop all-NA / zero-var
immune_num <- immune_num[, colMeans(is.na(immune_num)) < 1, drop=FALSE]
vars <- sapply(immune_num, function(x) var(x, na.rm=TRUE))
immune_num <- immune_num[, names(vars)[is.finite(vars) & vars > 0], drop=FALSE]
if (ncol(immune_num) < 5) stop("heatmap: usable immune features too few: ", ncol(immune_num))

# impute NA with median
X <- as.matrix(immune_num)
for (j in seq_len(ncol(X))) {
  x <- X[, j]
  med <- median(x, na.rm=TRUE)
  x[!is.finite(x) | is.na(x)] <- med
  X[, j] <- x
}
Xz <- as.matrix(scale(X)) # feature z across samples

# rank features by KW to pick top
grp <- dat2$Ecotype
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

top_feats <- kw_tbl$feature[1:min(TOP_N_HEATMAP, nrow(kw_tbl))]
writeLines(top_feats, file.path(res_dir, paste0("heatmap_top", TOP_N_HEATMAP, "_features.txt")))

# group mean of sample-z
df_z <- as.data.frame(Xz)
df_z$Ecotype <- grp
grp_mean <- df_z %>%
  group_by(Ecotype) %>%
  summarise(across(where(is.numeric), ~ mean(.x, na.rm=TRUE)), .groups="drop")

mat_mean <- as.matrix(grp_mean[, -1, drop=FALSE])
rownames(mat_mean) <- as.character(grp_mean$Ecotype)
mat_mean <- mat_mean[eco_levels[eco_levels %in% rownames(mat_mean)], , drop=FALSE]

mat_plot <- t(mat_mean[, top_feats, drop=FALSE])     # features x ecotypes
mat_plot <- mat_plot[, eco_levels[eco_levels %in% colnames(mat_plot)], drop=FALSE]

# clip
mat_clip <- mat_plot
mat_clip[mat_clip >  HEAT_CLIP] <-  HEAT_CLIP
mat_clip[mat_clip < -HEAT_CLIP] <- -HEAT_CLIP

# --- IMPORTANT: make white at 0 (same feel as your v3) ---
bk <- seq(-HEAT_CLIP, HEAT_CLIP, length.out=101)
hm_colors <- colorRampPalette(c("#2C7BB6", "#FFFFFF", "#D7191C"))(100)

# keep ecotype order but still show a dendrogram:
# pheatmap can show col tree if cluster_cols=TRUE; to keep order, we disable col clustering,
# and draw a "relationship" dendrogram separately is complex; for step4 we prioritize fixed order.
# If you insist: we can reuse your previous rotated-dendrogram trick later.
ph <- pheatmap(
  mat_clip,
  cluster_rows = TRUE,
  cluster_cols = FALSE,          # keep E1..E6 fixed
  border_color = NA,
  angle_col = 0,
  breaks = bk,
  color = hm_colors,
  show_colnames = TRUE,
  show_rownames = TRUE,
  fontsize = 9,
  fontsize_row = 8,
  fontsize_col = 12,
  cellwidth = 20,
  cellheight = 10,
  main = paste0(ds, ": Immune features associated with Ecotype (mean z)"),
  silent = TRUE
)

save_pheatmap_3(ph, file.path(plot_dir, paste0("03_heatmap_top", TOP_N_HEATMAP, "_meanZ_white0")),
                width=8.6, height=7.0, dpi=DPI)

write.table(
  cbind(feature=rownames(mat_plot), as.data.frame(mat_plot, check.names=FALSE)),
  file.path(res_dir, paste0("heatmap_matrix_top", TOP_N_HEATMAP, "_groupmean_z.tsv")),
  sep="\t", quote=FALSE, row.names=FALSE
)

# ------------------ 11) DONE ------------------
log_msg("STEP4 DONE. Output folder:", out_dir)
