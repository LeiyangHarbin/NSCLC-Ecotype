############################################################
## FOS 高置信(A级)靶基因分析 + 论文风网络图（完整版脚本）
## 功能：
## 1) 从 DoRothEA 读取人类 TF–target 互作，筛选 FOS 的 A 级靶基因
## 2) 与表达矩阵基因集合取交集（保证在本研究基因集内）
## 3) 用交集基因做 GO-BP 富集分析（背景 = 所有表达基因），p.adjust < 0.05
## 4) 输出靶基因列表 + GO 全表/显著表（类似 Table S5）
## 5) 绘制论文风同心圆网络图：中心 TF 为菱形，外层靶基因为圆形（ggraph）
############################################################

## ==================== 0. 安装/加载必要包 ====================
##（只需安装一次；安装请取消注释）
# install.packages(c("dplyr", "stringr", "readr", "igraph", "ggplot2", "ggraph",
#                    "tidygraph", "ggrepel", "scales", "purrr"))
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("dorothea", "clusterProfiler", "org.Hs.eg.db"))

suppressPackageStartupMessages({
  library(dorothea)
  library(dplyr)
  library(stringr)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(readr)
  library(igraph)
  
  ## 画图相关
  library(ggplot2)
  library(ggraph)
  library(tidygraph)
  library(ggrepel)
  library(scales)
  library(purrr)
})

## ==================== 参数区 ====================
TF_name <- "FOS"

## 输出目录（按需修改）
out_dir <- "C:/Users/JY/Desktop/LC_eco/TF/circos"

## 表达矩阵文件（第一列必须叫 Gene，内容为 SYMBOL）
expr_file <- file.path(out_dir, "lung_cancer_gpl570_combat_intersect_for_EcoTyper.txt")

## 同心圆层数（若靶基因少，会自动缩减）
rings_planned <- 4

## 当靶基因太多时，最多标注多少个靶基因标签（避免糊）
max_label_targets <- 100

## 随机抽样标签的随机种子（保证可复现）
label_seed <- 1

## ==================== 目录检查 ====================
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
}
stopifnot(dir.exists(out_dir))

cat("输出目录：", out_dir, "\n")
cat("表达矩阵：", expr_file, "\n\n")

############################################################
## 1. 从 DoRothEA 获取 FOS 的 A 级靶基因
############################################################

data(dorothea_hs)

FOS_all <- dorothea_hs %>%
  filter(tf == TF_name)

cat(TF_name, "在 DoRothEA 中的全部互作条数:", nrow(FOS_all), "\n")
cat("各 confidence 等级分布:\n")
print(table(FOS_all$confidence))

FOS_A <- FOS_all %>%
  filter(confidence == "A")

FOS_targets_A <- FOS_A %>%
  pull(target) %>%
  unique() %>%
  sort()

cat("\n", TF_name, "A 级靶基因数量:", length(FOS_targets_A), "\n")

out_A_all_file <- file.path(out_dir, "FOS_DoRothEA_confA_allTargets.txt")
writeLines(FOS_targets_A, con = out_A_all_file)
cat("所有 A 级 FOS 靶基因列表已写入：", out_A_all_file, "\n")

if (length(FOS_targets_A) == 0) {
  stop("DoRothEA 中 FOS 没有 A 级靶基因。")
}

############################################################
## 2. 读取表达矩阵，得到背景基因集合，并与 A 级靶基因取交集
############################################################

if (!file.exists(expr_file)) {
  stop("找不到表达矩阵文件：", expr_file)
}

expr_df <- read.table(expr_file,
                      header = TRUE,
                      sep = "\t",
                      stringsAsFactors = FALSE,
                      check.names = FALSE)

if (!"Gene" %in% colnames(expr_df)) {
  stop("表达矩阵中没有名为 'Gene' 的列，请确认列名。")
}

all_genes_universe <- expr_df$Gene %>%
  as.character() %>%
  str_trim() %>%
  .[. != ""] %>%
  unique() %>%
  sort()

cat("\nGO 背景基因（Gene 列）数量:", length(all_genes_universe), "\n")

FOS_targets_A_inExpr <- intersect(FOS_targets_A, all_genes_universe) %>%
  unique() %>%
  sort()

cat("A 级 FOS 靶基因中落在表达矩阵里的数量:",
    length(FOS_targets_A_inExpr), "\n")

out_A_inExpr_file <- file.path(out_dir, "FOS_DoRothEA_confA_targets_inExpr.txt")
writeLines(FOS_targets_A_inExpr, con = out_A_inExpr_file)
cat("A 级 FOS 靶基因与表达基因的交集列表已写入：", out_A_inExpr_file, "\n")

if (length(FOS_targets_A_inExpr) < 5) {
  warning("用于 GO 的基因少于 5 个，富集结果可能不稳定。")
}

############################################################
## 3. GO-BP 富集分析（背景=所有表达基因），p.adjust < 0.05
############################################################

if (length(FOS_targets_A_inExpr) > 0) {
  
  ego_FOS <- enrichGO(
    gene          = FOS_targets_A_inExpr,
    universe      = all_genes_universe,
    OrgDb         = org.Hs.eg.db,
    keyType       = "SYMBOL",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 1,
    qvalueCutoff  = 1,
    readable      = FALSE
  )
  
  go_df_all <- as.data.frame(ego_FOS)
  cat("\nGO term 总数:", nrow(go_df_all), "\n")
  
  go_df_sig <- go_df_all %>%
    dplyr::filter(p.adjust < 0.05) %>%
    arrange(p.adjust, pvalue)
  
  cat("按 p.adjust < 0.05 后，显著 GO term 数量:", nrow(go_df_sig), "\n")
  
  ## 输出全部 GO 结果
  out_go_all <- file.path(out_dir, "FOS_GO_confA_allTerms.csv")
  write.csv(go_df_all, file = out_go_all, row.names = FALSE)
  cat("全部 GO 结果已写入：", out_go_all, "\n")
  
  ## 输出类似 Table S5 的显著 GO 表（你也可在这里挑列）
  ## clusterProfiler 默认列：ID, Description, GeneRatio, BgRatio, pvalue, p.adjust, qvalue, geneID, Count
  out_go_sig <- file.path(out_dir, "FOS_GO_confA_sig_padj0.05_like_S5.csv")
  write.csv(go_df_sig, file = out_go_sig, row.names = FALSE)
  cat("p.adjust < 0.05 的显著 GO 表已写入：", out_go_sig, "\n")
  
} else {
  warning("用于 GO 的基因为 0，跳过 GO 富集。")
}

############################################################
## 4. 论文风多层同心圆网络图（TF=菱形，ggraph）
############################################################

if (length(FOS_targets_A_inExpr) > 0) {
  
  ## 构建边表：TF -> target
  edges <- data.frame(
    from = TF_name,
    to   = FOS_targets_A_inExpr,
    stringsAsFactors = FALSE
  )
  
  g <- graph_from_data_frame(edges, directed = FALSE)
  
  ## 稳定排序（保证每次出图一致）
  target_names <- sort(setdiff(V(g)$name, TF_name))
  n_target <- length(target_names)
  
  ## --- 手工同心圆坐标：内少外多 ---
  coords <- matrix(0, nrow = vcount(g), ncol = 2)
  rownames(coords) <- V(g)$name
  coords[TF_name, ] <- c(0, 0)
  
  layers <- rings_planned
  if (n_target < layers) layers <- n_target
  if (layers < 1) stop("layers < 1，无法绘图。")
  
  ## 权重：1:layers（越外越多）
  layer_weights <- (1:layers) / sum(1:layers)
  layer_sizes <- floor(layer_weights * n_target)
  
  ## 补齐取整误差：从外往内补
  remain <- n_target - sum(layer_sizes)
  if (remain > 0) {
    for (i in layers:1) {
      if (remain == 0) break
      layer_sizes[i] <- layer_sizes[i] + 1
      remain <- remain - 1
    }
  }
  
  ## 分配并写坐标
  start_idx <- 1
  for (l in 1:layers) {
    this_n <- layer_sizes[l]
    if (this_n <= 0) next
    
    end_idx <- min(start_idx + this_n - 1, n_target)
    target_sub <- target_names[start_idx:end_idx]
    vertex_idx <- match(target_sub, V(g)$name)
    
    radius <- 4 * l  # 圈间距：可调 3.5*l / 5*l
    m <- length(vertex_idx)
    
    angles <- seq(0, 2*pi, length.out = m + 1)[1:m]
    coords[vertex_idx, 1] <- radius * cos(angles)
    coords[vertex_idx, 2] <- radius * sin(angles)
    
    start_idx <- end_idx + 1
    if (start_idx > n_target) break
  }
  
  coords_plot <- coords[V(g)$name, , drop = FALSE]
  
  ## --- tidygraph 写入坐标 ---
  tg <- as_tbl_graph(g) %>%
    activate(nodes) %>%
    mutate(
      type = ifelse(name == TF_name, "TF", "Target"),
      x = coords_plot[, 1],
      y = coords_plot[, 2]
    )
  
  ## --- 背景圆环（淡灰） ---
  radii <- 4 * (1:layers)
  circle_df <- map_df(radii, function(r) {
    a <- seq(0, 2*pi, length.out = 361)
    data.frame(r = r, x = r*cos(a), y = r*sin(a))
  })
  
  ## --- 标签策略：太多就只标 TF + 抽样部分靶基因 ---
  label_vec <- V(g)$name
  if (n_target > max_label_targets) {
    set.seed(label_seed)
    keep <- c(TF_name, sample(target_names, max_label_targets))
    label_vec[!(label_vec %in% keep)] <- ""
  }
  tg <- tg %>%
    activate(nodes) %>%
    mutate(label = label_vec)
  
  ## --- 配色 ---
  col_tf     <- "#D55E00"  # 橙红
  col_target <- "#98FB98"  # 淡绿
  
  ## --- 绘图 ---
  p <- ggraph(tg, layout = "manual", x = x, y = y) +
    geom_path(
      data = circle_df,
      aes(x = x, y = y, group = r),
      linewidth = 0.35,
      color = "grey92"
    ) +
    geom_edge_link0(
      color = "grey75",
      alpha = 0.6,
      linewidth = 0.35
    ) +
    geom_node_point(
      aes(shape = type, fill = type, size = type),
      color = "grey15",
      stroke = 0.35
    ) +
    scale_shape_manual(values = c(TF = 23, Target = 21)) +  # 23=菱形，21=圆形
    scale_fill_manual(values = c(TF = col_tf, Target = alpha(col_target, 0.85))) +
    scale_size_manual(values = c(TF = 19, Target = 14)) +
    # 1) TF 标签：固定在菱形内部，不避让
    geom_node_text(
      aes(label = ifelse(type == "TF", name, "")),
      repel = FALSE,
      family = "sans",
      fontface = "bold",
      size = 4.2,
      color = "white"     # 让字在橙色菱形上更清晰
    ) +
    
    # 2) Target 标签：避让，防重叠
    geom_node_text(
      aes(label = ifelse(type == "Target", label, "")),
      repel = FALSE,          # 关键：不要 repel
      family = "sans",
      size = 2.6,
      fontface = "bold",
      color = "grey15"
    ) +
    
    coord_equal(clip = "off") +
    theme_void(base_family = "sans") +
    theme(
      plot.margin = margin(14, 14, 14, 14),
      legend.position = c(0.02, 0.98),
      legend.justification = c(0, 1),
      legend.background = element_rect(fill = alpha("white", 0.85), color = NA),
      plot.title = element_text(size = 14, face = "bold", color = "grey10"),
      plot.subtitle = element_text(size = 10.5, color = "grey25")
    ) +
    guides(size = "none") +
    labs(
      title = paste0(TF_name, "–target network (DoRothEA confidence A, expressed genes)"),
      subtitle = paste0("Targets in expression set: n = ", n_target,
                        " | rings = ", layers,
                        ifelse(n_target > max_label_targets,
                               paste0(" | labeled targets = ", max_label_targets, " (sampled)"),
                               "")
      ),
      fill = NULL,
      shape = NULL
    )
  
  p <- p +
    guides(
      fill  = guide_legend(override.aes = list(size = 7)),
      shape = guide_legend(override.aes = list(size = 7))
    )
  
  
  
  ## --- 输出：PDF + 高分辨率PNG ---
  out_pdf <- file.path(out_dir, "FOS_confA_targets_network_multiRing_paperStyle.pdf")
  out_png <- file.path(out_dir, "FOS_confA_targets_network_multiRing_paperStyle_600dpi.png")
  
  ## 优先用 cairo_pdf（字体更稳），不支持则退回默认 pdf
  if (capabilities("cairo")) {
    ggsave(out_pdf, p, width = 10.5, height = 10.5, device = cairo_pdf)
  } else {
    ggsave(out_pdf, p, width = 10.5, height = 10.5, device = "pdf")
  }
  ggsave(out_png, p, width = 10.5, height = 10.5, dpi = 600, bg = "white")
  
  
  ## --- 输出：再加一个TIFF ---
  out_tiff <- file.path(out_dir, "FOS_confA_targets_network_multiRing_paperStyle_600dpi.tiff")
  
  ggsave(
    filename = out_tiff,
    plot = p,
    width = 10.5, height = 10.5,
    units = "in",
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )
  
  
  
  cat("\n论文风网络图已输出：\n", out_pdf, "\n", out_png, "\n", out_tiff, "\n")
  
} else {
  warning("用于绘制网络图的基因为 0，跳过绘图。")
}

############################################################
## 结束
############################################################
