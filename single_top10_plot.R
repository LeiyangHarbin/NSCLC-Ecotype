#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(scales)
  library(viridis)
  library(stringr)
})

## ======== 1) 路径（按需修改 ROOT） ========
ROOT <- "C:/Users/JY/Desktop/LC_eco/Functional"
OUT  <- file.path(ROOT, "Step1_Functional_BC")

GO_TSV  <- file.path(OUT, "GO_results", "B.cells_S01_GO.tsv")
OUT_PDF <- file.path(OUT, "GO_top10_plots", "B.cells_S01_GO_top10_spaced.pdf")
# 如需覆盖原图：
# OUT_PDF <- file.path(OUT, "GO_top10_plots", "B.cells_S01_GO_top10.pdf")

## ======== 2) 可调参数 ========
WRAP_WIDTH   <- 50    # 通路名每行大概多少字符换行（45~60 自己调）
FONT_SIZE    <- 10    # y轴标签字号
LINE_HEIGHT  <- 1.45  # ✅ 标签内部“行距”（1.2~1.8 常用；越大越松）
PDF_WIDTH_IN <- 9     # pdf 宽度（英寸）
GAP_IN       <- 0.06  # 每个类别之间额外留白（英寸，避免贴太紧）
MIN_HEIGHT_IN <- 3.8  # 最小高度（英寸）
MAX_HEIGHT_IN <- 16   # 防止算出离谱高度（英寸，上限保护）

## ======== 3) 读入 GO 结果 ========
if (!file.exists(GO_TSV)) {
  stop("找不到文件：", GO_TSV, "\n请确认 Step1 已生成该 GO 表，或路径是否正确。")
}
go_df <- fread(GO_TSV, sep = "\t", data.table = FALSE, check.names = FALSE)

need_cols <- c("Description", "Count", "p.adjust")
miss <- setdiff(need_cols, colnames(go_df))
if (length(miss) > 0) {
  stop("GO 表缺少列：", paste(miss, collapse = ", "), "\n文件：", GO_TSV)
}

## 从文件名解析 CellType / State（不依赖表内字段）
base <- basename(GO_TSV)
m <- str_match(base, "^(.*)_(.*)_GO\\.tsv$")
cell_name <- if (!is.na(m[1,2])) m[1,2] else "B.cells"
state     <- if (!is.na(m[1,3])) m[1,3] else "S01"

## ======== 4) 取 Top10 + 正确换行（只用 \\n，不插空行） ========
df <- go_df %>%
  transmute(
    Description_raw = as.character(Description),
    Count = as.numeric(Count),
    p.adjust = as.numeric(p.adjust)
  ) %>%
  filter(!is.na(Description_raw), Description_raw != "",
         !is.na(Count), !is.na(p.adjust)) %>%
  arrange(desc(Count), p.adjust) %>%   # Count 优先，其次更显著的排前面，顺序稳定
  head(10)

if (nrow(df) == 0) stop("GO 表为空，无法作图：", GO_TSV)

df <- df %>%
  mutate(
    Description = str_wrap(Description_raw, width = WRAP_WIDTH),  # ✅ 只换行
    n_line = str_count(Description, "\n") + 1,
    neglog10_fdr = -log10(p.adjust)
  )

## 保证标签顺序与柱子严格一致（按当前 df 顺序反转显示）
df$Description <- factor(df$Description, levels = rev(df$Description))

## ======== 5) 根据“最长标签行数 + 行距”自动算一个不会互相压住的高度 ========
pt_to_in <- function(pt) pt / 72.27
line_in  <- pt_to_in(FONT_SIZE) * LINE_HEIGHT
max_label_height_in <- max(df$n_line) * line_in

n_terms <- nrow(df)

# 逻辑：每个类别至少要有“最长标签高度 + 类别间隙”这么多垂直空间
height_needed <- n_terms * (max_label_height_in + GAP_IN) + 0.8  # 0.8 作为上下边距缓冲
PDF_HEIGHT_IN <- min(MAX_HEIGHT_IN, max(MIN_HEIGHT_IN, height_needed))

message(sprintf(
  "Top10=%d, max_lines=%d, lineheight=%.2f -> PDF height=%.2f in",
  n_terms, max(df$n_line), LINE_HEIGHT, PDF_HEIGHT_IN
))

## ======== 6) 作图 ========
p <- ggplot(df, aes(x = Description, y = Count, fill = neglog10_fdr)) +
  geom_col(width = 0.75) +
  coord_flip(clip = "off") +
  scale_fill_viridis(name = expression(-log[10]("FDR")), option = "D") +
  geom_text(
    aes(label = scales::label_scientific(digits = 1)(p.adjust)),
    hjust = -0.05, size = 3.2, color = "black"
  ) +
  labs(
    x = NULL, y = "Gene count",
    title = sprintf("%s — %s (GO:BP Top10)", cell_name, state)
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.10))) +
  theme(
    panel.background = element_blank(),
    axis.text.y = element_text(
      color = "black",
      size = FONT_SIZE,
      lineheight = LINE_HEIGHT,   # ✅ 真实“行距”在这里
      vjust = 0.5
    ),
    axis.text.x  = element_text(color = "black", size = 10),
    axis.title.y = element_text(size = 10),
    axis.title.x = element_text(size = 10),
    plot.title   = element_text(size = 12, face = "bold", hjust = 0.5),
    axis.line.x  = element_line(colour = "black", linewidth = 0.5),
    axis.ticks.y = element_blank(),
    axis.line.y  = element_blank(),
    legend.text  = element_text(size = 9),
    legend.title = element_text(size = 10),
    plot.margin  = margin(5.5, 25, 5.5, 5.5)
  )

dir.create(dirname(OUT_PDF), showWarnings = FALSE, recursive = TRUE)
ggsave(OUT_PDF, plot = p,
       width = PDF_WIDTH_IN, height = PDF_HEIGHT_IN, limitsize = FALSE)

message("已输出：", OUT_PDF)
