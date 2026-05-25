#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(scales)
  library(viridis)
  library(circlize)
  library(stringr)
  library(RColorBrewer)
})

## ================= 路径 =================
ROOT      <- "C:/Users/JY/Desktop/LC_eco/Functional"
DISC      <- file.path(ROOT, "data/DiscoveryOutput")
lung_cancer_FILE <- file.path(ROOT, "data/lung_cancer_gpl570_combat_intersect_for_EcoTyper.txt")
H_GMT     <- file.path(ROOT, "Pathway/h.all.v7.5.1.symbols.gmt")
IMM_CSV   <- file.path(ROOT, "Pathway/Geneappend3.csv")

## 代谢基因集目录
MET_DIR   <- file.path(ROOT, "Pathway/metabolic_gene")
MET_GENE  <- file.path(MET_DIR, "metabolic_gene.txt")
# MET_CAT 作为参考，不强制使用
MET_CAT   <- file.path(MET_DIR, "metabolic_category.txt")

## ================= 输出目录 =================
OUT           <- file.path(ROOT, "Step1_Functional_BC")
DIR_GO_TAB    <- file.path(OUT, "GO_results")
DIR_GO_PLOT   <- file.path(OUT, "GO_top10_plots")
DIR_H_TAB     <- file.path(OUT, "Hallmark_results")
DIR_I_TAB     <- file.path(OUT, "ImmPort_results")
DIR_M_TAB     <- file.path(OUT, "Metabolic_results")
DIR_M_PLOT    <- file.path(OUT, "Metabolic_top10_plots")
DIR_CIR       <- file.path(OUT, "Circos")

dir.create(OUT,           showWarnings = FALSE, recursive = TRUE)
dir.create(DIR_GO_TAB,    showWarnings = FALSE)
dir.create(DIR_GO_PLOT,   showWarnings = FALSE)
dir.create(DIR_H_TAB,     showWarnings = FALSE)
dir.create(DIR_I_TAB,     showWarnings = FALSE)
dir.create(DIR_M_TAB,     showWarnings = FALSE)
dir.create(DIR_M_PLOT,    showWarnings = FALSE)
dir.create(DIR_CIR,       showWarnings = FALSE)

## ================= 小工具 =================
read_gmt_df <- function(gmt_file) {
  con <- file(gmt_file, "r"); on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  parts <- strsplit(lines, "\t", fixed = TRUE)
  res <- lapply(parts, function(x){
    if (length(x) < 3) return(NULL)
    term  <- x[[1]]
    genes <- unique(toupper(x[-c(1,2)]))
    if (!length(genes)) return(NULL)
    data.frame(term = term, gene = genes, stringsAsFactors = FALSE)
  })
  dplyr::bind_rows(res)
}

plot_go_top10 <- function(go_df, cell_name, st, outdir, width=9, height=3.8) {
  df <- go_df
  df$Count <- as.numeric(df$Count)
  df <- df[order(-df$Count), ]
  df <- head(df, 10)
  if (nrow(df) == 0) return(invisible(NULL))
  
  df$Description  <- factor(df$Description, levels = rev(unique(df$Description)))
  df$neglog10_fdr <- -log10(df$p.adjust)
  
  p <- ggplot(df, aes(x = Description, y = Count, fill = neglog10_fdr)) +
    geom_col(width = 0.75) +
    coord_flip() +
    scale_fill_viridis(name = expression(-log[10]("FDR")), option = "D") +
    geom_text(aes(label = scales::label_scientific(digits = 1)(p.adjust)),
              hjust = -0.05, size = 3.2, color = "black") +
    labs(x = NULL, y = "Gene count",
         title = sprintf("%s — %s (GO:BP Top10)", cell_name, st)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.10))) +
    theme(
      panel.background=element_blank(),
      axis.text.y  =element_text(color="black", size=10),
      axis.text.x  =element_text(color="black", size=10),
      axis.title.y =element_text(size=10),
      axis.title.x =element_text(size=10),
      plot.title   =element_text(size=12, face="bold", hjust=0.5),
      panel.border =element_blank(),
      axis.line.x  =element_line(colour="black", linewidth=.5),
      axis.ticks.y =element_blank(),
      axis.line.y  =element_blank(),
      legend.text  =element_text(size=9),
      legend.title =element_text(size=10)
    )
  
  ggsave(file.path(outdir, sprintf("%s_%s_GO_top10.pdf", cell_name, st)),
         plot = p, width = width, height = height)
}

## 代谢富集的 Top10 柱图（可选）
plot_met_top10 <- function(met_df, cell_name, st, outdir, width=9, height=3.8) {
  df <- met_df
  df$Count <- as.numeric(df$Count)
  df <- df[order(-df$Count), ]
  df <- head(df, 10)
  if (nrow(df) == 0) return(invisible(NULL))
  
  df$Description  <- factor(df$Description, levels = rev(unique(df$Description)))
  df$neglog10_fdr <- -log10(df$p.adjust)
  
  p <- ggplot(df, aes(x = Description, y = Count, fill = neglog10_fdr)) +
    geom_col(width = 0.75) +
    coord_flip() +
    scale_fill_viridis(name = expression(-log[10]("FDR")), option = "D") +
    geom_text(aes(label = scales::label_scientific(digits = 1)(p.adjust)),
              hjust = -0.05, size = 3.2, color = "black") +
    labs(x = NULL, y = "Gene count",
         title = sprintf("%s — %s (Metabolic Top10)", cell_name, st)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.10))) +
    theme(
      panel.background=element_blank(),
      axis.text.y  =element_text(color="black", size=10),
      axis.text.x  =element_text(color="black", size=10),
      axis.title.y =element_text(size=10),
      axis.title.x =element_text(size=10),
      plot.title   =element_text(size=12, face="bold", hjust=0.5),
      panel.border =element_blank(),
      axis.line.x  =element_line(colour="black", linewidth=.5),
      axis.ticks.y =element_blank(),
      axis.line.y  =element_blank(),
      legend.text  =element_text(size=9),
      legend.title =element_text(size=10)
    )
  
  ggsave(file.path(outdir, sprintf("%s_%s_Metabolic_top10.pdf", cell_name, st)),
         plot = p, width = width, height = height)
}

summarize_enrich <- function(df) {
  if (is.null(df) || !nrow(df)) {
    list(n_sig = 0, min_p = NA_real_, min_fdr = NA_real_)
  } else {
    list(
      n_sig   = nrow(df),
      min_p   = suppressWarnings(min(df$pvalue,  na.rm = TRUE)),
      min_fdr = suppressWarnings(min(df$p.adjust, na.rm = TRUE))
    )
  }
}

## ================= 背景集合（来自 lung_cancer 表达矩阵） =================
stopifnot(file.exists(lung_cancer_FILE))
lung_cancer <- fread(lung_cancer_FILE, sep = "\t", header = TRUE, data.table = FALSE, check.names = FALSE, fill = TRUE)
if ("Gene" %in% colnames(lung_cancer)) {
  genes_bg <- toupper(lung_cancer$Gene)
} else {
  genes_bg <- toupper(lung_cancer[[1]])
  if (!is.character(lung_cancer[[1]])) stop("lung_cancer 表达矩阵首列不是字符型基因符号；请把符号放在第一列或命名为 'Gene'。")
}
genes_bg  <- unique(na.omit(genes_bg))
bg_map    <- bitr(genes_bg, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
bg_entrez <- unique(bg_map$ENTREZID)

## ================= Hallmark & ImmPort 的 TERM2GENE =================
stopifnot(file.exists(H_GMT))
hallmark <- read_gmt_df(H_GMT) |>
  dplyr::mutate(term = tolower(gsub("^hallmark_", "", term)),
                gene = toupper(gene)) |>
  dplyr::distinct(term, gene) |>
  dplyr::filter(gene %in% genes_bg)

stopifnot(file.exists(IMM_CSV))
imm_raw <- fread(IMM_CSV, data.table = FALSE, check.names = FALSE)
if (!all(c("Symbol","Category") %in% names(imm_raw))) {
  stop("Geneappend3.csv 必须包含列：Symbol 与 Category。")
}
immport <- imm_raw |>
  dplyr::transmute(term = tolower(Category), gene = toupper(Symbol)) |>
  dplyr::distinct() |>
  dplyr::filter(gene %in% genes_bg)

## ================= 代谢基因 TERM2GENE =================
stopifnot(file.exists(MET_GENE))
met_raw <- fread(MET_GENE, header = FALSE, data.table = FALSE)
if (ncol(met_raw) < 2) {
  stop("metabolic_gene.txt 至少需要两列：Gene 和 Category。")
}
colnames(met_raw)[1:2] <- c("Symbol", "Category")

metabolic <- met_raw |>
  dplyr::transmute(term = Category, gene = toupper(Symbol)) |>
  dplyr::distinct() |>
  dplyr::filter(gene %in% genes_bg)

if (!nrow(metabolic)) {
  warning("代谢基因集与背景基因没有交集，请检查 metabolic_gene.txt 与表达矩阵。")
}

## ================= 主流程 =================
edges_circos <- list()   # Hallmark + ImmPort
edges_meta   <- list()   # Metabolic
summary_rows <- list()

cell_dirs <- list.dirs(DISC, full.names = TRUE, recursive = FALSE)
if (!length(cell_dirs)) stop("DiscoveryOutput 下未发现子目录。")

for (cell_dir in cell_dirs) {
  gi_files <- list.files(cell_dir, pattern = "_gene_info\\.csv$", full.names = TRUE)
  if (!length(gi_files)) next
  gi_file   <- gi_files[1]
  cell_name <- basename(cell_dir)
  
  gi <- fread(gi_file, header = TRUE, data.table = FALSE, check.names = FALSE, fill = TRUE)
  if (!all(c("Gene","State") %in% colnames(gi))) {
    stop(paste0("文件缺少 Gene 或 State 列：", gi_file))
  }
  gi$Gene <- toupper(gi$Gene)
  gi <- gi |>
    dplyr::filter(!is.na(Gene) & Gene!="" & !is.na(State) & State!="")
  
  states <- unique(gi$State)
  message(">>> ", cell_name, " 状态：", paste(states, collapse=", "))
  
  for (st in states) {
    marker_vec       <- unique(na.omit(gi$Gene[gi$State == st]))
    if (!length(marker_vec)) next
    marker_in_bg_vec <- intersect(marker_vec, genes_bg)
    if (!length(marker_in_bg_vec)) next
    
    # 每个状态重新初始化各类结果 df
    go_df <- h_df <- i_df <- m_df <- data.frame()
    
    ## ---------- 1) GO:BP 富集（P<0.01 & FDR<0.05；基因集 15–500） ----------
    eg   <- bitr(marker_in_bg_vec, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
    eg   <- eg[!is.na(eg$ENTREZID), ]
    ego  <- enrichGO(
      gene          = unique(eg$ENTREZID),
      OrgDb         = org.Hs.eg.db,
      keyType       = "ENTREZID",
      ont           = "BP",
      universe      = bg_entrez,
      pvalueCutoff  = 0.01,
      pAdjustMethod = "BH",
      qvalueCutoff  = 0.05,
      minGSSize     = 15,
      maxGSSize     = 500,
      readable      = TRUE
    )
    go_df <- as.data.frame(ego)
    if (nrow(go_df) > 0) {
      go_df <- go_df |>
        dplyr::mutate(CellType = cell_name, State = st) |>
        dplyr::relocate(CellType, State, .before = 1)
      fwrite(go_df, file.path(DIR_GO_TAB, sprintf("%s_%s_GO.tsv", cell_name, st)),
             sep = "\t", quote = FALSE)
      # GO Top10 柱图
      plot_go_top10(go_df, cell_name, st, DIR_GO_PLOT)
    }
    
    ## ---------- 2) Hallmark 超几何（FDR<0.05；写全量，显著用于 Circos） ----------
    eh  <- enricher(marker_in_bg_vec,
                    TERM2GENE = hallmark,
                    universe  = genes_bg,
                    pAdjustMethod = "BH",
                    pvalueCutoff  = 1,
                    minGSSize = 1, maxGSSize = 5000)
    h_df <- as.data.frame(eh)
    if (nrow(h_df) > 0) {
      h_df <- h_df |>
        dplyr::mutate(CellType = cell_name, State = st) |>
        dplyr::relocate(CellType, State, .before = 1)
      h_df$Description <- tolower(h_df$Description)
      fwrite(h_df, file.path(DIR_H_TAB, sprintf("%s_%s_Hallmark.tsv", cell_name, st)),
             sep = "\t", quote = FALSE)
      
      h_sig <- h_df |> dplyr::filter(p.adjust < 0.05)
      if (nrow(h_sig) > 0) {
        edges_circos[[length(edges_circos)+1]] <-
          h_sig |> dplyr::transmute(CellType = cell_name,
                                    State    = st,
                                    Pathway  = Description,
                                    Source   = "Hallmark",
                                    Overlap  = as.integer(Count),
                                    pval     = pvalue,
                                    padj     = p.adjust,
                                    Genes    = gsub("/", ",", geneID))
      }
    }
    
    ## ---------- 3) ImmPort 超几何（FDR<0.05；写全量，显著用于 Circos） ----------
    ei  <- enricher(marker_in_bg_vec,
                    TERM2GENE = immport,
                    universe  = genes_bg,
                    pAdjustMethod = "BH",
                    pvalueCutoff  = 1,
                    minGSSize = 1, maxGSSize = 5000)
    i_df <- as.data.frame(ei)
    if (nrow(i_df) > 0) {
      i_df <- i_df |>
        dplyr::mutate(CellType = cell_name, State = st) |>
        dplyr::relocate(CellType, State, .before = 1)
      i_df$Description <- tolower(i_df$Description)
      fwrite(i_df, file.path(DIR_I_TAB, sprintf("%s_%s_ImmPort.tsv", cell_name, st)),
             sep = "\t", quote = FALSE)
      
      i_sig <- i_df |> dplyr::filter(p.adjust < 0.05)
      if (nrow(i_sig) > 0) {
        edges_circos[[length(edges_circos)+1]] <-
          i_sig |> dplyr::transmute(CellType = cell_name,
                                    State    = st,
                                    Pathway  = Description,
                                    Source   = "ImmPort",
                                    Overlap  = as.integer(Count),
                                    pval     = pvalue,
                                    padj     = p.adjust,
                                    Genes    = gsub("/", ",", geneID))
      }
    }
    
    ## ---------- 4) Metabolic 超几何（FDR<0.05；写全量，显著用于 Metabolic Circos） ----------
    if (nrow(metabolic) > 0) {
      em <- enricher(marker_in_bg_vec,
                     TERM2GENE   = metabolic,
                     universe    = genes_bg,
                     pAdjustMethod = "BH",
                     pvalueCutoff  = 1,
                     minGSSize   = 1, maxGSSize = 5000)
      m_df <- as.data.frame(em)
      if (nrow(m_df) > 0) {
        m_df <- m_df |>
          dplyr::mutate(CellType = cell_name, State = st) |>
          dplyr::relocate(CellType, State, .before = 1)
        fwrite(m_df, file.path(DIR_M_TAB, sprintf("%s_%s_Metabolic.tsv", cell_name, st)),
               sep = "\t", quote = FALSE)
        
        # 代谢 Top10 柱图（可注释掉）
        plot_met_top10(m_df, cell_name, st, DIR_M_PLOT)
        
        m_sig <- m_df |> dplyr::filter(p.adjust < 0.05)
        if (nrow(m_sig) > 0) {
          edges_meta[[length(edges_meta)+1]] <-
            m_sig |> dplyr::transmute(CellType = cell_name,
                                      State    = st,
                                      Pathway  = Description,
                                      Source   = "Metabolic",
                                      Overlap  = as.integer(Count),
                                      pval     = pvalue,
                                      padj     = p.adjust,
                                      Genes    = gsub("/", ",", geneID))
        }
      }
    }
    
    ## ---------- 5) 汇总统计行（每个状态 1 行） ----------
    eg_tmp        <- bitr(marker_in_bg_vec, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
    mapped_entrez <- length(unique(eg_tmp$ENTREZID))
    universe_size <- length(genes_bg)
    
    go_sum <- summarize_enrich(go_df)
    h_sum  <- summarize_enrich(h_df)
    i_sum  <- summarize_enrich(i_df)
    m_sum  <- summarize_enrich(m_df)
    
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      CellType            = cell_name,
      State               = st,
      Markers_total       = length(marker_vec),
      Markers_in_universe = length(marker_in_bg_vec),
      Mapped_ENTREZ       = mapped_entrez,
      Universe_size       = universe_size,
      GO_sig_n            = go_sum$n_sig,
      GO_min_p            = go_sum$min_p,
      GO_min_FDR          = go_sum$min_fdr,
      Hallmark_sig_n      = h_sum$n_sig,
      Hallmark_min_p      = h_sum$min_p,
      Hallmark_min_FDR    = h_sum$min_fdr,
      ImmPort_sig_n       = i_sum$n_sig,
      ImmPort_min_p       = i_sum$min_p,
      ImmPort_min_FDR     = i_sum$min_fdr,
      Metabolic_sig_n     = m_sum$n_sig,
      Metabolic_min_p     = m_sum$min_p,
      Metabolic_min_FDR   = m_sum$min_fdr,
      stringsAsFactors    = FALSE
    )
  }
}

## ================= 汇总连线表（Hallmark/ImmPort 供 Circos） =================
EDGES_TSV <- file.path(OUT, "Edges_for_Circos_Hallmark_ImmPort.tsv")
if (length(edges_circos) > 0) {
  edges_all <- dplyr::bind_rows(edges_circos) |>
    dplyr::arrange(CellType, State, Source, padj, dplyr::desc(Overlap))
  fwrite(edges_all, EDGES_TSV, sep = "\t", quote = FALSE)
}

## ================= Metabolic 连线表（供代谢 Circos） =================
EDGES_MET_TSV <- file.path(OUT, "Edges_for_Circos_Metabolic.tsv")
if (length(edges_meta) > 0) {
  edges_met <- dplyr::bind_rows(edges_meta) |>
    dplyr::arrange(CellType, State, padj, dplyr::desc(Overlap))
  fwrite(edges_met, EDGES_MET_TSV, sep = "\t", quote = FALSE)
}

## ================= 写出汇总 CSV =================
SUMMARY_CSV <- file.path(OUT, "State_enrichment_summary.csv")
if (length(summary_rows)) {
  summary_df <- dplyr::bind_rows(summary_rows) |>
    dplyr::arrange(CellType, State)
  data.table::fwrite(summary_df, SUMMARY_CSV)
  message("已写出汇总：", SUMMARY_CSV)
}

message("Step-1 完成：",
        "\n- GO 表：", DIR_GO_TAB,
        "\n- GO Top10 图：", DIR_GO_PLOT,
        "\n- Hallmark 表：", DIR_H_TAB,
        "\n- ImmPort 表：", DIR_I_TAB,
        "\n- Metabolic 表：", DIR_M_TAB,
        "\n- Metabolic Top10 图：", DIR_M_PLOT,
        "\n- 连线表(Hallmark+ImmPort)：", EDGES_TSV,
        "\n- 连线表(Metabolic)：", EDGES_MET_TSV,
        "\n- 汇总表：", SUMMARY_CSV)
