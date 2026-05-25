#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(ggplot2)
  library(ggrepel)
})

set.seed(20251112)

## ---------- GSEA ES 图参数（新增） ----------
TOP_ES_N    <- 5L          # 每个状态最多画几条 pathway 的 ES 曲线
FDR_ES_CUT  <- 0.05        # 先在这个 FDR 阈值下挑显著 pathway
ES_COLORS   <- c(
  "#00BFC4", "#F8766D", "#7CAE00", "#C77CFF", "#FF61C3",
  "#619CFF", "#00BA38", "#F564E3", "#00A9FF", "#FFB000"
)

## ================= 路径（按你的目录） =================
ROOT        <- "C:/Users/JY/Desktop/LC_eco/Functional"
DISC        <- file.path(ROOT, "data/DiscoveryOutput")   # 每个细胞类型子目录，含 state_assignment.csv
EXP_FILE    <- file.path(ROOT, "data/lung_cancer_gpl570_combat_intersect_for_EcoTyper.txt")  # 基因×样本
H_GMT       <- file.path(ROOT, "Pathway/h.all.v7.5.1.symbols.gmt")  # Hallmark gmt
IMM_FILE    <- file.path(ROOT, "Pathway/Geneappend3.csv")           # ImmPort-like 免疫通路定义

## ================= metabolic 定义文件（新增） =================
MET_DIR     <- file.path(ROOT, "Pathway/metabolic_gene")
MET_FILE    <- file.path(MET_DIR, "metabolic_gene.txt")    # 第一列 gene, 第二列 category

## ================= 输出目录 =================
OUT               <- file.path(ROOT, "Step2_GSEA")
DIR_DIFF          <- file.path(OUT, "diff_stats")              # 每状态差异统计
DIR_RANK          <- file.path(OUT, "rank_lists")              # 排序向量
DIR_GSEA_TAB      <- file.path(OUT, "gsea_results")            # Hallmark GSEA结果
DIR_GSEA_TAB_IMM  <- file.path(OUT, "gsea_results_ImmPort")    # ImmPort GSEA结果
DIR_GSEA_TAB_MET  <- file.path(OUT, "gsea_results_Metabolic")  # Metabolic GSEA结果 (新增)
DIR_PLOT_SCAT     <- file.path(OUT, "plots_scatter")           # Hallmark NES散点图
DIR_PLOT_SCAT_IMM <- file.path(OUT, "plots_scatter_ImmPort")   # ImmPort NES散点图
DIR_PLOT_SCAT_MET <- file.path(OUT, "plots_scatter_Metabolic") # Metabolic NES散点图 (新增)
DIR_PLOT_ES       <- file.path(OUT, "plots_top_ES")            # Hallmark ES轨迹图
DIR_PLOT_ES_IMM   <- file.path(OUT, "plots_top_ES_ImmPort")    # ImmPort ES轨迹图
DIR_PLOT_ES_MET   <- file.path(OUT, "plots_top_ES_Metabolic")  # Metabolic ES轨迹图 (新增)

dir.create(OUT,              showWarnings = FALSE, recursive = TRUE)
dir.create(DIR_DIFF,         showWarnings = FALSE)
dir.create(DIR_RANK,         showWarnings = FALSE)
dir.create(DIR_GSEA_TAB,     showWarnings = FALSE)
dir.create(DIR_GSEA_TAB_IMM, showWarnings = FALSE)
dir.create(DIR_GSEA_TAB_MET, showWarnings = FALSE)
dir.create(DIR_PLOT_SCAT,    showWarnings = FALSE)
dir.create(DIR_PLOT_SCAT_IMM,showWarnings = FALSE)
dir.create(DIR_PLOT_SCAT_MET,showWarnings = FALSE)
dir.create(DIR_PLOT_ES,      showWarnings = FALSE)
dir.create(DIR_PLOT_ES_IMM,  showWarnings = FALSE)
dir.create(DIR_PLOT_ES_MET,  showWarnings = FALSE)

## ================= 小工具 =================
std_id <- function(x) toupper(gsub("[._]", "-", x))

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

## ================= 读表达矩阵（基因×样本） =================
stopifnot(file.exists(EXP_FILE))
expr <- fread(
  EXP_FILE, sep = "\t", header = TRUE,
  data.table = FALSE, check.names = FALSE, fill = TRUE
)
# 基因列名：优先识别 "Gene"
if ("Gene" %in% colnames(expr)) {
  gene_sym <- toupper(expr$Gene)
  expr <- expr[, setdiff(colnames(expr), "Gene"), drop = FALSE]
} else {
  gene_sym <- toupper(expr[[1]])
  expr <- expr[, -1, drop = FALSE]
}
# 标准化样本名
colnames(expr) <- std_id(colnames(expr))
# 去重基因：如有重复取第一个
dup_idx <- duplicated(gene_sym)
if (any(dup_idx)) {
  expr     <- expr[!dup_idx, , drop = FALSE]
  gene_sym <- gene_sym[!dup_idx]
}
rownames(expr) <- gene_sym

## ================= 读 Hallmark gmt（作 GSEA 的 TERM2GENE） =================
stopifnot(file.exists(H_GMT))
hallmark <- read_gmt_df(H_GMT) |>
  dplyr::mutate(term = tolower(gsub("^hallmark_", "", term))) |>
  dplyr::distinct(term, gene)

## ================= 读 ImmPort-like 免疫通路（Geneappend3.csv → TERM2GENE） =================
imm_term2gene <- NULL
if (file.exists(IMM_FILE)) {
  imm_df <- fread(IMM_FILE, sep = ",", header = TRUE,
                  data.table = FALSE, check.names = FALSE)
  if (!all(c("Symbol", "Category") %in% colnames(imm_df))) {
    warning("Geneappend3.csv 中缺少 Symbol / Category 列，ImmPort GSEA 将被跳过。")
  } else {
    imm_term2gene <- imm_df |>
      dplyr::filter(
        !is.na(Symbol), Symbol != "",
        !is.na(Category), Category != ""
      ) |>
      dplyr::transmute(
        term = Category,                      # 通路名
        gene = toupper(Symbol)                # 基因 symbol
      ) |>
      dplyr::distinct(term, gene)
  }
} else {
  warning("未找到 ImmPort 定义文件：", IMM_FILE, "，ImmPort GSEA 将被跳过。")
}

## ================= 读 Metabolic term2gene（新增） =================
met_term2gene <- NULL
if (file.exists(MET_FILE)) {
  met_raw <- fread(MET_FILE, header = FALSE, data.table = FALSE, fill = TRUE)
  if (ncol(met_raw) >= 2) {
    # 第一列 gene, 第二列 category，允许无 header
    colnames(met_raw)[1:2] <- c("Symbol", "Category")
    met_term2gene <- met_raw |>
      dplyr::filter(!is.na(Symbol), Symbol != "", !is.na(Category), Category != "") |>
      dplyr::transmute(term = Category, gene = toupper(Symbol)) |>
      dplyr::distinct(term, gene)
    if (nrow(met_term2gene) == 0) {
      warning("读取 metabolic_gene.txt 后没有有效 term–gene 对。")
    }
  } else {
    warning("metabolic_gene.txt 至少需要两列：Gene 和 Category，文件格式不符合预期。")
  }
} else {
  warning("未找到代谢定义文件：", MET_FILE, "，Metabolic GSEA 将被跳过。")
}

## ================= 主流程：逐细胞类型 / 状态 =================
cell_dirs <- list.dirs(DISC, full.names = TRUE, recursive = FALSE)
if (!length(cell_dirs)) stop("DiscoveryOutput 下未发现子目录。")

for (cd in cell_dirs) {
  sa_csv <- file.path(cd, "state_assignment.csv")
  if (!file.exists(sa_csv)) next
  cell_name <- basename(cd)
  
  # 读状态分配：ID, State（只用前两列）
  sa <- fread(sa_csv, data.table = FALSE, check.names = FALSE)
  if (!all(c("ID", "State") %in% colnames(sa))) {
    stop("state_assignment.csv 缺少 ID/State：", sa_csv)
  }
  sa$ID    <- std_id(sa$ID)
  sa$State <- as.character(sa$State)
  
  states <- unique(sa$State)
  message(">>> ", cell_name, " 状态：", paste(states, collapse = ", "))
  
  for (st in states) {
    # 组1：当前状态；组2：其它状态（剔除NA与“未分配”）
    g1 <- sa$ID[sa$State == st]
    g2 <- sa$ID[sa$State != st & !is.na(sa$State)]
    
    g1 <- intersect(g1, colnames(expr))
    g2 <- intersect(g2, colnames(expr))
    
    if (length(g1) < 3 || length(g2) < 3) {
      warning(sprintf("[%s %s] 组样本过少：g1=%d, g2=%d，跳过。",
                      cell_name, st, length(g1), length(g2)))
      next
    }
    
    X1 <- as.matrix(expr[, g1, drop = FALSE])
    X2 <- as.matrix(expr[, g2, drop = FALSE])
    
    # 逐基因计算：mean1, mean2, p_value（Wilcoxon），logFC
    mean1 <- rowMeans(X1, na.rm = TRUE)
    mean2 <- rowMeans(X2, na.rm = TRUE)
    # 防 0：加极小正数避免除0
    eps <- 1e-9
    logFC <- log2((mean1 + eps) / (mean2 + eps))
    
    # Wilcoxon（两独立样本）
    pval <- apply(expr, 1, function(v) {
      v1 <- as.numeric(v[colnames(expr) %in% g1])
      v2 <- as.numeric(v[colnames(expr) %in% g2])
      if (all(is.finite(v1)) && all(is.finite(v2))) {
        tryCatch(
          wilcox.test(v1, v2)$p.value,
          error = function(e) NA_real_
        )
      } else NA_real_
    })
    
    # 排序分数：-log10(p) * sign(logFC)
    logp  <- -log10(pval)
    score <- logp * sign(logFC)
    
    # 结果表
    diff_tab <- data.frame(
      gene_id    = rownames(expr),
      mean1      = mean1,
      mean2      = mean2,
      p_value    = pval,
      logFC      = logFC,
      rank_score = score,
      cell_type  = cell_name,
      state      = st,
      g1_n       = length(g1),
      g2_n       = length(g2),
      stringsAsFactors = FALSE
    )
    # 写差异表
    fn_diff <- file.path(DIR_DIFF, sprintf("%s_%s_diff.tsv", cell_name, st))
    fwrite(diff_tab, fn_diff, sep = "\t", quote = FALSE)
    
    # 构造 GSEA 排序向量
    geneList <- diff_tab$rank_score
    names(geneList) <- diff_tab$gene_id
    geneList <- geneList[is.finite(geneList)]
    geneList <- sort(geneList, decreasing = TRUE)
    
    if (length(geneList) < 50) {
      warning(sprintf("[%s %s] 有效排序基因过少（%d），跳过 GSEA。",
                      cell_name, st, length(geneList)))
      next
    }
    
    # 保存 rank 列表
    fn_rank <- file.path(DIR_RANK, sprintf("%s_%s_rank.tsv", cell_name, st))
    fwrite(data.frame(gene = names(geneList), score = geneList),
           fn_rank, sep = "\t", quote = FALSE)
    
    ## ================= Hallmark GSEA =================
    gsea_res <- tryCatch({
      GSEA(geneList,
           TERM2GENE     = hallmark,
           minGSSize     = 1,
           maxGSSize     = 1000,
           pvalueCutoff  = 1,
           pAdjustMethod = "BH",
           verbose       = FALSE,
           seed          = TRUE)
    }, error = function(e) {
      warning(sprintf("[%s %s] GSEA 失败：%s", cell_name, st, e$message))
      NULL
    })
    if (is.null(gsea_res) || nrow(as.data.frame(gsea_res)) == 0) {
      warning(sprintf("[%s %s] GSEA 无结果。", cell_name, st))
      next
    }
    
    gdf <- as.data.frame(gsea_res)
    # 写 GSEA 结果表
    fn_gsea <- file.path(DIR_GSEA_TAB, sprintf("%s_%s_GSEA.tsv", cell_name, st))
    fwrite(gdf, fn_gsea, sep = "\t", quote = FALSE)
    
    ## ---------- Hallmark：NES 散点（按 FDR 上色，标注显著项） ----------
    gdf2 <- gdf[, c("ID","Description","NES","p.adjust")]
    gdf2$Description <- tolower(gdf2$Description)
    gdf2$Description <- gsub("_", " ", gdf2$Description)
    gdf2 <- gdf2[order(gdf2$NES, decreasing = FALSE), ]
    gdf2$Rank <- seq_len(nrow(gdf2))
    
    lab_df <- subset(gdf2, p.adjust <= 0.001)
    
    p_hall_scatter <- ggplot(gdf2, aes(x = Rank, y = NES, color = p.adjust)) +
      geom_point(size = 2) +
      scale_color_gradient(low = "#c60971", high = "#dd92bb") +
      theme_bw() + theme(panel.grid = element_blank()) +
      labs(title = sprintf("%s — %s (Hallmark GSEA)", cell_name, st),
           x = "Pathway rank (by NES)", y = "NES", color = "FDR") +
      geom_text_repel(
        data = lab_df, aes(label = Description),
        size = 3, color = "black", max.overlaps = 20
      )
    
    base_sc_hall <- file.path(
      DIR_PLOT_SCAT,
      sprintf("%s_%s_GSEA_scatter", cell_name, st)
    )
    ggsave(paste0(base_sc_hall, ".pdf"),
           p_hall_scatter, width = 12, height = 6)
    ggsave(paste0(base_sc_hall, ".tiff"),
           p_hall_scatter, width = 12, height = 6, dpi = 300)
    
    ## ---------- Hallmark：Top ES 轨迹（Top 5 上调通路，共用一张图） ----------
    sig_up <- gdf[gdf$NES > 0 & gdf$p.adjust <= FDR_ES_CUT, ]
    if (nrow(sig_up) == 0) {
      sig_up <- gdf[order(gdf$NES, decreasing = TRUE), ]
    } else {
      sig_up <- sig_up[order(sig_up$NES, decreasing = TRUE), ]
    }
    top_n    <- min(TOP_ES_N, nrow(sig_up))
    pick_ids <- sig_up$ID[seq_len(top_n)]
    
    if (length(pick_ids) > 0) {
      cols <- ES_COLORS[seq_len(length(pick_ids))]
      
      base_es_hall <- file.path(
        DIR_PLOT_ES,
        sprintf("%s_%s_GSEA_top_ES", cell_name, st)
      )
      
      ## pdf
      pdf(paste0(base_es_hall, ".pdf"), width = 10, height = 7)
      print(
        gseaplot2(
          gsea_res,
          geneSetID   = pick_ids,                 # 多个 pathway 一起画
          base_size   = 14,
          rel_heights = c(0.8, 0.2, 0.6),
          title       = sprintf(
            "%s %s — top %d Hallmark pathways",
            cell_name, st, length(pick_ids)
          ),
          color       = cols
        )
      )
      dev.off()
      
      ## tiff
      tiff(paste0(base_es_hall, ".tiff"),
           width = 10, height = 7, units = "in", res = 300)
      print(
        gseaplot2(
          gsea_res,
          geneSetID   = pick_ids,
          base_size   = 14,
          rel_heights = c(0.8, 0.2, 0.6),
          title       = sprintf(
            "%s %s — top %d Hallmark pathways",
            cell_name, st, length(pick_ids)
          ),
          color       = cols
        )
      )
      dev.off()
    }
    
    ## ================= ImmPort-like 免疫通路 GSEA =================
    if (!is.null(imm_term2gene)) {
      gsea_res_imm <- tryCatch({
        GSEA(geneList,
             TERM2GENE     = imm_term2gene,
             minGSSize     = 1,
             maxGSSize     = 1000,
             pvalueCutoff  = 1,
             pAdjustMethod = "BH",
             verbose       = FALSE,
             seed          = TRUE)
      }, error = function(e) {
        warning(sprintf("[%s %s] ImmPort GSEA 失败：%s",
                        cell_name, st, e$message))
        NULL
      })
      
      if (!is.null(gsea_res_imm) &&
          nrow(as.data.frame(gsea_res_imm)) > 0) {
        
        gdf_imm <- as.data.frame(gsea_res_imm)
        
        # ImmPort GSEA 结果表
        fn_gsea_imm <- file.path(
          DIR_GSEA_TAB_IMM,
          sprintf("%s_%s_GSEA_ImmPort.tsv", cell_name, st)
        )
        fwrite(gdf_imm, fn_gsea_imm, sep = "\t", quote = FALSE)
        
        ## ImmPort：NES 散点（颜色映射 p.adjust）
        gdf_imm2 <- gdf_imm[, c("ID","Description","NES","p.adjust")]
        gdf_imm2$Description <- tolower(gdf_imm2$Description)
        gdf_imm2$Description <- gsub("_", " ", gdf_imm2$Description)
        gdf_imm2 <- gdf_imm2[order(gdf_imm2$NES, decreasing = FALSE), ]
        gdf_imm2$Rank <- seq_len(nrow(gdf_imm2))
        
        lab_imm <- subset(gdf_imm2, p.adjust <= 0.001)
        
        p_imm_scatter <- ggplot(gdf_imm2,
                                aes(x = Rank, y = NES, color = p.adjust)) +
          geom_point(size = 2) +
          scale_color_gradient(low = "#c60971", high = "#dd92bb") +
          theme_bw() + theme(panel.grid = element_blank()) +
          labs(
            title = sprintf("%s — %s (ImmPort immune pathways)", cell_name, st),
            x = "Pathway rank (by NES)",
            y = "NES",
            color = "FDR"
          ) +
          geom_text_repel(
            data = lab_imm, aes(label = Description),
            size = 3, color = "black", max.overlaps = 20
          )
        
        base_sc_imm <- file.path(
          DIR_PLOT_SCAT_IMM,
          sprintf("%s_%s_GSEA_scatter_ImmPort", cell_name, st)
        )
        ggsave(paste0(base_sc_imm, ".pdf"),
               p_imm_scatter, width = 12, height = 6)
        ggsave(paste0(base_sc_imm, ".tiff"),
               p_imm_scatter, width = 12, height = 6, dpi = 300)
        
        ## ImmPort：Top ES 轨迹（Top 5 上调通路，写法）
        sig_up_imm <- gdf_imm[gdf_imm$NES > 0 & gdf_imm$p.adjust <= FDR_ES_CUT, ]
        if (nrow(sig_up_imm) == 0) {
          sig_up_imm <- gdf_imm[order(gdf_imm$NES, decreasing = TRUE), ]
        } else {
          sig_up_imm <- sig_up_imm[order(sig_up_imm$NES, decreasing = TRUE), ]
        }
        
        top_n_imm    <- min(TOP_ES_N, nrow(sig_up_imm))
        pick_ids_imm <- sig_up_imm$ID[seq_len(top_n_imm)]
        
        if (length(pick_ids_imm) > 0) {
          cols_imm <- ES_COLORS[seq_len(length(pick_ids_imm))]
          
          base_es_imm <- file.path(
            DIR_PLOT_ES_IMM,
            sprintf("%s_%s_ImmPort_GSEA_top_ES", cell_name, st)
          )
          
          ## pdf
          pdf(paste0(base_es_imm, ".pdf"), width = 10, height = 7)
          print(
            gseaplot2(
              gsea_res_imm,
              geneSetID   = pick_ids_imm,
              base_size   = 14,
              rel_heights = c(0.8, 0.2, 0.6),
              title       = sprintf(
                "%s %s — top %d immune pathways",
                cell_name, st, length(pick_ids_imm)
              ),
              color       = cols_imm
            )
          )
          dev.off()
          
          ## tiff
          tiff(paste0(base_es_imm, ".tiff"),
               width = 10, height = 7, units = "in", res = 300)
          print(
            gseaplot2(
              gsea_res_imm,
              geneSetID   = pick_ids_imm,
              base_size   = 14,
              rel_heights = c(0.8, 0.2, 0.6),
              title       = sprintf(
                "%s %s — top %d immune pathways",
                cell_name, st, length(pick_ids_imm)
              ),
              color       = cols_imm
            )
          )
          dev.off()
        }
      } else {
        warning(sprintf("[%s %s] ImmPort GSEA 无结果。", cell_name, st))
      }
    } # if imm_term2gene
    
    ## ================= Metabolic GSEA （新增） =================
    if (!is.null(met_term2gene)) {
      gsea_res_met <- tryCatch({
        GSEA(geneList,
             TERM2GENE     = met_term2gene,
             minGSSize     = 1,
             maxGSSize     = 1000,
             pvalueCutoff  = 1,
             pAdjustMethod = "BH",
             verbose       = FALSE,
             seed          = TRUE)
      }, error = function(e) {
        warning(sprintf("[%s %s] Metabolic GSEA 失败：%s",
                        cell_name, st, e$message))
        NULL
      })
      
      if (!is.null(gsea_res_met) && nrow(as.data.frame(gsea_res_met)) > 0) {
        gdf_met <- as.data.frame(gsea_res_met)
        
        # Metabolic GSEA 结果表
        fn_gsea_met <- file.path(
          DIR_GSEA_TAB_MET,
          sprintf("%s_%s_GSEA_Metabolic.tsv", cell_name, st)
        )
        fwrite(gdf_met, fn_gsea_met, sep = "\t", quote = FALSE)
        
        ## Metabolic：NES 散点（颜色映射 p.adjust）
        gdf_met2 <- gdf_met[, c("ID","Description","NES","p.adjust")]
        gdf_met2$Description <- tolower(gdf_met2$Description)
        gdf_met2$Description <- gsub("_", " ", gdf_met2$Description)
        gdf_met2 <- gdf_met2[order(gdf_met2$NES, decreasing = FALSE), ]
        gdf_met2$Rank <- seq_len(nrow(gdf_met2))
        
        lab_met <- subset(gdf_met2, p.adjust <= 0.001)
        
        p_met_scatter <- ggplot(gdf_met2,
                                aes(x = Rank, y = NES, color = p.adjust)) +
          geom_point(size = 2) +
          scale_color_gradient(low = "#c60971", high = "#dd92bb") +
          theme_bw() + theme(panel.grid = element_blank()) +
          labs(
            title = sprintf("%s — %s (Metabolic pathways GSEA)", cell_name, st),
            x = "Pathway rank (by NES)",
            y = "NES",
            color = "FDR"
          ) +
          geom_text_repel(
            data = lab_met, aes(label = Description),
            size = 3, color = "black", max.overlaps = 20
          )
        
        base_sc_met <- file.path(
          DIR_PLOT_SCAT_MET,
          sprintf("%s_%s_GSEA_scatter_Metabolic", cell_name, st)
        )
        ggsave(paste0(base_sc_met, ".pdf"),
               p_met_scatter, width = 12, height = 6)
        ggsave(paste0(base_sc_met, ".tiff"),
               p_met_scatter, width = 12, height = 6, dpi = 300)
        
        ## Metabolic：Top ES 轨迹（Top 5 上调通路）
        sig_up_met <- gdf_met[gdf_met$NES > 0 & gdf_met$p.adjust <= FDR_ES_CUT, ]
        if (nrow(sig_up_met) == 0) {
          sig_up_met <- gdf_met[order(gdf_met$NES, decreasing = TRUE), ]
        } else {
          sig_up_met <- sig_up_met[order(sig_up_met$NES, decreasing = TRUE), ]
        }
        
        top_n_met    <- min(TOP_ES_N, nrow(sig_up_met))
        pick_ids_met <- sig_up_met$ID[seq_len(top_n_met)]
        
        if (length(pick_ids_met) > 0) {
          cols_met <- ES_COLORS[seq_len(length(pick_ids_met))]
          
          base_es_met <- file.path(
            DIR_PLOT_ES_MET,
            sprintf("%s_%s_Metabolic_GSEA_top_ES", cell_name, st)
          )
          
          ## pdf
          pdf(paste0(base_es_met, ".pdf"), width = 10, height = 7)
          print(
            gseaplot2(
              gsea_res_met,
              geneSetID   = pick_ids_met,
              base_size   = 14,
              rel_heights = c(0.8, 0.2, 0.6),
              title       = sprintf(
                "%s %s — top %d Metabolic pathways",
                cell_name, st, length(pick_ids_met)
              ),
              color       = cols_met
            )
          )
          dev.off()
          
          ## tiff
          tiff(paste0(base_es_met, ".tiff"),
               width = 10, height = 7, units = "in", res = 300)
          print(
            gseaplot2(
              gsea_res_met,
              geneSetID   = pick_ids_met,
              base_size   = 14,
              rel_heights = c(0.8, 0.2, 0.6),
              title       = sprintf(
                "%s %s — top %d Metabolic pathways",
                cell_name, st, length(pick_ids_met)
              ),
              color       = cols_met
            )
          )
          dev.off()
        }
      } else {
        warning(sprintf("[%s %s] Metabolic GSEA 无结果。", cell_name, st))
      }
    } # if met_term2gene
    
  } # for st
}   # for cd

message("Step-2 完成：",
        "\n- 差异统计：",        DIR_DIFF,
        "\n- 排序向量：",        DIR_RANK,
        "\n- Hallmark GSEA表：", DIR_GSEA_TAB,
        "\n- ImmPort GSEA表：",  DIR_GSEA_TAB_IMM,
        "\n- Metabolic GSEA表：", DIR_GSEA_TAB_MET,
        "\n- Hallmark NES散点：", DIR_PLOT_SCAT,
        "\n- ImmPort NES散点：",  DIR_PLOT_SCAT_IMM,
        "\n- Metabolic NES散点：", DIR_PLOT_SCAT_MET,
        "\n- Hallmark ES轨迹：",  DIR_PLOT_ES,
        "\n- ImmPort ES轨迹：",   DIR_PLOT_ES_IMM,
        "\n- Metabolic ES轨迹：", DIR_PLOT_ES_MET)
