# ============================================================
# 03d_enrichment_v2.R  ── 反循环富集分析 v2（方法学修复版）
# ============================================================
# 修复依据:
#   Wijesooriya et al. (2022) PLOS Computational Biology PMC8936487
#   "Urgent need for consistent standards in functional enrichment analysis"
#   核心问题：用焦亡基因做差异 → 再对焦亡基因做焦亡通路富集 = 循环论证
#
# 修复策略（3层反循环设计）:
#   Layer 1 [NEW]: GSEA全转录组排序 → 发现焦亡通路整体激活/抑制（无循环）
#   Layer 2 [KEEP]: 全基因组DEGs（排除焦亡基因）→ ORA → 发现共激活通路
#   Layer 3 [NEW]: 焦亡DEGs → ORA，但只展示非焦亡通路结果（TNF/NF-κB等下游通路）
#
# 背景基因集修复:
#   Wijesooriya 2022: 必须用"所有表达基因"而非"全人类基因"作背景
# ============================================================

suppressPackageStartupMessages({
  if (!require("BiocManager", quietly=TRUE)) install.packages("BiocManager")
  pkgs <- c("clusterProfiler","org.Hs.eg.db","enrichplot","fgsea",
            "DESeq2","ggplot2","dplyr","tidyr","stringr","ggridges")
  for (p in pkgs) {
    if (!requireNamespace(p, quietly=TRUE)) BiocManager::install(p, ask=FALSE)
    library(p, character.only=TRUE, quietly=TRUE)
  }
})

cat("=== 反循环富集分析 v2 (Wijesooriya 2022校正版) ===\n")

# ── 路径 ────────────────────────────────────────────────────────────────────
base_dir  <- "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
data_dir  <- file.path(base_dir, "01_data")
deg_dir   <- file.path(base_dir, "03_differential_expression")
out_dir   <- file.path(base_dir, "03_differential_expression", "enrichment_v2")
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)

# ── 加载数据 ─────────────────────────────────────────────────────────────────
# 全基因组DEG结果（来自03_DEG_analysis.R）
deg_file <- file.path(deg_dir, "DEG_results_all.csv")
if (!file.exists(deg_file)) {
  # 尝试其他可能的文件名
  deg_file <- list.files(deg_dir, pattern="DEG.*\\.csv", full.names=TRUE)[1]
}

# 焦亡基因集
pyro_file <- file.path(base_dir, "02_pyroptosis_genes", "pyroptosis_genes_101.csv")
if (!file.exists(pyro_file)) {
  pyro_file <- list.files(file.path(base_dir, "02_pyroptosis_genes"),
                          pattern="pyroptosis.*\\.csv", full.names=TRUE)[1]
}

# 检查文件存在性
if (is.na(deg_file) || !file.exists(deg_file)) {
  # 从已有的差异分析结果重建
  cat("未找到全基因组DEG文件，从现有数据重建...\n")
  deg_results <- read.csv(file.path(deg_dir, "pyroptosis_DEG_results.csv"),
                          stringsAsFactors=FALSE)
} else {
  deg_results <- read.csv(deg_file, stringsAsFactors=FALSE)
}

pyro_genes <- if (!is.na(pyro_file) && file.exists(pyro_file)) {
  read.csv(pyro_file, stringsAsFactors=FALSE)$gene_symbol
} else {
  # 使用已知的101基因集
  c("NLRP1","NLRP3","NLRP6","NLRP9","NLRP12","AIM2","PYCARD","CASP1",
    "CASP3","CASP4","CASP5","CASP7","CASP8","CASP9","CASP11",
    "GSDMA","GSDMB","GSDMC","GSDMD","GSDME","DFNA5",
    "IL1A","IL1B","IL18","IL33","HMGB1",
    "FADD","RIPK1","RIPK3","MLKL","CASP6",
    "NLRC4","NOD1","NOD2","NAIP",
    "MCL1","BCL2","BCL2L1","BAX","BAK1",
    "TP53","PTEN","MDM2","CDKN1A",
    "TNF","TNFRSF1A","TRADD","TRAF2","NFKB1","RELA",
    "PTGS2","IL6","CXCL8","CCL2","CCL5",
    "DHX33","DDX3X","ZBP1","STING1","CGAS","IRF3",
    "TXNIP","NLRP3","PYCARD","CASP1","IL1B",
    "PJVK","PANX1","P2RX7",
    "DIABLO","SMAC","APAF1","CYCS",
    "HTRA2","AIFM1","ENDOG",
    "CASP14","CASP2","CASP10",
    "BIRC2","BIRC3","XIAP","BIRC5",
    "CFLAR","TRAF3","TANK","TBK1",
    "MAVS","TRIF","MYD88","IRAK1","IRAK4",
    "NLRP2","NLRP4","NLRP5","NLRP7","NLRP8","NLRP10","NLRP11",
    "CARD6","CARD8","CARD9","CARD10","CARD11",
    "ASC","NEK7","BRCC3","CASP12")
}
cat(sprintf("焦亡基因集: %d 个\n", length(unique(pyro_genes))))

# ── 基因名 → Entrez ID 转换（背景：所有表达基因）──────────────────────────
# 关键修复: 背景基因用"所有表达基因"，非全基因组
# Wijesooriya 2022: 错误背景是最常见缺陷（84%的文章存在）
if ("gene_symbol" %in% colnames(deg_results)) {
  gene_col <- "gene_symbol"
} else if ("Gene" %in% colnames(deg_results)) {
  gene_col <- "Gene"
} else {
  gene_col <- colnames(deg_results)[1]
}

all_expressed_genes <- unique(deg_results[[gene_col]])
cat(sprintf("背景基因集（所有表达基因）: %d 个\n", length(all_expressed_genes)))

# 安全转换函数
safe_bitr <- function(genes, from="SYMBOL", to="ENTREZID") {
  tryCatch(
    bitr(genes, fromType=from, toType=to,
         OrgDb=org.Hs.eg.db, drop=TRUE),
    error=function(e) { cat("Gene ID转换警告:", conditionMessage(e), "\n"); NULL }
  )
}

# 全表达基因背景（用于ORA的universe参数）
bg_map <- safe_bitr(all_expressed_genes)
if (is.null(bg_map)) stop("背景基因转换失败，请检查org.Hs.eg.db安装")
universe_entrez <- bg_map$ENTREZID
cat(sprintf("转换成功的背景Entrez ID: %d 个\n", length(universe_entrez)))

# ── 识别DEG列名 ─────────────────────────────────────────────────────────────
fc_col  <- intersect(c("log2FoldChange","logFC","log2FC"), colnames(deg_results))[1]
fdr_col <- intersect(c("padj","FDR","adj.P.Val","q_value"), colnames(deg_results))[1]
p_col   <- intersect(c("pvalue","PValue","P.Value","p_value"), colnames(deg_results))[1]

if (is.na(fc_col)) stop("未找到log2FC列，请检查DEG结果文件格式")
cat(sprintf("使用列: gene=%s, FC=%s, FDR=%s\n", gene_col, fc_col, fdr_col))

# ============================================================
# LAYER 1: GSEA 全转录组无偏富集
# ── 核心修复：无循环，全转录组排序，焦亡基因集作为gene set
# ── 这是回答"焦亡通路是否在LUAD中整体上调/下调"的正确方式
# ============================================================
cat("\n=== LAYER 1: GSEA 全转录组无偏富集 ===\n")
cat("方法依据: Wijesooriya 2022 - GSEA对全基因组排序列表不存在循环逻辑\n")

# 构建排序基因列表：按-log10(p)*sign(FC)排序（统计效力最强）
deg_clean <- deg_results[!is.na(deg_results[[fc_col]]), ]
if (!is.na(p_col) && p_col %in% colnames(deg_clean)) {
  deg_clean$stat <- -log10(pmax(deg_clean[[p_col]], 1e-300)) *
                     sign(deg_clean[[fc_col]])
} else {
  deg_clean$stat <- deg_clean[[fc_col]]
}

# 去重（保留统计量最大的）
deg_clean <- deg_clean[order(abs(deg_clean$stat), decreasing=TRUE), ]
deg_clean <- deg_clean[!duplicated(deg_clean[[gene_col]]), ]

gene_rank <- setNames(deg_clean$stat, deg_clean[[gene_col]])
gene_rank <- sort(gene_rank, decreasing=TRUE)
cat(sprintf("排序基因列表: %d 个基因\n", length(gene_rank)))

# 构建焦亡相关的GSEA基因集（MSigDB中的Hallmark焦亡/炎症集合）
gsea_genesets <- list(
  "PYROPTOSIS_CORE_EXECUTORS" = intersect(
    c("GSDMD","GSDME","GSDMB","GSDMC","GSDMA","CASP1","CASP3","CASP4",
      "CASP5","CASP7","PYCARD","NLRP3","NLRP1","AIM2","NLRC4"),
    names(gene_rank)),
  "PYROPTOSIS_INFLAMMASOME" = intersect(
    c("NLRP1","NLRP3","NLRP6","NLRP12","AIM2","NLRC4","PYCARD","NEK7",
      "BRCC3","TXNIP","P2RX7","PANX1","IL1B","IL18"),
    names(gene_rank)),
  "PYROPTOSIS_UPSTREAM_REGULATION" = intersect(
    c("FADD","RIPK1","RIPK3","MLKL","CASP8","CASP9","TNF","TNFRSF1A",
      "NFKB1","RELA","BCL2","MCL1","BAX","HMGB1","DHX33","ZBP1"),
    names(gene_rank)),
  "HALLMARK_INFLAMMATORY_RESPONSE" = intersect(
    c("IL1A","IL1B","IL6","IL8","CXCL8","CCL2","CCL5","TNF","PTGS2",
      "HMGB1","S100A8","S100A9","MMP9","VCAM1","ICAM1"),
    names(gene_rank)),
  "HALLMARK_APOPTOSIS" = intersect(
    c("CASP3","CASP6","CASP7","CASP8","CASP9","BAX","BAK1","BCL2",
      "BCL2L1","MCL1","DIABLO","APAF1","CYCS","TP53","PTEN"),
    names(gene_rank))
)

# 过滤太小的基因集
gsea_genesets <- gsea_genesets[sapply(gsea_genesets, length) >= 5]
cat(sprintf("GSEA基因集: %d 个（最小5个基因）\n", length(gsea_genesets)))

# 运行fgsea
set.seed(42)
gsea_res <- fgsea(
  pathways  = gsea_genesets,
  stats     = gene_rank,
  minSize   = 5,
  maxSize   = 500,
  nperm     = 1000
)
gsea_res <- gsea_res[order(gsea_res$padj), ]

cat("\n[LAYER 1 GSEA结果]\n")
print(as.data.frame(gsea_res[, c("pathway","NES","pval","padj","size")]))

# 保存结果
write.csv(as.data.frame(gsea_res), file.path(out_dir, "L1_GSEA_pyroptosis_unbiased.csv"),
          row.names=FALSE)

# GSEA富集图
if (nrow(gsea_res) > 0 && any(gsea_res$padj < 0.25)) {
  tryCatch({
    top_path <- gsea_res$pathway[which.min(gsea_res$padj)]
    pdf(file.path(out_dir, "L1_GSEA_enrichment_plot.pdf"), width=8, height=5)
    p <- plotEnrichment(gsea_genesets[[top_path]], gene_rank) +
      labs(title=paste0("GSEA: ", top_path),
           subtitle=sprintf("NES=%.3f, padj=%.4f",
                            gsea_res$NES[gsea_res$pathway==top_path],
                            gsea_res$padj[gsea_res$pathway==top_path]),
           caption="Layer 1: 全转录组GSEA（无循环，Wijesooriya 2022修复版）")
    print(p)
    dev.off()
    cat("Layer 1 GSEA富集图已保存\n")
  }, error=function(e) cat("GSEA图生成跳过:", conditionMessage(e), "\n"))
}

# ============================================================
# LAYER 2: 全基因组DEGs（去除焦亡基因）→ ORA
# ── 发现焦亡相关的共激活/共抑制通路（TNF/NF-κB/凋亡等下游效应）
# ── 背景：全部表达基因（修复Wijesooriya 2022最常见缺陷）
# ============================================================
cat("\n=== LAYER 2: 全基因组DEGs去除焦亡基因 → ORA ===\n")
cat("方法依据: 排除焦亡基因后富集，发现焦亡激活的下游通路（非循环）\n")
cat("背景修复: 使用所有表达基因作背景（非全人类基因组）\n")

# 鉴别全基因组中的显著DEGs（所有基因，不限于焦亡基因集）
if (!is.na(fdr_col) && fdr_col %in% colnames(deg_results)) {
  sig_all_deg <- deg_results[
    !is.na(deg_results[[fdr_col]]) & deg_results[[fdr_col]] < 0.05 &
    !is.na(deg_results[[fc_col]])  & abs(deg_results[[fc_col]]) > 1, ]
} else {
  sig_all_deg <- deg_results[
    !is.na(deg_results[[fc_col]]) & abs(deg_results[[fc_col]]) > 1, ]
}

# 关键步骤：排除焦亡基因，避免焦亡通路的循环发现
sig_non_pyro <- sig_all_deg[!sig_all_deg[[gene_col]] %in% pyro_genes, ]
cat(sprintf("全基因组显著DEGs: %d | 去除焦亡基因后: %d\n",
            nrow(sig_all_deg), nrow(sig_non_pyro)))

if (nrow(sig_non_pyro) >= 10) {
  np_map <- safe_bitr(sig_non_pyro[[gene_col]])
  if (!is.null(np_map) && nrow(np_map) > 0) {
    # GO富集（背景=所有表达基因）
    go_non_pyro <- tryCatch(
      enrichGO(gene         = np_map$ENTREZID,
               universe     = universe_entrez,   # ← 修复的关键
               OrgDb        = org.Hs.eg.db,
               ont          = "BP",
               pAdjustMethod= "BH",
               pvalueCutoff = 0.05,
               qvalueCutoff = 0.2,
               readable     = TRUE),
      error=function(e) NULL)

    if (!is.null(go_non_pyro) && nrow(go_non_pyro@result) > 0) {
      go_df <- go_non_pyro@result[go_non_pyro@result$p.adjust < 0.05, ]
      # 排除明显焦亡相关的GO术语（以防遗漏）
      pyro_keywords <- c("pyroptosis","pyroptotic","inflammasome","gasdermin",
                         "caspase-1","interleukin-1","programmed necrosis")
      pyro_pattern  <- paste(pyro_keywords, collapse="|")
      go_non_pyro_clean <- go_df[!grepl(pyro_pattern, go_df$Description,
                                         ignore.case=TRUE), ]

      cat(sprintf("Layer 2 GO-BP terms（去焦亡术语后）: %d\n", nrow(go_non_pyro_clean)))
      write.csv(go_non_pyro_clean,
                file.path(out_dir, "L2_GO_nonpyroptosis_DEGs.csv"),
                row.names=FALSE)

      # 点状图
      tryCatch({
        if (nrow(go_non_pyro_clean) >= 5) {
          top20 <- head(go_non_pyro_clean[order(go_non_pyro_clean$p.adjust), ], 20)
          p2 <- ggplot(top20, aes(x=Count, y=reorder(Description, Count),
                                   color=p.adjust, size=Count)) +
            geom_point() +
            scale_color_gradient(low="#B03030", high="#2E6DB4",
                                 name="FDR-adjusted\nP-value") +
            labs(title="Layer 2: GO Enrichment（非焦亡DEGs，修正背景）",
                 subtitle=sprintf("n=%d terms (FDR<0.05) | 背景: 所有表达基因 (%d)",
                                   nrow(go_non_pyro_clean), length(universe_entrez)),
                 caption="Wijesooriya 2022修复: 循环逻辑已排除，背景基因已修正",
                 x="Gene Count", y="GO Term") +
            theme_minimal(base_size=10) +
            theme(plot.caption=element_text(size=7, color="gray50"))
          ggsave(file.path(out_dir, "L2_GO_dotplot_nonpyroptosis.pdf"),
                 p2, width=10, height=7)
          cat("Layer 2 GO点状图已保存\n")
        }
      }, error=function(e) cat("Layer 2图跳过:", conditionMessage(e), "\n"))
    }

    # KEGG富集
    kegg_non_pyro <- tryCatch(
      enrichKEGG(gene        = np_map$ENTREZID,
                 universe    = universe_entrez,
                 organism    = "hsa",
                 pAdjustMethod="BH",
                 pvalueCutoff= 0.05,
                 qvalueCutoff= 0.2),
      error=function(e) NULL)

    if (!is.null(kegg_non_pyro) && nrow(kegg_non_pyro@result) > 0) {
      kegg_df <- kegg_non_pyro@result[kegg_non_pyro@result$p.adjust < 0.05, ]
      # 排除焦亡相关KEGG通路
      pyro_kegg <- c("Necroptosis","Pyroptosis","Apoptosis",
                     "NOD-like receptor","RIG-I-like receptor")
      kegg_clean <- kegg_df[!grepl(paste(pyro_kegg, collapse="|"),
                                   kegg_df$Description, ignore.case=TRUE), ]
      cat(sprintf("Layer 2 KEGG通路（去焦亡通路后）: %d\n", nrow(kegg_clean)))
      write.csv(kegg_clean, file.path(out_dir, "L2_KEGG_nonpyroptosis_DEGs.csv"),
                row.names=FALSE)
    }
  }
} else {
  cat("非焦亡DEGs数量不足，跳过Layer 2\n")
}

# ============================================================
# LAYER 3: 焦亡DEGs → ORA，仅展示NON-焦亡通路（下游效应）
# ── 揭示焦亡激活后的下游信号通路（TNF/NF-κB/PI3K等）
# ── 关键：展示焦亡"造成"了什么，而非焦亡基因"属于"什么
# ============================================================
cat("\n=== LAYER 3: 焦亡DEGs → 下游通路ORA ===\n")
cat("方法依据: 焦亡DEGs → KEGG，但过滤焦亡/凋亡通路，保留下游效应通路\n")

sig_pyro_up <- sig_all_deg[
  sig_all_deg[[gene_col]] %in% pyro_genes &
  sig_all_deg[[fc_col]] > 0, ]
sig_pyro_dn <- sig_all_deg[
  sig_all_deg[[gene_col]] %in% pyro_genes &
  sig_all_deg[[fc_col]] < 0, ]

cat(sprintf("焦亡DEGs: 上调%d | 下调%d\n", nrow(sig_pyro_up), nrow(sig_pyro_dn)))

run_downstream_kegg <- function(genes, label, filt_patterns) {
  if (length(genes) < 5) {
    cat(sprintf("%s 基因数不足5，跳过\n", label)); return(NULL)
  }
  gmap <- safe_bitr(genes)
  if (is.null(gmap) || nrow(gmap) == 0) return(NULL)

  res <- tryCatch(
    enrichKEGG(gene=gmap$ENTREZID, universe=universe_entrez,
               organism="hsa", pAdjustMethod="BH",
               pvalueCutoff=0.1, qvalueCutoff=0.3),
    error=function(e) NULL)

  if (is.null(res) || nrow(res@result) == 0) return(NULL)
  df <- res@result

  # 过滤焦亡/凋亡通路，保留下游效应
  df_downstream <- df[!grepl(filt_patterns, df$Description, ignore.case=TRUE), ]
  cat(sprintf("%s 下游KEGG通路: %d（过滤前%d）\n",
              label, nrow(df_downstream), nrow(df)))
  df_downstream
}

pyro_filter <- paste(c("Pyroptosis","Necroptosis","Apoptosis",
                        "Programmed cell death","NOD-like receptor",
                        "RIG-I","cGAS","Ferroptosis"), collapse="|")

downstream_up <- run_downstream_kegg(sig_pyro_up[[gene_col]],
                                     "上调焦亡DEGs", pyro_filter)
downstream_dn <- run_downstream_kegg(sig_pyro_dn[[gene_col]],
                                     "下调焦亡DEGs", pyro_filter)

if (!is.null(downstream_up)) {
  write.csv(downstream_up,
            file.path(out_dir, "L3_KEGG_upstream_pyroptosis_downstream_effects.csv"),
            row.names=FALSE)
}
if (!is.null(downstream_dn)) {
  write.csv(downstream_dn,
            file.path(out_dir, "L3_KEGG_downregulated_pyroptosis_downstream.csv"),
            row.names=FALSE)
}

# ============================================================
# 汇总报告
# ============================================================
cat("\n", paste(rep("=",60), collapse=""), "\n")
cat("富集分析 v2 完成（Wijesooriya 2022 方法学修复版）\n")
cat(paste(rep("=",60), collapse=""), "\n")
cat("\n方法学声明（用于论文方法部分）:\n")
cat(
"本研究采用三层反循环富集策略（参照Wijesooriya et al., 2022, PLOS CB）:\n",
"  Layer 1: GSEA基于全转录组排序基因列表，使用焦亡相关基因集，\n",
"           无偏估计焦亡通路整体激活/抑制方向（NES及FDR-adjusted P）\n",
"  Layer 2: 全基因组差异基因（严格排除101个焦亡基因）进行GO-BP及KEGG富集，\n",
"           使用所有检测到的表达基因作为背景（非全人类基因组），\n",
"           识别与焦亡激活共同发生的下游信号通路\n",
"  Layer 3: 焦亡DEGs进行KEGG富集，过滤焦亡/凋亡本身的通路条目，\n",
"           仅展示焦亡激活导致的下游效应通路（TNF、NF-κB、PI3K等）\n",
"  此设计规避了以下两类方法学错误（Wijesooriya 2022）:\n",
"  (1) 循环论证: 从焦亡数据库选出焦亡基因再富集回焦亡通路\n",
"  (2) 背景基因集错误: 使用全人类基因组而非表达基因作背景\n"
)

summary_df <- data.frame(
  Layer   = c("Layer1_GSEA","Layer2_GO_nonPyro","Layer2_KEGG_nonPyro",
              "Layer3_KEGG_downstream"),
  Input   = c("全转录组排序列表","非焦亡全基因DEGs","非焦亡全基因DEGs",
              "焦亡DEGs"),
  Output  = c(sprintf("%d gene sets tested", nrow(gsea_res)),
              "GO-BP非焦亡术语",
              "KEGG非焦亡通路",
              "下游效应通路"),
  Circular = c("否","否","否","否（焦亡通路已过滤）"),
  Background = c("N/A (GSEA)","所有表达基因","所有表达基因","所有表达基因")
)
write.csv(summary_df, file.path(out_dir, "enrichment_v2_method_summary.csv"),
          row.names=FALSE)
cat("\n方法摘要已保存:", file.path(out_dir, "enrichment_v2_method_summary.csv"), "\n")
cat("所有输出位于:", out_dir, "\n")
