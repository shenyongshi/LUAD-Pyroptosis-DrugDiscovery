#!/usr/bin/env Rscript
# ============================================================================
# Step 03: 差异表达分析 (LUAD Tumor vs Normal)
# 焦亡基因在肺腺癌中的表达模式
# ============================================================================

library(DESeq2)
library(ggplot2)
library(pheatmap)
library(ComplexHeatmap)
library(dplyr)
library(tibble)
library(RColorBrewer)
library(circlize)

proj_dir <- "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
out_dir  <- file.path(proj_dir, "03_differential_expression")
qc_dir   <- file.path(proj_dir, "QC")

# ============================================================================
# 1. 加载数据
# ============================================================================
cat("=== Loading data ===\n")

tpm_df      <- readRDS(file.path(proj_dir, "01_data", "processed", "LUAD_TPM_matrix.rds"))
counts_df   <- readRDS(file.path(proj_dir, "01_data", "processed", "LUAD_counts_matrix.rds"))
sample_info <- readRDS(file.path(proj_dir, "01_data", "clinical", "LUAD_sample_info.rds"))
pyro_genes  <- readRDS(file.path(proj_dir, "02_pyroptosis_genes", "pyroptosis_101_genes_annotated.rds"))

# 匹配焦亡基因在表达矩阵中的存在情况
available_genes <- pyro_genes$gene_symbol[pyro_genes$gene_symbol %in% rownames(tpm_df)]
missing_genes   <- pyro_genes$gene_symbol[!pyro_genes$gene_symbol %in% rownames(tpm_df)]

cat("Available pyroptosis genes:", length(available_genes), "/", nrow(pyro_genes), "\n")
if (length(missing_genes) > 0) {
  cat("Missing genes:", paste(missing_genes, collapse = ", "), "\n")
}

# ============================================================================
# 2. DESeq2差异表达分析 (全基因组)
# ============================================================================
cat("\n=== Running DESeq2 ===\n")

# 构建样本分组
sample_info$group <- ifelse(
  as.numeric(substr(sample_info$barcode, 14, 15)) < 10,
  "Tumor", "Normal"
)

# 确保counts矩阵列名与sample_info对齐
common_samples <- intersect(colnames(counts_df), sample_info$barcode)
counts_sub <- counts_df[, common_samples]
sample_sub <- sample_info[match(common_samples, sample_info$barcode), ]

cat("Tumor samples for DESeq2:", sum(sample_sub$group == "Tumor"), "\n")
cat("Normal samples for DESeq2:", sum(sample_sub$group == "Normal"), "\n")

# 构建DESeq2对象
dds <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(counts_sub)),
  colData   = data.frame(group = factor(sample_sub$group, levels = c("Normal", "Tumor")),
                         row.names = common_samples),
  design    = ~ group
)

# 过滤低表达基因
keep <- rowSums(counts(dds) >= 10) >= 10
dds  <- dds[keep, ]

# 运行DESeq2
dds <- DESeq(dds)
res <- results(dds, contrast = c("group", "Tumor", "Normal"))
res_df <- as.data.frame(res) %>%
  rownames_to_column("gene") %>%
  arrange(padj)

cat("Total DEGs (padj < 0.05):", sum(res_df$padj < 0.05, na.rm = TRUE), "\n")
cat("  Upregulated:", sum(res_df$padj < 0.05 & res_df$log2FoldChange > 0, na.rm = TRUE), "\n")
cat("  Downregulated:", sum(res_df$padj < 0.05 & res_df$log2FoldChange < 0, na.rm = TRUE), "\n")

# 保存全基因组DEG结果
write.csv(res_df, file.path(out_dir, "DEG_all_genes.csv"), row.names = FALSE)

# ============================================================================
# 3. 焦亡基因差异表达
# ============================================================================
cat("\n=== Pyroptosis gene differential expression ===\n")

pyro_deg <- res_df %>% filter(gene %in% available_genes)
pyro_deg <- pyro_deg %>%
  mutate(
    regulation = case_when(
      padj < 0.05 & log2FoldChange > 0 ~ "Up",
      padj < 0.05 & log2FoldChange < 0 ~ "Down",
      TRUE ~ "NS"
    )
  )

cat("Pyroptosis DEGs:\n")
cat("  Upregulated:", sum(pyro_deg$regulation == "Up"), "\n")
cat("  Downregulated:", sum(pyro_deg$regulation == "Down"), "\n")
cat("  Not significant:", sum(pyro_deg$regulation == "NS"), "\n")

write.csv(pyro_deg, file.path(out_dir, "DEG_pyroptosis_genes.csv"), row.names = FALSE)

# ============================================================================
# 4. 可视化: 焦亡基因差异表达热图 (对应原文Fig.2c)
# ============================================================================
cat("\n=== Generating heatmap (Fig.2c equivalent) ===\n")

# TPM矩阵中焦亡基因子集
tpm_pyro <- as.matrix(tpm_df[available_genes, common_samples])

# log2(TPM+1) 转换
tpm_pyro_log <- log2(tpm_pyro + 1)

# Z-score标准化 (行标准化)
tpm_pyro_z <- t(scale(t(tpm_pyro_log)))

# 样本注释
group_colors <- c("Tumor" = "#E74C3C", "Normal" = "#3498DB")
sample_annotation <- data.frame(
  Group = factor(sample_sub$group, levels = c("Tumor", "Normal")),
  row.names = common_samples
)

# 按组排序
order_idx <- order(sample_annotation$Group)
tpm_pyro_z_ordered <- tpm_pyro_z[, order_idx]
sample_annotation_ordered <- data.frame(
  Group = sample_annotation$Group[order_idx],
  row.names = rownames(sample_annotation)[order_idx]
)

# 基因分类注释
gene_cat <- pyro_genes %>% filter(gene_symbol %in% available_genes)
gene_annotation <- data.frame(
  Category = gene_cat$category,
  row.names = gene_cat$gene_symbol
)

# 限制极端值
tpm_pyro_z_ordered[tpm_pyro_z_ordered > 3]  <- 3
tpm_pyro_z_ordered[tpm_pyro_z_ordered < -3] <- -3

# 生成热图
pdf(file.path(out_dir, "Fig2c_pyroptosis_heatmap.pdf"), width = 14, height = 10)

ha_top <- HeatmapAnnotation(
  Group = sample_annotation_ordered$Group,
  col = list(Group = group_colors),
  annotation_name_side = "left"
)

cat_colors <- c(
  "01_Gasdermin_family" = "#E74C3C",
  "02_Caspase_family" = "#F39C12",
  "03_Inflammasome_components" = "#2ECC71",
  "04_Inflammatory_cytokines" = "#3498DB",
  "05_DAMPs_and_Alarmins" = "#E91E63",
  "06_Granzyme_lymphocyte_pyroptosis" = "#9C27B0",
  "07_NFkB_pathway" = "#9B59B6",
  "08_TLR_MyD88_priming" = "#00BCD4",
  "09_Death_receptor_PANoptosis" = "#1ABC9C",
  "10_Positive_regulators" = "#4CAF50",
  "11_Negative_regulators" = "#607D8B",
  "12_Transcription_factors_signaling" = "#FF9800",
  "13_ESCRT_membrane_repair" = "#795548",
  "14_Other_regulators" = "#95A5A6"
)

ha_left <- rowAnnotation(
  Category = gene_annotation[rownames(tpm_pyro_z_ordered), "Category"],
  col = list(Category = cat_colors)
)

ht <- Heatmap(
  tpm_pyro_z_ordered,
  name = "Z-score",
  col = colorRamp2(c(-3, 0, 3), c("#3498DB", "white", "#E74C3C")),
  top_annotation = ha_top,
  left_annotation = ha_left,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 8),
  cluster_columns = FALSE,
  cluster_rows = TRUE,
  column_title = "Pyroptosis Gene Expression in LUAD (Tumor vs Normal)",
  column_title_gp = gpar(fontsize = 14, fontface = "bold")
)
draw(ht)
dev.off()

cat("Heatmap saved: Fig2c_pyroptosis_heatmap.pdf\n")

# ============================================================================
# 5. 可视化: 焦亡基因相关性矩阵 (对应原文Fig.2d)
# ============================================================================
cat("\n=== Generating correlation matrix (Fig.2d equivalent) ===\n")

# 仅使用肿瘤样本
tumor_samples <- sample_sub$barcode[sample_sub$group == "Tumor"]
tpm_tumor_pyro <- tpm_pyro_log[, tumor_samples]

# 计算Spearman相关性
cor_matrix <- cor(t(tpm_tumor_pyro), method = "spearman")

pdf(file.path(out_dir, "Fig2d_pyroptosis_correlation.pdf"), width = 12, height = 10)

ht_cor <- Heatmap(
  cor_matrix,
  name = "Spearman\nCorrelation",
  col = colorRamp2(c(-1, 0, 1), c("#3498DB", "white", "#E74C3C")),
  row_names_gp = gpar(fontsize = 7),
  column_names_gp = gpar(fontsize = 7),
  column_title = "Pyroptosis Gene Correlation in LUAD Tumors",
  column_title_gp = gpar(fontsize = 12, fontface = "bold"),
  clustering_distance_rows = "euclidean",
  clustering_distance_columns = "euclidean"
)
draw(ht_cor)
dev.off()

cat("Correlation matrix saved: Fig2d_pyroptosis_correlation.pdf\n")

# ============================================================================
# 6. 可视化: 焦亡基因差异表达柱状图
# ============================================================================
cat("\n=== Generating barplot of log2FC ===\n")

pyro_deg_plot <- pyro_deg %>%
  filter(!is.na(log2FoldChange)) %>%
  arrange(log2FoldChange)

pyro_deg_plot$gene <- factor(pyro_deg_plot$gene, levels = pyro_deg_plot$gene)

p_bar <- ggplot(pyro_deg_plot, aes(x = gene, y = log2FoldChange, fill = regulation)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = c("Up" = "#E74C3C", "Down" = "#3498DB", "NS" = "grey60")) +
  coord_flip() +
  theme_minimal() +
  labs(
    title = "Pyroptosis Gene Differential Expression in LUAD",
    x = "Gene",
    y = "log2 Fold Change (Tumor vs Normal)",
    fill = "Regulation"
  ) +
  theme(
    axis.text.y = element_text(size = 8),
    plot.title = element_text(face = "bold", size = 12)
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black")

ggsave(file.path(out_dir, "pyroptosis_DEG_barplot.pdf"), p_bar, width = 8, height = 10)
cat("Barplot saved: pyroptosis_DEG_barplot.pdf\n")

# ============================================================================
# 7. QC Report
# ============================================================================
cat("\n=== Generating QC report ===\n")

qc_report <- list(
  timestamp = Sys.time(),
  step = "03_DEG_analysis",
  total_samples = length(common_samples),
  tumor_samples = sum(sample_sub$group == "Tumor"),
  normal_samples = sum(sample_sub$group == "Normal"),
  total_DEGs_padj005 = sum(res_df$padj < 0.05, na.rm = TRUE),
  total_up = sum(res_df$padj < 0.05 & res_df$log2FoldChange > 0, na.rm = TRUE),
  total_down = sum(res_df$padj < 0.05 & res_df$log2FoldChange < 0, na.rm = TRUE),
  pyroptosis_genes_available = length(available_genes),
  pyroptosis_genes_missing = missing_genes,
  pyroptosis_up = sum(pyro_deg$regulation == "Up"),
  pyroptosis_down = sum(pyro_deg$regulation == "Down"),
  pyroptosis_NS = sum(pyro_deg$regulation == "NS"),
  pyroptosis_DEG_details = pyro_deg %>% select(gene, log2FoldChange, padj, regulation)
)

saveRDS(qc_report, file.path(qc_dir, "QC_03_DEG_analysis.rds"))

# 写入QC文本报告
qc_text <- paste0(
  "========== QC Report: Step 03 DEG Analysis ==========\n",
  "Timestamp: ", qc_report$timestamp, "\n",
  "Total samples: ", qc_report$total_samples, "\n",
  "  Tumor: ", qc_report$tumor_samples, "\n",
  "  Normal: ", qc_report$normal_samples, "\n",
  "\nGenome-wide DEGs (padj < 0.05): ", qc_report$total_DEGs_padj005, "\n",
  "  Upregulated: ", qc_report$total_up, "\n",
  "  Downregulated: ", qc_report$total_down, "\n",
  "\nPyroptosis genes:\n",
  "  Available: ", qc_report$pyroptosis_genes_available, "\n",
  "  Missing: ", paste(qc_report$pyroptosis_genes_missing, collapse = ", "), "\n",
  "  Up in LUAD: ", qc_report$pyroptosis_up, "\n",
  "  Down in LUAD: ", qc_report$pyroptosis_down, "\n",
  "  Not significant: ", qc_report$pyroptosis_NS, "\n",
  "====================================================\n"
)
writeLines(qc_text, file.path(qc_dir, "QC_03_DEG_analysis.txt"))
cat(qc_text)

cat("\n=== Step 03 COMPLETED ===\n")
