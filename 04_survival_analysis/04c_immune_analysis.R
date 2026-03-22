##############################################################################
# 04c_immune_analysis.R
# Immune infiltration & immune score analysis for LUAD pyroptosis risk groups
##############################################################################

# ── 0. Libraries ──────────────────────────────────────────────────────────
suppressPackageStartupMessages({
  library(estimate)
  library(GSVA)
  library(ggpubr)
  library(ComplexHeatmap)
  library(pheatmap)
  library(circlize)
  library(RColorBrewer)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
})

set.seed(42)
base_dir <- "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
out_dir  <- file.path(base_dir, "04_survival_analysis")

# ── 1. Load data ──────────────────────────────────────────────────────────
cat("Loading data ...\n")
tpm  <- readRDS(file.path(base_dir, "01_data/processed/LUAD_TPM_matrix.rds"))
surv <- readRDS(file.path(out_dir, "survival_data_with_risk.rds"))

# Keep only tumor samples present in both datasets
common_samples <- intersect(surv$barcode, colnames(tpm))
cat("Common samples:", length(common_samples), "\n")

surv_sub <- surv[surv$barcode %in% common_samples, ]
tpm_sub  <- tpm[, common_samples]

# Build sample→risk mapping
risk_map <- setNames(surv_sub$risk_group, surv_sub$barcode)

# Log2(TPM + 1) for ssGSEA
log2tpm <- log2(tpm_sub + 1)

##############################################################################
# 2. ESTIMATE ANALYSIS
##############################################################################
cat("\n=== ESTIMATE analysis ===\n")

# ESTIMATE requires a GCT‑style text file
estimate_input  <- file.path(out_dir, "estimate_input.gct")
estimate_output <- file.path(out_dir, "estimate_output.gct")

# Write input for ESTIMATE filterCommonGenes
# filterCommonGenes uses read.table(header=TRUE, row.names=1) so we write
# a plain tab-delimited file: first column = gene name (becomes rownames),
# second column = Description, then sample columns.
# Lines starting with # are treated as comments by read.table.
expr_df <- data.frame(Description = rep("na", nrow(tpm_sub)),
                      tpm_sub, check.names = FALSE)
rownames(expr_df) <- rownames(tpm_sub)
write.table(expr_df, file = estimate_input,
            sep = "\t", quote = FALSE, row.names = TRUE, col.names = TRUE)

# Run ESTIMATE
filterCommonGenes(
  input.f  = estimate_input,
  output.f = file.path(out_dir, "estimate_filtered.gct"),
  id       = "GeneSymbol"
)

estimateScore(
  input.ds  = file.path(out_dir, "estimate_filtered.gct"),
  output.ds = estimate_output,
  platform  = "illumina"
)

# Parse output – ESTIMATE output is also GCT (skip first 2 lines)
est_lines <- readLines(estimate_output)
est_data  <- read.delim(textConnection(est_lines[-(1:2)]),
                        header = TRUE, row.names = 1, check.names = FALSE)
est_data  <- est_data[, -1, drop = FALSE]  # drop Description column

# Transpose: samples as rows
est_scores <- as.data.frame(t(est_data))
cat("ESTIMATE score columns:", colnames(est_scores), "\n")

est_scores$sample    <- rownames(est_scores)
est_scores$RiskGroup <- risk_map[est_scores$sample]

# Save
write.csv(est_scores, file.path(out_dir, "ESTIMATE_scores.csv"), row.names = FALSE)

# ── Fig 3a: ESTIMATE box plots ──────────────────────────────────────────
# Identify which columns are the scores (numeric columns minus sample/RiskGroup)
score_cols <- setdiff(colnames(est_scores), c("sample", "RiskGroup"))
cat("Score columns for plotting:", score_cols, "\n")

est_long <- est_scores %>%
  select(sample, RiskGroup, all_of(score_cols)) %>%
  pivot_longer(cols = all_of(score_cols),
               names_to = "ScoreType", values_to = "Score")

# Ensure Score is numeric
est_long$Score <- as.numeric(est_long$Score)

p_estimate <- ggboxplot(est_long, x = "RiskGroup", y = "Score",
                        fill = "RiskGroup", palette = c("#2166AC", "#B2182B"),
                        facet.by = "ScoreType", scales = "free_y",
                        add = "jitter", add.params = list(size = 0.8, alpha = 0.4)) +
  stat_compare_means(method = "wilcox.test", label = "p.format",
                     label.x.npc = "center", size = 4) +
  theme_bw(base_size = 13) +
  theme(legend.position = "bottom",
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold")) +
  labs(x = "Risk Group", y = "Score", fill = "Risk Group",
       title = "ESTIMATE Scores by Pyroptosis Risk Group")

ggsave(file.path(out_dir, "Fig3a_immune_score_boxplot.pdf"),
       p_estimate, width = 8, height = 6)
cat("Saved Fig3a_immune_score_boxplot.pdf\n")

##############################################################################
# 3. ssGSEA IMMUNE CELL INFILTRATION (28 immune cell types)
##############################################################################
cat("\n=== ssGSEA immune cell infiltration ===\n")

# 28 immune cell gene sets (Charoentong et al., 2017)
immune28 <- list(
  "Activated B cell" = c("ADAM28","AFF3","BLK","BTLA","CD19","CD79A","CD79B",
                         "CR2","FCRL5","HVCN1","PAX5","PNOC","STAP1","TCL1A",
                         "FCRL2","P2RX5","SPIB","SWAP70"),
  "Activated CD4 T cell" = c("ANKRD55","BTN3A1","CD40LG","CD6","ICOS","ITK",
                              "LDHB","MAST4","PIM2","STAT4","TXK","ZAP70"),
  "Activated CD8 T cell" = c("CD8A","CD8B","GZMK","IFNG","CCL4","CCL3",
                              "NKG7","PRF1","GZMH","GZMA","CD3D","CD3E"),
  "Activated dendritic cell" = c("BATF3","BTLA","CACNA1E","CCL17","CCL22",
                                 "CCR7","CD1A","CD1B","CD1C","CD1E","CD83",
                                 "FSCN1","LAMP3","SLAMF1","TMEM176A","TMEM176B"),
  "CD56bright natural killer cell" = c("CD244","IL18RAP","IL2RB","KIR2DL3",
                                       "KIR3DL1","KIR3DL2","NCR1","SLAMF7",
                                       "XCL1","XCL2"),
  "CD56dim natural killer cell" = c("CX3CR1","CXCR1","FCGR3A","FCGR3B",
                                    "KIR2DL1","KIR2DL3","KIR2DL4","KIR3DL1",
                                    "KIR3DL2","LILRB1","S1PR5","SH2D1B"),
  "Central memory CD4 T cell" = c("AQP3","CCR7","CD27","CD28","IL7R","MAL",
                                   "SELL","TCF7","TRADD","TRAT1"),
  "Central memory CD8 T cell" = c("ACTN1","C11orf21","CCR7","CD27","CD28",
                                   "SELL","TCF7","IL7R"),
  "Effector memory CD4 T cell" = c("CCL5","CCR2","CD4","CX3CR1","CXCR6",
                                    "GZMA","GZMB","IFNG","NKG7","PRF1",
                                    "TBX21"),
  "Effector memory CD8 T cell" = c("CCL4","CCL5","CXCR6","FCGR3A","FGFBP2",
                                    "GNLY","GZMB","GZMH","IFNG","NKG7",
                                    "PRF1","TBX21","CX3CR1"),
  "Eosinophil" = c("CCR3","CLC","GATA1","GATA2","IL5RA","OLIG1","OLIG2",
                    "PTGDR2","SIGLEC8","SLC29A1"),
  "Gamma delta T cell" = c("TRDV1","TRDV2","TRGV9","TRDC","CD3D","CD3E",
                            "CD3G","NKG7","GZMB","IFNG","KLRK1"),
  "Immature B cell" = c("CD19","CD22","CD24","CD38","CD79A","CD79B","DNTT",
                         "EBF1","IGLL1","MME","PAX5","RAG1","RAG2","VPREB1"),
  "Immature dendritic cell" = c("CD1A","CD1B","CD1C","CD1E","CLEC10A",
                                 "FCER2","IL1R2","IL3RA","NRP1"),
  "MDSC" = c("ARG1","CD33","CD14","CEACAM8","FCGR3A","FCGR3B","FUT4",
             "IL4R","ITGAM","S100A8","S100A9","S100A12"),
  "Macrophage" = c("AIF1","CD14","CD163","CD68","CSF1R","FCGR1A","ITGAM",
                   "MARCO","MRC1","MSR1","SIGLEC1","SPI1","TLR2"),
  "Mast cell" = c("CMA1","CPA3","CTSG","FCER1A","GATA2","HDC","KIT",
                  "MS4A2","TPSAB1","TPSB2"),
  "Monocyte" = c("CD14","CD86","CSF1R","CX3CR1","FCGR1A","FCGR3A","ITGAM",
                 "LYZ","VCAN","S100A8","S100A9","S100A12"),
  "Natural killer cell" = c("GNLY","GZMB","KLRB1","KLRC1","KLRD1","KLRF1",
                             "KLRK1","NCR1","NCR3","NKG7","PRF1","SLAMF7"),
  "Natural killer T cell" = c("CD3D","CD3E","CD3G","KLRB1","KLRD1","KLRK1",
                               "NCR1","NKG7","ZBTB16"),
  "Neutrophil" = c("CEACAM3","CEACAM8","CSF3R","CXCR1","CXCR2","FCGR3B",
                    "FPR1","FPR2","FUT4","ITGAM","S100A12","SELL","SLC11A1"),
  "Plasmacytoid dendritic cell" = c("CLEC4C","IL3RA","IRF7","ITM2C","LILRA4",
                                     "NRP1","PLD4","SERPINF1","TSPAN13"),
  "Regulatory T cell" = c("CTLA4","FOXP3","IL2RA","IKZF2","IKZF4","TNFRSF18",
                           "TNFRSF4","CCR4","TIGIT"),
  "T follicular helper cell" = c("BCL6","BTLA","CD200","CXCR5","ICOS",
                                  "MAF","PDCD1","SH2D1A","TOX","TOX2"),
  "Type 1 T helper cell" = c("CXCR3","IFNG","IL12RB2","IL2","STAT4",
                              "TBX21","TNF"),
  "Type 17 T helper cell" = c("CCR6","IL17A","IL17F","IL22","IL23R",
                                "RORC","STAT3"),
  "Type 2 T helper cell" = c("CCR4","CXCR4","GATA3","IL13","IL4","IL5",
                              "STAT6"),
  "Plasma cell" = c("CD38","CD27","IGHA1","IGHA2","IGHG1","IGHG2","IGHG3",
                     "IGHG4","IGHM","IGKC","IGLC1","IGLC2","MZB1","SDC1",
                     "TNFRSF17","XBP1")
)

# Run ssGSEA via GSVA
cat("Running ssGSEA (this may take a few minutes) ...\n")

# Prepare expression matrix (gene-symbol rownames, numeric matrix)
expr_mat <- as.matrix(log2tpm)

# GSVA >= 2.0 uses new param-based API; handle both old and new
tryCatch({
  # New API (GSVA >= 2.0)
  ssgsea_param <- ssgseaParam(exprData = expr_mat, geneSets = immune28,
                              minSize = 1, normalize = TRUE)
  ssgsea_res   <- gsva(ssgsea_param)
}, error = function(e) {
  # Fall back to old API
  ssgsea_res <<- gsva(expr = expr_mat, gset.idx.list = immune28,
                      method = "ssgsea", min.sz = 1, ssgsea.norm = TRUE,
                      verbose = FALSE)
})

cat("ssGSEA result dim:", dim(ssgsea_res), "\n")

# Align to risk map
ssgsea_res <- ssgsea_res[, names(risk_map)]

# Save
write.csv(as.data.frame(ssgsea_res),
          file.path(out_dir, "ssGSEA_immune_scores.csv"))

# ── Fig 3b: Heatmap ─────────────────────────────────────────────────────
cat("Generating heatmap ...\n")

# Annotation
anno_df <- data.frame(RiskGroup = risk_map[colnames(ssgsea_res)],
                      row.names = colnames(ssgsea_res))
anno_colors <- list(RiskGroup = c("High Risk" = "#B2182B", "Low Risk" = "#2166AC"))

# Order samples by risk group
sample_order <- order(anno_df$RiskGroup)
ssgsea_ordered <- ssgsea_res[, sample_order]
anno_ordered   <- anno_df[sample_order, , drop = FALSE]

# Scale rows for visualisation
ssgsea_scaled <- t(scale(t(ssgsea_ordered)))

# Use ComplexHeatmap
ha <- HeatmapAnnotation(
  `Risk Group` = anno_ordered$RiskGroup,
  col = list(`Risk Group` = c("High Risk" = "#B2182B", "Low Risk" = "#2166AC")),
  show_legend = TRUE
)

col_fun <- colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B"))

pdf(file.path(out_dir, "Fig3b_immune_infiltration_heatmap.pdf"), width = 12, height = 8)
ht <- Heatmap(ssgsea_scaled,
              name = "ssGSEA\nz-score",
              col = col_fun,
              top_annotation = ha,
              show_column_names = FALSE,
              row_names_gp = gpar(fontsize = 8),
              cluster_columns = FALSE,
              cluster_rows = TRUE,
              column_split = anno_ordered$RiskGroup,
              column_title_gp = gpar(fontsize = 12, fontface = "bold"),
              heatmap_legend_param = list(
                title_gp = gpar(fontsize = 10),
                labels_gp = gpar(fontsize = 8)
              ))
draw(ht)
dev.off()
cat("Saved Fig3b_immune_infiltration_heatmap.pdf\n")

# ── Fig 3c: Grouped box plots per immune cell type ─────────────────────
cat("Generating immune cell box plots ...\n")

ssgsea_long <- as.data.frame(t(ssgsea_res)) %>%
  rownames_to_column("sample") %>%
  mutate(RiskGroup = risk_map[sample]) %>%
  pivot_longer(cols = -c(sample, RiskGroup),
               names_to = "CellType", values_to = "Score")

# Calculate p-values for ordering
pvals <- ssgsea_long %>%
  group_by(CellType) %>%
  summarise(pval = wilcox.test(Score ~ RiskGroup)$p.value, .groups = "drop") %>%
  arrange(pval)

ssgsea_long$CellType <- factor(ssgsea_long$CellType, levels = pvals$CellType)

p_cells <- ggboxplot(ssgsea_long, x = "CellType", y = "Score",
                     fill = "RiskGroup",
                     palette = c("#B2182B", "#2166AC"),
                     outlier.shape = NA,
                     add = "jitter",
                     add.params = list(size = 0.3, alpha = 0.2)) +
  stat_compare_means(aes(group = RiskGroup), method = "wilcox.test",
                     label = "p.signif", size = 3, vjust = 0.5) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        legend.position = "top") +
  labs(x = NULL, y = "ssGSEA Enrichment Score", fill = "Risk Group",
       title = "Immune Cell Infiltration by Pyroptosis Risk Group")

ggsave(file.path(out_dir, "Fig3c_immune_cell_boxplot.pdf"),
       p_cells, width = 14, height = 8)
cat("Saved Fig3c_immune_cell_boxplot.pdf\n")

# ── Save cell-type comparison statistics ─────────────────────────────────
stats_df <- ssgsea_long %>%
  group_by(CellType) %>%
  summarise(
    High_median = median(Score[RiskGroup == "High Risk"]),
    Low_median  = median(Score[RiskGroup == "Low Risk"]),
    pval        = wilcox.test(Score ~ RiskGroup)$p.value,
    .groups     = "drop"
  ) %>%
  mutate(padj = p.adjust(pval, method = "BH"),
         direction = ifelse(High_median > Low_median, "Up in High Risk",
                            "Up in Low Risk")) %>%
  arrange(pval)

write.csv(stats_df, file.path(out_dir, "immune_cell_comparison_stats.csv"),
          row.names = FALSE)

##############################################################################
# 4. Immunophenoscore (IPS) — simplified proxy
##############################################################################
cat("\n=== Immunophenoscore (simplified) ===\n")

# IPS markers
ips_genes <- list(
  MHC = c("HLA-A","HLA-B","HLA-C","HLA-DPA1","HLA-DPB1","HLA-DQA1",
          "HLA-DQB1","HLA-DRA","HLA-DRB1","B2M","TAP1","TAP2"),
  EC  = c("CD8A","CD8B","GZMA","GZMB","GZMH","GZMK","PRF1","IFNG",
          "TNF","EOMES","TBX21"),
  SC  = c("CD274","CTLA4","HAVCR2","LAG3","PDCD1","PDCD1LG2","TIGIT",
          "VTCN1","IDO1"),
  CP  = c("CD27","CD40","CD70","CD80","CD86","ICOS","ICOSLG","TNFRSF4",
          "TNFRSF9","TNFRSF14","TNFRSF18","TNFSF4","TNFSF9")
)

# For each category, compute mean z-score across available genes
calc_ips_component <- function(genes, mat) {
  # Match gene names (handle HLA with dash)
  available <- genes[genes %in% rownames(mat)]
  if (length(available) == 0) {
    # Try replacing dash with dot
    genes_dot <- gsub("-", ".", genes)
    available <- genes_dot[genes_dot %in% rownames(mat)]
  }
  if (length(available) == 0) return(rep(NA, ncol(mat)))
  sub_mat <- mat[available, , drop = FALSE]
  # z-score each gene across samples, then average
  z_mat <- t(scale(t(sub_mat)))
  colMeans(z_mat, na.rm = TRUE)
}

ips_components <- sapply(ips_genes, calc_ips_component, mat = expr_mat)
ips_df <- as.data.frame(ips_components)
ips_df$sample <- colnames(expr_mat)

# Align to risk samples
ips_df <- ips_df[ips_df$sample %in% names(risk_map), ]
ips_df$RiskGroup <- risk_map[ips_df$sample]

# Simple IPS = MHC + EC + CP - SC  (higher = more immunogenic)
ips_df$IPS <- ips_df$MHC + ips_df$EC + ips_df$CP - ips_df$SC

write.csv(ips_df, file.path(out_dir, "immunophenoscore.csv"), row.names = FALSE)

# Quick box plot of IPS
p_ips <- ggboxplot(ips_df, x = "RiskGroup", y = "IPS",
                   fill = "RiskGroup", palette = c("#2166AC", "#B2182B"),
                   add = "jitter", add.params = list(size = 0.8, alpha = 0.4)) +
  stat_compare_means(method = "wilcox.test", label = "p.format", size = 4) +
  theme_bw(base_size = 13) +
  labs(x = "Risk Group", y = "Immunophenoscore (IPS)",
       title = "Immunophenoscore by Pyroptosis Risk Group",
       fill = "Risk Group")

ggsave(file.path(out_dir, "Fig3d_immunophenoscore.pdf"),
       p_ips, width = 6, height = 5)
cat("Saved Fig3d_immunophenoscore.pdf\n")

##############################################################################
# 5. Summary
##############################################################################
cat("\n========== ANALYSIS COMPLETE ==========\n")
cat("Output files:\n")
cat("  - ESTIMATE_scores.csv\n")
cat("  - ssGSEA_immune_scores.csv\n")
cat("  - immune_cell_comparison_stats.csv\n")
cat("  - immunophenoscore.csv\n")
cat("  - Fig3a_immune_score_boxplot.pdf\n")
cat("  - Fig3b_immune_infiltration_heatmap.pdf\n")
cat("  - Fig3c_immune_cell_boxplot.pdf\n")
cat("  - Fig3d_immunophenoscore.pdf\n")

# Print key findings
cat("\n--- Key Findings ---\n")
cat("Significant immune cell differences (padj < 0.05):\n")
sig <- stats_df[stats_df$padj < 0.05, ]
if (nrow(sig) > 0) {
  for (i in seq_len(nrow(sig))) {
    cat(sprintf("  %s: p.adj = %.4e (%s)\n",
                sig$CellType[i], sig$padj[i], sig$direction[i]))
  }
} else {
  cat("  None at padj < 0.05\n")
}

cat("\nIPS comparison (Wilcoxon):\n")
ips_test <- wilcox.test(IPS ~ RiskGroup, data = ips_df)
cat(sprintf("  p-value = %.4e\n", ips_test$p.value))
cat(sprintf("  High Risk median IPS = %.3f\n", median(ips_df$IPS[ips_df$RiskGroup == "High Risk"])))
cat(sprintf("  Low Risk median IPS  = %.3f\n", median(ips_df$IPS[ips_df$RiskGroup == "Low Risk"])))
