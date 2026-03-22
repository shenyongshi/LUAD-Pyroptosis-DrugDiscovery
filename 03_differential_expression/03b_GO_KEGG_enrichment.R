#!/usr/bin/env Rscript
# =============================================================================
# GO/KEGG Enrichment Analysis for 101 Pyroptosis Genes in LUAD
# =============================================================================

# --- Install packages if needed ---
required_bioc <- c("clusterProfiler", "org.Hs.eg.db", "enrichplot", "DOSE", "pathview")
required_cran <- c("ggplot2", "dplyr", "stringr")

for (pkg in required_cran) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}
for (pkg in required_bioc) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

# --- Load libraries ---
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(DOSE)
library(ggplot2)
library(dplyr)
library(stringr)

# --- Set working directory ---
base_dir <- "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
out_dir  <- file.path(base_dir, "03_differential_expression")
fig_dir  <- file.path(base_dir, "07_visualization")

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# --- 1. Read the 101 pyroptosis genes ---
gene_file <- file.path(base_dir, "02_pyroptosis_genes", "pyroptosis_gene_list.txt")
genes <- readLines(gene_file)
genes <- trimws(genes)
genes <- genes[genes != ""]

cat(sprintf("Number of pyroptosis genes: %d\n", length(genes)))

# --- 2. Gene ID conversion (Symbol -> Entrez ID) ---
gene_map <- bitr(genes,
                 fromType = "SYMBOL",
                 toType   = "ENTREZID",
                 OrgDb    = org.Hs.eg.db)

cat(sprintf("Successfully mapped genes: %d / %d\n", nrow(gene_map), length(genes)))

# Show unmapped genes
unmapped <- setdiff(genes, gene_map$SYMBOL)
if (length(unmapped) > 0) {
  cat("Unmapped genes:", paste(unmapped, collapse = ", "), "\n")
}

entrez_ids <- gene_map$ENTREZID

# --- 3. GO Enrichment Analysis (BP, MF, CC) ---
cat("\nRunning GO enrichment analysis...\n")

go_all <- enrichGO(gene         = entrez_ids,
                   OrgDb        = org.Hs.eg.db,
                   ont          = "ALL",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.05,
                   qvalueCutoff = 0.05,
                   readable     = TRUE)

cat(sprintf("Significant GO terms: %d\n", nrow(as.data.frame(go_all))))

# Save GO results
go_df <- as.data.frame(go_all)
write.csv(go_df,
          file = file.path(out_dir, "GO_enrichment_results.csv"),
          row.names = FALSE)

# --- 4. KEGG Pathway Enrichment ---
cat("\nRunning KEGG pathway enrichment...\n")

kegg_res <- enrichKEGG(gene         = entrez_ids,
                       organism     = "hsa",
                       pAdjustMethod = "BH",
                       pvalueCutoff = 0.05,
                       qvalueCutoff = 0.05)

cat(sprintf("Significant KEGG pathways: %d\n", nrow(as.data.frame(kegg_res))))

# Convert Entrez IDs to gene symbols for readability
kegg_readable <- setReadable(kegg_res, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

kegg_df <- as.data.frame(kegg_readable)
write.csv(kegg_df,
          file = file.path(out_dir, "KEGG_enrichment_results.csv"),
          row.names = FALSE)

# =============================================================================
# 5. Publication-Quality Figures
# =============================================================================

# --- Color palette ---
go_colors <- c("BP" = "#E64B35", "CC" = "#4DBBD5", "MF" = "#00A087")

# --- Fig2b: GO Enrichment Dot Plot (Top 20) ---
cat("\nGenerating GO enrichment figure...\n")

go_plot_data <- go_df %>%
  group_by(ONTOLOGY) %>%
  slice_min(order_by = p.adjust, n = 7, with_ties = FALSE) %>%
  ungroup() %>%
  slice_min(order_by = p.adjust, n = 20, with_ties = FALSE) %>%
  mutate(
    GeneRatio_numeric = sapply(GeneRatio, function(x) {
      parts <- as.numeric(strsplit(x, "/")[[1]])
      parts[1] / parts[2]
    }),
    Description = str_wrap(Description, width = 50),
    Description = factor(Description, levels = rev(Description[order(ONTOLOGY, p.adjust)]))
  )

p_go <- ggplot(go_plot_data, aes(x = GeneRatio_numeric, y = Description)) +
  geom_point(aes(size = Count, color = p.adjust, shape = ONTOLOGY)) +
  scale_color_gradient(low = "#E64B35", high = "#3C5488",
                       name = "Adjusted\np-value") +
  scale_size_continuous(range = c(3, 10), name = "Gene Count") +
  scale_shape_manual(values = c("BP" = 16, "CC" = 17, "MF" = 15),
                     name = "Ontology") +
  labs(x = "Gene Ratio",
       y = NULL,
       title = "GO Enrichment Analysis of Pyroptosis Genes in LUAD") +
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.text.y = element_text(size = 11),
    axis.text.x = element_text(size = 11),
    legend.position = "right",
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    panel.grid.minor = element_blank(),
    plot.margin = margin(10, 15, 10, 10)
  )

ggsave(file.path(fig_dir, "Fig2b_GO_enrichment.pdf"),
       plot = p_go, width = 10, height = 8, dpi = 300)
cat("Saved: Fig2b_GO_enrichment.pdf\n")

# --- Fig2b: KEGG Pathway Bar Plot (Top 20) ---
cat("Generating KEGG enrichment figure...\n")

kegg_plot_data <- kegg_df %>%
  slice_min(order_by = p.adjust, n = 20, with_ties = FALSE) %>%
  mutate(
    Description = str_wrap(Description, width = 45),
    Description = factor(Description, levels = rev(Description[order(p.adjust)])),
    neg_log10_padj = -log10(p.adjust)
  )

p_kegg <- ggplot(kegg_plot_data, aes(x = neg_log10_padj, y = Description)) +
  geom_bar(stat = "identity", aes(fill = p.adjust), width = 0.7) +
  geom_text(aes(label = Count), hjust = -0.3, size = 3.5, fontface = "bold") +
  scale_fill_gradient(low = "#E64B35", high = "#4DBBD5",
                      name = "Adjusted\np-value") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = expression(-log[10](adjusted ~ italic(p) ~ value)),
       y = NULL,
       title = "KEGG Pathway Enrichment of Pyroptosis Genes in LUAD") +
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.text.y = element_text(size = 11),
    axis.text.x = element_text(size = 11),
    legend.position = "right",
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    plot.margin = margin(10, 15, 10, 10)
  )

ggsave(file.path(fig_dir, "Fig2b_KEGG_enrichment.pdf"),
       plot = p_kegg, width = 10, height = 6, dpi = 300)
cat("Saved: Fig2b_KEGG_enrichment.pdf\n")

# --- Summary ---
cat("\n=== Enrichment Analysis Complete ===\n")
cat(sprintf("GO terms (total):    %d\n", nrow(go_df)))
cat(sprintf("  - BP: %d\n", sum(go_df$ONTOLOGY == "BP")))
cat(sprintf("  - CC: %d\n", sum(go_df$ONTOLOGY == "CC")))
cat(sprintf("  - MF: %d\n", sum(go_df$ONTOLOGY == "MF")))
cat(sprintf("KEGG pathways:       %d\n", nrow(kegg_df)))
cat("\nOutput files:\n")
cat(sprintf("  %s\n", file.path(out_dir, "GO_enrichment_results.csv")))
cat(sprintf("  %s\n", file.path(out_dir, "KEGG_enrichment_results.csv")))
cat(sprintf("  %s\n", file.path(fig_dir, "Fig2b_GO_enrichment.pdf")))
cat(sprintf("  %s\n", file.path(fig_dir, "Fig2b_KEGG_enrichment.pdf")))
