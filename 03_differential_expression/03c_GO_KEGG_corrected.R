#!/usr/bin/env Rscript
# =============================================================================
# 03c_GO_KEGG_corrected.R
# Corrected GO/KEGG Enrichment Analysis - Removes Circular Logic
#
# The previous analysis (03b) ran enrichment on ALL 101 pyroptosis genes,
# which is circular because they were selected FROM pyroptosis pathways.
#
# This script runs THREE separate, methodologically sound analyses:
#   1. Enrichment of differentially expressed pyroptosis genes only
#   2. Genome-wide DEG enrichment (highlighting pyroptosis terms)
#   3. GSEA on full ranked gene list (no arbitrary cutoff)
# =============================================================================

# --- Install packages if needed ---
required_bioc <- c("clusterProfiler", "org.Hs.eg.db", "enrichplot", "DOSE")
required_cran <- c("ggplot2", "dplyr", "stringr", "patchwork", "tidyr")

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
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(DOSE)
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(patchwork)
})

# --- Paths ---
base_dir <- "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
de_dir   <- file.path(base_dir, "03_differential_expression")
fig_dir  <- file.path(base_dir, "07_visualization")

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

cat("=" |> rep(70) |> paste(collapse = ""), "\n")
cat("Corrected GO/KEGG Enrichment Analysis\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n\n")

# =============================================================================
# Helper Functions
# =============================================================================

safe_bitr <- function(genes, from = "SYMBOL", to = "ENTREZID") {
  mapped <- tryCatch(
    bitr(genes, fromType = from, toType = to, OrgDb = org.Hs.eg.db),
    error = function(e) {
      cat("  Warning: bitr mapping error:", conditionMessage(e), "\n")
      data.frame(SYMBOL = character(0), ENTREZID = character(0))
    }
  )
  cat(sprintf("  Mapped %d / %d genes to Entrez IDs\n", nrow(mapped), length(genes)))
  return(mapped)
}

run_enrichGO <- function(entrez_ids, label, universe = NULL) {
  cat(sprintf("\n  Running enrichGO for: %s (%d genes)\n", label, length(entrez_ids)))
  if (length(entrez_ids) < 3) {
    cat("    Skipping: too few genes\n")
    return(NULL)
  }
  res <- enrichGO(
    gene          = entrez_ids,
    universe      = universe,
    OrgDb         = org.Hs.eg.db,
    ont           = "ALL",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2,
    readable      = TRUE
  )
  n <- if (!is.null(res)) nrow(as.data.frame(res)) else 0
  cat(sprintf("    Significant GO terms: %d\n", n))
  return(res)
}

run_enrichKEGG <- function(entrez_ids, label, universe = NULL) {
  cat(sprintf("  Running enrichKEGG for: %s (%d genes)\n", label, length(entrez_ids)))
  if (length(entrez_ids) < 3) {
    cat("    Skipping: too few genes\n")
    return(NULL)
  }
  res <- tryCatch(
    enrichKEGG(
      gene          = entrez_ids,
      universe      = universe,
      organism      = "hsa",
      pAdjustMethod = "BH",
      pvalueCutoff  = 0.05,
      qvalueCutoff  = 0.2
    ),
    error = function(e) {
      cat("    KEGG error:", conditionMessage(e), "\n")
      return(NULL)
    }
  )
  if (!is.null(res)) {
    res <- setReadable(res, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
    n <- nrow(as.data.frame(res))
    cat(sprintf("    Significant KEGG pathways: %d\n", n))
  }
  return(res)
}

make_dotplot <- function(enrich_obj, title_text, top_n = 15) {
  if (is.null(enrich_obj) || nrow(as.data.frame(enrich_obj)) == 0) {
    return(ggplot() + annotate("text", x = 0.5, y = 0.5,
                                label = paste("No significant terms\n", title_text),
                                size = 4) +
             theme_void() + ggtitle(title_text))
  }

  df <- as.data.frame(enrich_obj)

  if ("ONTOLOGY" %in% colnames(df)) {
    df <- df %>%
      group_by(ONTOLOGY) %>%
      slice_min(order_by = p.adjust, n = ceiling(top_n / 3), with_ties = FALSE) %>%
      ungroup() %>%
      slice_min(order_by = p.adjust, n = top_n, with_ties = FALSE)
  } else {
    df <- df %>%
      slice_min(order_by = p.adjust, n = top_n, with_ties = FALSE)
  }

  df <- df %>%
    mutate(
      GeneRatio_num = sapply(GeneRatio, function(x) {
        parts <- as.numeric(strsplit(x, "/")[[1]])
        parts[1] / parts[2]
      }),
      Description = str_wrap(Description, width = 45),
      Description = factor(Description,
                           levels = rev(Description[order(p.adjust)]))
    )

  p <- ggplot(df, aes(x = GeneRatio_num, y = Description)) +
    geom_point(aes(size = Count, color = p.adjust)) +
    scale_color_gradient(low = "#E64B35", high = "#3C5488",
                         name = "Adj. p-value") +
    scale_size_continuous(range = c(3, 8), name = "Count") +
    labs(x = "Gene Ratio", y = NULL, title = title_text) +
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
      axis.text.y = element_text(size = 9),
      legend.position = "right"
    )

  return(p)
}

make_barplot <- function(enrich_obj, title_text, top_n = 15) {
  if (is.null(enrich_obj) || nrow(as.data.frame(enrich_obj)) == 0) {
    return(ggplot() + annotate("text", x = 0.5, y = 0.5,
                                label = paste("No significant terms\n", title_text),
                                size = 4) +
             theme_void() + ggtitle(title_text))
  }

  df <- as.data.frame(enrich_obj) %>%
    slice_min(order_by = p.adjust, n = top_n, with_ties = FALSE) %>%
    mutate(
      Description = str_wrap(Description, width = 40),
      Description = factor(Description,
                           levels = rev(Description[order(p.adjust)])),
      neg_log10_padj = -log10(p.adjust)
    )

  p <- ggplot(df, aes(x = neg_log10_padj, y = Description)) +
    geom_bar(stat = "identity", aes(fill = p.adjust), width = 0.7) +
    geom_text(aes(label = Count), hjust = -0.3, size = 3) +
    scale_fill_gradient(low = "#E64B35", high = "#4DBBD5",
                        name = "Adj. p-value") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(x = expression(-log[10](adj.~italic(p))),
         y = NULL, title = title_text) +
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
      axis.text.y = element_text(size = 9),
      panel.grid.major.y = element_blank()
    )

  return(p)
}

# =============================================================================
# 1. Load Data
# =============================================================================
cat("--- Loading data ---\n")

# Pyroptosis DEGs
pyro_deg <- read.csv(file.path(de_dir, "DEG_pyroptosis_genes.csv"),
                     stringsAsFactors = FALSE)
cat(sprintf("Pyroptosis DEGs total: %d\n", nrow(pyro_deg)))

# All genome-wide DEGs
all_deg <- read.csv(file.path(de_dir, "DEG_all_genes.csv"),
                    stringsAsFactors = FALSE)
cat(sprintf("Genome-wide genes total: %d\n", nrow(all_deg)))

# =============================================================================
# ANALYSIS 1: Differentially Expressed Pyroptosis Genes
# =============================================================================
cat("\n", "=" |> rep(70) |> paste(collapse = ""), "\n")
cat("ANALYSIS 1: DE Pyroptosis Genes (padj < 0.05)\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")

pyro_sig <- pyro_deg %>% filter(padj < 0.05)
cat(sprintf("Significant pyroptosis DEGs: %d / %d\n", nrow(pyro_sig), nrow(pyro_deg)))

pyro_up <- pyro_sig %>% filter(log2FoldChange > 0)
pyro_down <- pyro_sig %>% filter(log2FoldChange < 0)
cat(sprintf("  Upregulated: %d\n", nrow(pyro_up)))
cat(sprintf("  Downregulated: %d\n", nrow(pyro_down)))

# Map gene symbols to Entrez IDs
cat("\nMapping upregulated pyroptosis DEGs...\n")
map_up <- safe_bitr(pyro_up$gene)
cat("Mapping downregulated pyroptosis DEGs...\n")
map_down <- safe_bitr(pyro_down$gene)
cat("Mapping all significant pyroptosis DEGs...\n")
map_all_pyro <- safe_bitr(pyro_sig$gene)

# Use all genome-wide genes as universe for proper statistical testing
cat("Mapping universe (all tested genes)...\n")
map_universe <- safe_bitr(all_deg$gene)
universe_ids <- map_universe$ENTREZID

# Run enrichment - Upregulated
go_pyro_up <- run_enrichGO(map_up$ENTREZID, "Pyroptosis DEGs UP", universe_ids)
kegg_pyro_up <- run_enrichKEGG(map_up$ENTREZID, "Pyroptosis DEGs UP", universe_ids)

# Run enrichment - Downregulated
go_pyro_down <- run_enrichGO(map_down$ENTREZID, "Pyroptosis DEGs DOWN", universe_ids)
kegg_pyro_down <- run_enrichKEGG(map_down$ENTREZID, "Pyroptosis DEGs DOWN", universe_ids)

# Run enrichment - All significant pyroptosis DEGs
go_pyro_all <- run_enrichGO(map_all_pyro$ENTREZID, "All Pyroptosis DEGs", universe_ids)
kegg_pyro_all <- run_enrichKEGG(map_all_pyro$ENTREZID, "All Pyroptosis DEGs", universe_ids)

# Save Analysis 1 results
save_enrichment <- function(enrich_obj, filename) {
  if (!is.null(enrich_obj) && nrow(as.data.frame(enrich_obj)) > 0) {
    write.csv(as.data.frame(enrich_obj), filename, row.names = FALSE)
    cat(sprintf("  Saved: %s (%d rows)\n", basename(filename),
                nrow(as.data.frame(enrich_obj))))
  } else {
    cat(sprintf("  Skipped: %s (no significant results)\n", basename(filename)))
  }
}

save_enrichment(go_pyro_all, file.path(de_dir, "GO_enrichment_pyro_DEGs.csv"))
save_enrichment(kegg_pyro_all, file.path(de_dir, "KEGG_enrichment_pyro_DEGs.csv"))

# =============================================================================
# ANALYSIS 2: Genome-wide DEGs
# =============================================================================
cat("\n", "=" |> rep(70) |> paste(collapse = ""), "\n")
cat("ANALYSIS 2: Genome-wide DEGs (padj < 0.05, |log2FC| > 1)\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")

gw_sig <- all_deg %>%
  filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) > 1)
cat(sprintf("Genome-wide significant DEGs: %d\n", nrow(gw_sig)))

map_gw <- safe_bitr(gw_sig$gene)

go_gw <- run_enrichGO(map_gw$ENTREZID, "Genome-wide DEGs")
kegg_gw <- run_enrichKEGG(map_gw$ENTREZID, "Genome-wide DEGs")

# Check if pyroptosis terms appear in genome-wide results
if (!is.null(go_gw)) {
  go_gw_df <- as.data.frame(go_gw)
  pyro_terms <- go_gw_df %>%
    filter(grepl("pyrop|inflammasom|gasdermin|caspase|interleukin-1|IL-1|necroptosis|programmed cell death",
                 Description, ignore.case = TRUE))

  if (nrow(pyro_terms) > 0) {
    cat(sprintf("\n  *** Pyroptosis-related terms in genome-wide GO: %d ***\n",
                nrow(pyro_terms)))
    for (i in seq_len(min(10, nrow(pyro_terms)))) {
      cat(sprintf("    - %s (padj=%.2e)\n",
                  pyro_terms$Description[i], pyro_terms$p.adjust[i]))
    }
  } else {
    cat("\n  No pyroptosis-related terms found in genome-wide GO results\n")
  }
}

save_enrichment(go_gw, file.path(de_dir, "GO_enrichment_genomewide.csv"))
save_enrichment(kegg_gw, file.path(de_dir, "KEGG_enrichment_genomewide.csv"))

# =============================================================================
# ANALYSIS 3: GSEA (Gene Set Enrichment Analysis)
# =============================================================================
cat("\n", "=" |> rep(70) |> paste(collapse = ""), "\n")
cat("ANALYSIS 3: GSEA on full ranked gene list\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")

# Create ranked gene list: -log10(pvalue) * sign(log2FC)
gsea_input <- all_deg %>%
  filter(!is.na(pvalue), !is.na(log2FoldChange), pvalue > 0) %>%
  mutate(rank_score = -log10(pvalue) * sign(log2FoldChange))

# Map to Entrez IDs
map_gsea <- safe_bitr(gsea_input$gene)
gsea_merged <- merge(gsea_input, map_gsea, by.x = "gene", by.y = "SYMBOL")

# Create named vector, handle duplicates by taking max absolute rank
gsea_list <- gsea_merged %>%
  group_by(ENTREZID) %>%
  summarize(rank_score = rank_score[which.max(abs(rank_score))],
            .groups = "drop") %>%
  arrange(desc(rank_score))

gene_list <- setNames(gsea_list$rank_score, gsea_list$ENTREZID)
cat(sprintf("GSEA gene list: %d genes (range: %.1f to %.1f)\n",
            length(gene_list), min(gene_list), max(gene_list)))

# Run gseGO
cat("\n  Running gseGO...\n")
gsea_go <- tryCatch({
  gseGO(
    geneList      = gene_list,
    OrgDb         = org.Hs.eg.db,
    ont           = "BP",
    minGSSize     = 10,
    maxGSSize     = 500,
    pvalueCutoff  = 0.05,
    pAdjustMethod = "BH",
    verbose       = FALSE,
    seed          = TRUE
  )
}, error = function(e) {
  cat("    gseGO error:", conditionMessage(e), "\n")
  return(NULL)
})

if (!is.null(gsea_go)) {
  gsea_go_readable <- setReadable(gsea_go, OrgDb = org.Hs.eg.db,
                                   keyType = "ENTREZID")
  n <- nrow(as.data.frame(gsea_go_readable))
  cat(sprintf("    Significant GSEA GO terms: %d\n", n))

  # Check for pyroptosis terms
  gsea_go_df <- as.data.frame(gsea_go_readable)
  pyro_gsea <- gsea_go_df %>%
    filter(grepl("pyrop|inflammasom|gasdermin|caspase|interleukin-1|IL-1",
                 Description, ignore.case = TRUE))
  if (nrow(pyro_gsea) > 0) {
    cat(sprintf("    *** Pyroptosis-related GSEA terms: %d ***\n", nrow(pyro_gsea)))
    for (i in seq_len(min(5, nrow(pyro_gsea)))) {
      cat(sprintf("      - %s (NES=%.2f, padj=%.2e)\n",
                  pyro_gsea$Description[i], pyro_gsea$NES[i],
                  pyro_gsea$p.adjust[i]))
    }
  }
}

# Run gseKEGG
cat("\n  Running gseKEGG...\n")
gsea_kegg <- tryCatch({
  gseKEGG(
    geneList      = gene_list,
    organism      = "hsa",
    minGSSize     = 10,
    maxGSSize     = 500,
    pvalueCutoff  = 0.05,
    pAdjustMethod = "BH",
    verbose       = FALSE,
    seed          = TRUE
  )
}, error = function(e) {
  cat("    gseKEGG error:", conditionMessage(e), "\n")
  return(NULL)
})

if (!is.null(gsea_kegg)) {
  gsea_kegg_readable <- setReadable(gsea_kegg, OrgDb = org.Hs.eg.db,
                                     keyType = "ENTREZID")
  n <- nrow(as.data.frame(gsea_kegg_readable))
  cat(sprintf("    Significant GSEA KEGG pathways: %d\n", n))
}

# Save GSEA results
gsea_results <- data.frame()
if (!is.null(gsea_go)) {
  go_part <- as.data.frame(gsea_go_readable) %>% mutate(database = "GO_BP")
  gsea_results <- bind_rows(gsea_results, go_part)
}
if (!is.null(gsea_kegg)) {
  kegg_part <- as.data.frame(gsea_kegg_readable) %>% mutate(database = "KEGG")
  gsea_results <- bind_rows(gsea_results, kegg_part)
}

if (nrow(gsea_results) > 0) {
  write.csv(gsea_results,
            file.path(de_dir, "GSEA_results.csv"),
            row.names = FALSE)
  cat(sprintf("\nSaved: GSEA_results.csv (%d rows)\n", nrow(gsea_results)))
}

# =============================================================================
# FIGURES
# =============================================================================
cat("\n", "=" |> rep(70) |> paste(collapse = ""), "\n")
cat("Generating corrected figures...\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")

# --- Fig2b_GO_enrichment_v2.pdf: 3-panel GO ---
p_go_up <- make_dotplot(go_pyro_up, "GO: Upregulated Pyroptosis DEGs", 12)
p_go_down <- make_dotplot(go_pyro_down, "GO: Downregulated Pyroptosis DEGs", 12)
p_go_gw <- make_dotplot(go_gw, "GO: Genome-wide DEGs (top terms)", 12)

fig_go <- (p_go_up | p_go_down) / p_go_gw +
  plot_annotation(
    title = "Corrected GO Enrichment Analysis",
    subtitle = "Pyroptosis DEGs (padj<0.05) + Genome-wide DEGs (padj<0.05, |log2FC|>1)",
    theme = theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 11, hjust = 0.5, color = "grey40")
    )
  )

ggsave(file.path(fig_dir, "Fig2b_GO_enrichment_v2.pdf"),
       plot = fig_go, width = 18, height = 16, dpi = 300)
ggsave(file.path(fig_dir, "Fig2b_GO_enrichment_v2.png"),
       plot = fig_go, width = 18, height = 16, dpi = 150)
cat("Saved: Fig2b_GO_enrichment_v2.pdf\n")

# --- Fig2b_KEGG_enrichment_v2.pdf: 3-panel KEGG ---
p_kegg_up <- make_barplot(kegg_pyro_up, "KEGG: Upregulated Pyroptosis DEGs", 12)
p_kegg_down <- make_barplot(kegg_pyro_down, "KEGG: Downregulated Pyroptosis DEGs", 12)
p_kegg_gw <- make_barplot(kegg_gw, "KEGG: Genome-wide DEGs (top terms)", 12)

fig_kegg <- (p_kegg_up | p_kegg_down) / p_kegg_gw +
  plot_annotation(
    title = "Corrected KEGG Pathway Enrichment Analysis",
    subtitle = "Pyroptosis DEGs (padj<0.05) + Genome-wide DEGs (padj<0.05, |log2FC|>1)",
    theme = theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 11, hjust = 0.5, color = "grey40")
    )
  )

ggsave(file.path(fig_dir, "Fig2b_KEGG_enrichment_v2.pdf"),
       plot = fig_kegg, width = 18, height = 14, dpi = 300)
ggsave(file.path(fig_dir, "Fig2b_KEGG_enrichment_v2.png"),
       plot = fig_kegg, width = 18, height = 14, dpi = 150)
cat("Saved: Fig2b_KEGG_enrichment_v2.pdf\n")

# --- Fig2b_GSEA_enrichment.pdf: GSEA plots ---
if (!is.null(gsea_go) && nrow(as.data.frame(gsea_go)) > 0) {
  # Get top enriched terms by NES
  gsea_go_df <- as.data.frame(gsea_go_readable)
  top_ids <- gsea_go_df %>%
    arrange(p.adjust) %>%
    slice_head(n = min(6, nrow(gsea_go_df))) %>%
    pull(ID)

  if (length(top_ids) > 0) {
    p_gsea <- gseaplot2(gsea_go_readable, geneSetID = top_ids,
                         pvalue_table = TRUE, ES_geom = "line")

    ggsave(file.path(fig_dir, "Fig2b_GSEA_enrichment.pdf"),
           plot = p_gsea, width = 12, height = 10, dpi = 300)
    ggsave(file.path(fig_dir, "Fig2b_GSEA_enrichment.png"),
           plot = p_gsea, width = 12, height = 10, dpi = 150)
    cat("Saved: Fig2b_GSEA_enrichment.pdf\n")
  }
} else {
  cat("Skipping GSEA figure (no significant results)\n")
}

# =============================================================================
# Summary
# =============================================================================
cat("\n", "=" |> rep(70) |> paste(collapse = ""), "\n")
cat("=== Corrected Enrichment Analysis Complete ===\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n\n")

cat("Analysis 1 - DE Pyroptosis Genes:\n")
cat(sprintf("  Significant DEGs used: %d (up: %d, down: %d)\n",
            nrow(pyro_sig), nrow(pyro_up), nrow(pyro_down)))
if (!is.null(go_pyro_all)) cat(sprintf("  GO terms: %d\n", nrow(as.data.frame(go_pyro_all))))
if (!is.null(kegg_pyro_all)) cat(sprintf("  KEGG pathways: %d\n", nrow(as.data.frame(kegg_pyro_all))))

cat("\nAnalysis 2 - Genome-wide DEGs:\n")
cat(sprintf("  Significant DEGs used: %d\n", nrow(gw_sig)))
if (!is.null(go_gw)) cat(sprintf("  GO terms: %d\n", nrow(as.data.frame(go_gw))))
if (!is.null(kegg_gw)) cat(sprintf("  KEGG pathways: %d\n", nrow(as.data.frame(kegg_gw))))

cat("\nAnalysis 3 - GSEA:\n")
cat(sprintf("  Ranked genes: %d\n", length(gene_list)))
if (!is.null(gsea_go)) cat(sprintf("  GSEA GO terms: %d\n", nrow(as.data.frame(gsea_go))))
if (!is.null(gsea_kegg)) cat(sprintf("  GSEA KEGG pathways: %d\n", nrow(as.data.frame(gsea_kegg))))

cat("\nOutput files:\n")
cat(sprintf("  %s\n", file.path(de_dir, "GO_enrichment_pyro_DEGs.csv")))
cat(sprintf("  %s\n", file.path(de_dir, "KEGG_enrichment_pyro_DEGs.csv")))
cat(sprintf("  %s\n", file.path(de_dir, "GO_enrichment_genomewide.csv")))
cat(sprintf("  %s\n", file.path(de_dir, "GSEA_results.csv")))
cat(sprintf("  %s\n", file.path(fig_dir, "Fig2b_GO_enrichment_v2.pdf")))
cat(sprintf("  %s\n", file.path(fig_dir, "Fig2b_KEGG_enrichment_v2.pdf")))
cat(sprintf("  %s\n", file.path(fig_dir, "Fig2b_GSEA_enrichment.pdf")))

cat("\nMethodological note:\n")
cat("  Unlike the previous analysis (03b) which ran enrichment on ALL 101\n")
cat("  pyroptosis genes (circular logic), this analysis only tests:\n")
cat("  1) Pyroptosis genes that are actually differentially expressed\n")
cat("  2) All genome-wide DEGs (to check if pyroptosis is enriched)\n")
cat("  3) GSEA on full ranked list (no arbitrary cutoff)\n")
