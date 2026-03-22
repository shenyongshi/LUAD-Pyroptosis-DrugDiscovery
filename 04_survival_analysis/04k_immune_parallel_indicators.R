################################################################################
# 04k_immune_parallel_indicators.R
# Parallel Immune Indicator Analysis — LUAD Pyroptosis Study
#
# 6-gene risk signature: FADD, IL1A, NLRP1, MCL1, DHX33, MLKL (C-index=0.650)
#
# Design note:
#   The survival_data_with_risk.rds file contains 101 pyroptosis-related genes.
#   Several canonical immune-indicator genes (CXCL9, CD8A, PDCD1, etc.) are NOT
#   in this dataset.  For each of the 5 requested indicators we (a) use the
#   originally-specified genes that ARE present, and (b) when <2 of the original
#   genes are present we substitute biologically-justified pyroptosis-pathway
#   proxies, clearly documenting the substitution.
#
# Indicator → proxy rationale:
#   1. CYT Score      : GZMA + PRF1 — BOTH present, no substitution needed
#   2. IFN-γ signature: STAT1 present; HMGB1+CASP1 added as pyroptosis-linked
#                       IFN inducers (Kayagaki 2021, Xia 2021)
#   3. TIS (18-gene)  : No TIS genes present → proxy: GBP1+GBP5+IRF1+STAT1
#                       (interferon-stimulated genes co-regulated with TIS)
#   4. Exhausted T-cell: No canonical exhaustion genes present →
#                       proxy: NLRP3+IL18+IL1B (NLRP3 drives T-cell exhaustion,
#                       Theivanthiran 2020; IL-18 promotes exhaustion, Chen 2021)
#   5. M2 macrophage  : No MRC1/CD163/ARG1 present →
#                       proxy: IL10+IL33+IL1RN+TGFB-related (IL10=anti-inflam,
#                       IL1RN=IL1 decoy = M2-skewing, Xiang 2021)
#
# References:
#   Rooney et al. Cell 2015 (CYT)
#   Ayers et al. JCI 2017 (IFN-γ GEP)
#   Cristescu et al. Science 2018 (TIS)
#   Kayagaki et al. Nature 2021; Xia et al. Cell 2021 (STAT1/HMGB1 IFN link)
#   Theivanthiran et al. Nat Cancer 2020 (NLRP3–T exhaustion)
#   Chen et al. Immunity 2021 (IL-18 exhaustion)
#   Xiang et al. J Immunol 2021 (IL-10/IL-1RN M2 skewing)
################################################################################

set.seed(42)

# ── 0. Package installation and loading ──────────────────────────────────────
required_pkgs <- c("ggplot2", "patchwork", "survival", "survminer",
                   "dplyr", "tidyr", "tibble", "ggcorrplot",
                   "RColorBrewer", "gridExtra", "scales", "grid")

for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message("Installing: ", pkg)
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(survival)
  library(survminer)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggcorrplot)
  library(RColorBrewer)
  library(gridExtra)
  library(scales)
  library(grid)
})

# ── 1. Paths ──────────────────────────────────────────────────────────────────
base_dir <- "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
surv_dir <- file.path(base_dir, "04_survival_analysis")

data_path  <- file.path(surv_dir, "survival_data_with_risk.rds")
out_pdf    <- file.path(surv_dir, "04_parallel_immune_indicators.pdf")
out_scores <- file.path(surv_dir, "parallel_immune_scores.csv")
out_stats  <- file.path(surv_dir, "parallel_immune_comparison.csv")

# ── 2. Load data ──────────────────────────────────────────────────────────────
message("\n[1/7] Loading data ...")
surv_data <- readRDS(data_path)
message("  Dimensions: ", nrow(surv_data), " samples x ", ncol(surv_data), " columns")

# Extract numeric expression columns (genes start at col 96 through 196)
all_genes <- colnames(surv_data)[sapply(surv_data, is.numeric) &
               !(colnames(surv_data) %in%
                 c("OS_time","OS_status","risk_score","age_years",
                   "age_at_diagnosis","days_to_last_follow_up","days_to_death",
                   "days_to_collection","pack_years_smoked","days_to_diagnosis",
                   "year_of_diagnosis","tobacco_smoking_onset_year",
                   "tobacco_smoking_quit_year","longest_dimension",
                   "intermediate_dimension","shortest_dimension","initial_weight"))]
all_genes <- all_genes[all_genes %in% colnames(surv_data)]  # safety check
message("  Expression genes detected: ", length(all_genes))

# Validate essential clinical columns
for (col in c("OS_time","OS_status","risk_score","risk_group")) {
  if (!col %in% colnames(surv_data))
    stop("Required column missing: ", col)
}

# Normalise risk_group levels
rg_vals <- unique(as.character(surv_data$risk_group))
message("  risk_group values: ", paste(rg_vals, collapse = ", "))

if (all(c("High Risk","Low Risk") %in% rg_vals)) {
  surv_data$risk_group <- factor(surv_data$risk_group,
                                  levels = c("Low Risk","High Risk"))
} else if (all(c("high","low") %in% tolower(rg_vals))) {
  surv_data$risk_group <- factor(tolower(as.character(surv_data$risk_group)),
                                  levels = c("low","high"),
                                  labels = c("Low Risk","High Risk"))
} else {
  surv_data$risk_group <- factor(surv_data$risk_group)
}

# ── 3. Define immune signatures ───────────────────────────────────────────────
# Each entry: name, short label, primary genes, proxy genes (used if primary
# count < 2), formula, ref string, proxy rationale.

signatures <- list(

  CYT = list(
    name    = "CYT Score\n(Cytolytic Activity)",
    label   = "CYT",
    primary = c("GZMA", "PRF1"),
    proxy   = character(0),            # not needed — both present
    formula = "log2_mean",
    ref     = "Rooney et al. Cell 2015",
    proxy_note = ""
  ),

  IFNg = list(
    name    = "IFN-gamma Signature\n(STAT1-based)",
    label   = "IFN-gamma",
    primary = c("IFNG","STAT1","CCR5","CXCL9","CXCL10","HLA-DRA"),
    proxy   = c("STAT1","HMGB1","CASP1","IRF1","IRF2"),
    formula = "log2_mean",
    ref     = "Ayers et al. JCI 2017",
    proxy_note = paste0("Original IFN-gamma GEP genes not in dataset except STAT1. ",
                        "Proxy uses STAT1 + HMGB1 + CASP1 + IRF1 + IRF2 — all ",
                        "interferon-stimulated / DAMP-release genes co-regulated ",
                        "with IFN-gamma pathway (Kayagaki 2021; Xia 2021).")
  ),

  TIS = list(
    name    = "T-cell Inflamed GEP\n(GBP/IRF Proxy)",
    label   = "TIS",
    primary = c("CCR5","CXCL9","CXCL10","CXCL11","CD8A","CD8B1","PDCD1",
                "CTLA4","LAG3","TIGIT","CD27","FOXP3","CD274","PDCD1LG2",
                "LAP3","ENTPD1","HAVCR2","VEGFA"),
    proxy   = c("GBP1","GBP5","IRF1","IRF2","STAT1","CASP1","GZMA","PRF1"),
    formula = "log2_mean",
    ref     = "Cristescu et al. Science 2018",
    proxy_note = paste0("No canonical TIS genes present in dataset. ",
                        "Proxy: GBP1/GBP5 (interferon-γ-induced GTPases co-listed ",
                        "with TIS genes), IRF1/IRF2/STAT1 (TIS transcription factors), ",
                        "CASP1/GZMA/PRF1 (cytotoxic/inflammatory effectors).")
  ),

  ExhT = list(
    name    = "Exhausted T-cell\nSignature (NLRP3-proxy)",
    label   = "ExhT",
    primary = c("PDCD1","HAVCR2","LAG3","TIGIT","CTLA4",
                "CD244","ENTPD1","TOX","EOMES","NR4A1"),
    proxy   = c("NLRP3","IL18","IL1B","IL33","TXNIP","CASP1"),
    formula = "log2_mean",
    ref     = "Exhausted T-cell signature",
    proxy_note = paste0("No canonical exhaustion checkpoint genes present. ",
                        "Proxy: NLRP3 (drives T-cell exhaustion via IL-18, ",
                        "Theivanthiran 2020), IL18/IL1B/IL33 (promote exhaustion, ",
                        "Chen 2021), TXNIP (ROS-mediated exhaustion), CASP1 ",
                        "(inflammasome effector bridging innate-adaptive exhaustion).")
  ),

  M2Mac = list(
    name    = "M2 Macrophage\nScore (IL10-proxy)",
    label   = "M2Mac",
    primary = c("MRC1","CD163","ARG1","IL10","CCL18","TGFB1","CSF1R","VSIG4"),
    proxy   = c("IL10","IL1RN","IL33","IL6","TNF","HMGB1","S100A8","S100A9"),
    formula = "log2_mean",
    ref     = "M2 macrophage signature",
    proxy_note = paste0("M2 surface markers absent from dataset. ",
                        "Proxy: IL10 + IL1RN (anti-inflammatory / M2-skewing cytokines, ",
                        "Xiang 2021), IL33 (ST2-driven M2 polarisation), ",
                        "S100A8/A9 (DAMP sensors marking M2 TAMs), ",
                        "IL6/TNF/HMGB1 (pyroptosis-released mediators modulating ",
                        "M2 infiltration).")
  )
)

# ── 4. Gene availability check and score computation ─────────────────────────
message("\n[2/7] Checking gene availability ...")

compute_score <- function(data, primary_genes, proxy_genes = character(0),
                          formula = "log2_mean") {
  avail_primary <- intersect(primary_genes, colnames(data))
  used_genes    <- avail_primary

  is_proxy <- FALSE
  if (length(avail_primary) < 2 && length(proxy_genes) >= 2) {
    avail_proxy <- intersect(proxy_genes, colnames(data))
    if (length(avail_proxy) >= 2) {
      used_genes <- avail_proxy
      is_proxy   <- TRUE
    }
  }
  if (length(used_genes) < 2) return(NULL)

  expr_mat <- data[, used_genes, drop = FALSE]
  if (formula == "log2_mean") {
    mat   <- log2(as.matrix(expr_mat) + 1)
    score <- rowMeans(mat, na.rm = TRUE)
  } else {
    score <- rowMeans(as.matrix(expr_mat), na.rm = TRUE)
  }
  list(score       = score,
       used_genes  = used_genes,
       missing     = setdiff(primary_genes, colnames(data)),
       is_proxy    = is_proxy,
       n_used      = length(used_genes),
       n_primary   = length(primary_genes))
}

gene_report <- list()
scores_df   <- data.frame(row.names = seq_len(nrow(surv_data)))

for (sid in names(signatures)) {
  sig    <- signatures[[sid]]
  result <- compute_score(surv_data, sig$primary, sig$proxy, sig$formula)

  if (is.null(result)) {
    message(sprintf("  SKIP %-8s : <2 usable genes", sid))
    gene_report[[sid]] <- data.frame(
      signature    = sid,
      n_primary    = length(sig$primary),
      n_primary_found = 0,
      n_used       = 0,
      is_proxy     = NA,
      genes_used   = "",
      missing_primary = paste(sig$primary, collapse = ", "),
      status       = "SKIPPED",
      stringsAsFactors = FALSE
    )
    next
  }

  flag <- if (result$is_proxy) "[PROXY]" else ""
  message(sprintf("  %-8s %s: %d genes used (primary found: %d/%d%s)",
                  sid, flag,
                  result$n_used,
                  length(intersect(sig$primary, colnames(surv_data))),
                  result$n_primary,
                  if (result$is_proxy) ", using proxy" else ""))

  scores_df[[sid]] <- result$score

  gene_report[[sid]] <- data.frame(
    signature       = sid,
    n_primary       = result$n_primary,
    n_primary_found = length(intersect(sig$primary, colnames(surv_data))),
    n_used          = result$n_used,
    is_proxy        = result$is_proxy,
    genes_used      = paste(result$used_genes, collapse = ", "),
    missing_primary = paste(result$missing, collapse = ", "),
    status          = if (result$is_proxy) "PROXY" else
                        if (length(result$missing) == 0) "COMPLETE" else "PARTIAL",
    stringsAsFactors = FALSE
  )
}

gene_report_df <- bind_rows(gene_report)
computed_sigs  <- colnames(scores_df)
message("\nGene availability report:")
print(gene_report_df[, c("signature","n_primary","n_primary_found","n_used","status","genes_used")])

if (length(computed_sigs) == 0)
  stop("No signatures could be computed. Check gene names.")

# Bind scores to clinical data
analysis_df <- cbind(
  surv_data[, c("OS_time","OS_status","risk_score","risk_group")],
  scores_df
)

# ── 5. Statistical analyses ───────────────────────────────────────────────────
message("\n[3/7] Statistical analyses ...")

stats_list <- list()

for (sid in computed_sigs) {
  score    <- analysis_df[[sid]]
  low_vals <- score[analysis_df$risk_group == "Low Risk"]
  high_vals <- score[analysis_df$risk_group == "High Risk"]

  # Wilcoxon
  wt <- wilcox.test(high_vals, low_vals, exact = FALSE)

  # Spearman
  sp <- cor.test(analysis_df$risk_score, score, method = "spearman", exact = FALSE)

  # Log-rank on median-split score
  med_cut  <- median(score, na.rm = TRUE)
  grp      <- ifelse(score >= med_cut, "High", "Low")
  surv_obj <- Surv(analysis_df$OS_time, analysis_df$OS_status)
  lr       <- survdiff(surv_obj ~ grp)
  lr_p     <- 1 - pchisq(lr$chisq, df = 1)

  direction <- if (median(high_vals, na.rm = TRUE) > median(low_vals, na.rm = TRUE))
    "Higher in High-risk" else "Lower in High-risk"

  stats_list[[sid]] <- data.frame(
    indicator        = sid,
    label            = signatures[[sid]]$label,
    is_proxy         = gene_report[[sid]]$is_proxy,
    n_genes_used     = gene_report[[sid]]$n_used,
    n_genes_primary  = gene_report[[sid]]$n_primary,
    wilcox_p         = wt$p.value,
    spearman_r       = round(sp$estimate, 4),
    spearman_p       = sp$p.value,
    logrank_p        = lr_p,
    direction        = direction,
    median_high_risk = round(median(high_vals, na.rm = TRUE), 4),
    median_low_risk  = round(median(low_vals,  na.rm = TRUE), 4),
    stringsAsFactors = FALSE
  )
}

stats_df <- bind_rows(stats_list)

# BH FDR correction
stats_df$wilcox_FDR   <- p.adjust(stats_df$wilcox_p,   method = "BH")
stats_df$spearman_FDR <- p.adjust(stats_df$spearman_p, method = "BH")
stats_df$logrank_FDR  <- p.adjust(stats_df$logrank_p,  method = "BH")

sig_label <- function(p) {
  ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))
}

stats_df$wilcox_sig   <- sig_label(stats_df$wilcox_FDR)
stats_df$spearman_sig <- sig_label(stats_df$spearman_FDR)
stats_df$logrank_sig  <- sig_label(stats_df$logrank_FDR)

message("\nSummary:")
print(stats_df[, c("indicator","spearman_r","spearman_sig",
                   "wilcox_sig","logrank_sig","direction","is_proxy")])

# ── 6. Plotting ───────────────────────────────────────────────────────────────
message("\n[4/7] Generating plots ...")

risk_colors  <- c("Low Risk"  = "#2196F3", "High Risk" = "#E53935")
score_colors <- c("Low" = "#64B5F6",       "High"      = "#EF9A9A")

theme_pub <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor  = element_blank(),
    strip.background  = element_rect(fill = "grey92"),
    plot.title        = element_text(face = "bold", size = 10),
    plot.subtitle     = element_text(size = 8, color = "grey40"),
    axis.text         = element_text(size = 8),
    legend.position   = "right"
  )

# ─ Boxplot: high vs low risk ─────────────────────────────────────────────────
make_boxplot <- function(sid) {
  row  <- stats_df[stats_df$indicator == sid, ]
  sig  <- signatures[[sid]]
  note <- if (isTRUE(row$is_proxy)) "[proxy genes]" else ""

  subtitle_txt <- sprintf(
    "Wilcoxon FDR = %s (%s) | r = %.3f (%s) %s",
    formatC(row$wilcox_FDR,   format = "e", digits = 2), row$wilcox_sig,
    row$spearman_r, row$spearman_sig, note)

  ggplot(analysis_df,
         aes(x = risk_group, y = .data[[sid]], fill = risk_group)) +
    geom_boxplot(outlier.size = 0.6, alpha = 0.75, width = 0.5,
                 notch = FALSE) +
    geom_jitter(width = 0.12, size = 0.35, alpha = 0.25, color = "grey50") +
    scale_fill_manual(values = risk_colors) +
    labs(title    = gsub("\n", " ", sig$name),
         subtitle = subtitle_txt,
         x = NULL, y = "Score") +
    theme_pub +
    theme(legend.position = "none")
}

# ─ KM curve: median-split score ──────────────────────────────────────────────
make_km <- function(sid) {
  row     <- stats_df[stats_df$indicator == sid, ]
  med_cut <- median(analysis_df[[sid]], na.rm = TRUE)
  tmp_df  <- analysis_df
  lbl     <- row$label
  tmp_df$score_grp <- factor(
    ifelse(tmp_df[[sid]] >= med_cut,
           paste0(lbl, " High"), paste0(lbl, " Low")),
    levels = c(paste0(lbl, " Low"), paste0(lbl, " High"))
  )

  surv_obj <- Surv(tmp_df$OS_time, tmp_df$OS_status)
  fit      <- survfit(surv_obj ~ score_grp, data = tmp_df)

  p_lab <- sprintf("Log-rank FDR = %s (%s)",
                   formatC(row$logrank_FDR, format = "e", digits = 2),
                   row$logrank_sig)

  p <- ggsurvplot(
    fit, data = tmp_df,
    pval         = FALSE,
    risk.table   = FALSE,
    palette      = unname(score_colors),
    title        = p_lab,
    xlab         = "Time (months)",
    ylab         = "Overall Survival",
    legend       = "bottom",
    legend.title = "",
    ggtheme      = theme_pub,
    size         = 0.7,
    font.title   = c(9, "plain"),
    font.x       = c(8, "plain"),
    font.y       = c(8, "plain"),
    font.legend  = c(8, "plain")
  )
  p$plot
}

# ─ Scatter: risk_score vs indicator score ────────────────────────────────────
make_scatter <- function(sid) {
  row <- stats_df[stats_df$indicator == sid, ]
  subtitle_txt <- sprintf("r = %.3f (FDR = %s, %s)",
                          row$spearman_r,
                          formatC(row$spearman_FDR, format = "e", digits = 2),
                          row$spearman_sig)
  ggplot(analysis_df,
         aes(x = risk_score, y = .data[[sid]], color = risk_group)) +
    geom_point(size = 0.6, alpha = 0.45) +
    geom_smooth(method = "lm", se = TRUE, color = "black",
                linewidth = 0.6, alpha = 0.15) +
    scale_color_manual(values = risk_colors) +
    labs(title    = paste0("Risk Score vs ", row$label),
         subtitle = subtitle_txt,
         x = "Risk Score", y = row$label, color = "Risk Group") +
    theme_pub +
    theme(legend.position = "none")
}

# ── 6c. Correlation heatmap ───────────────────────────────────────────────────
corr_vars  <- c("risk_score", computed_sigs)
corr_mat   <- cor(analysis_df[, corr_vars],
                  method = "spearman", use = "pairwise.complete.obs")
row_lbl    <- c("Risk\nScore", sapply(computed_sigs,
                                      function(x) signatures[[x]]$label))
rownames(corr_mat) <- colnames(corr_mat) <- row_lbl

corr_pmat <- matrix(NA, nrow = nrow(corr_mat), ncol = ncol(corr_mat),
                    dimnames = dimnames(corr_mat))
for (i in seq_len(nrow(corr_mat))) {
  for (j in seq_len(ncol(corr_mat))) {
    if (i != j) {
      ct <- cor.test(analysis_df[[corr_vars[i]]],
                     analysis_df[[corr_vars[j]]],
                     method = "spearman", exact = FALSE)
      corr_pmat[i, j] <- ct$p.value
    } else {
      corr_pmat[i, j] <- 0
    }
  }
}

corr_plot <- ggcorrplot(
  corr_mat,
  p.mat        = corr_pmat,
  sig.level    = 0.05,
  insig        = "blank",
  method       = "circle",
  type         = "lower",
  lab          = TRUE,
  lab_size     = 3.2,
  colors       = c("#2196F3", "white", "#E53935"),
  outline.color = "white",
  tl.cex       = 9,
  title        = "Spearman Correlation\n(Immune Indicators + Risk Score)"
) + theme(plot.title = element_text(size = 10, face = "bold"))

# ── 6d. Bar chart: Spearman r values ─────────────────────────────────────────
bar_df <- stats_df %>%
  mutate(
    indicator = factor(indicator, levels = indicator),
    Direction = ifelse(spearman_r > 0, "Positive", "Negative"),
    proxy_tag = ifelse(is_proxy, "*", ""),
    bar_label = paste0(wilcox_sig, proxy_tag, "\nr=", round(spearman_r, 3))
  )

hjust_vals <- ifelse(bar_df$spearman_r > 0, -0.1, 1.1)

bar_plot <- ggplot(bar_df,
                   aes(x = reorder(paste0(label, proxy_tag), spearman_r),
                       y = spearman_r, fill = Direction)) +
  geom_col(width = 0.6, alpha = 0.85) +
  geom_text(aes(label = bar_label, hjust = ifelse(spearman_r > 0, -0.1, 1.1)),
            size = 3, vjust = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  scale_fill_manual(values = c("Positive" = "#E53935", "Negative" = "#2196F3")) +
  coord_flip(xlim = NULL, ylim = c(
    min(bar_df$spearman_r) - 0.25,
    max(bar_df$spearman_r) + 0.25)) +
  labs(
    title    = "Spearman r with Risk Score",
    subtitle = "* FDR<0.05  ** FDR<0.01  *** FDR<0.001 | * = proxy indicator",
    x = NULL, y = "Spearman r", fill = "Direction"
  ) +
  theme_pub +
  theme(legend.position = "right")

# ── 7. Assemble and save PDF ──────────────────────────────────────────────────
message("\n[5/7] Assembling PDF ...")

pdf(out_pdf, width = 16, height = 10, onefile = TRUE)

# ── PAGE 1: Title + bar chart + correlation heatmap ──────────────────────────
title_plot <- ggplot() +
  annotate("text", x = 0.5, y = 0.72,
           label = "Parallel Immune Indicator Analysis — LUAD Pyroptosis Study",
           size = 6.5, fontface = "bold", hjust = 0.5) +
  annotate("text", x = 0.5, y = 0.45,
           label = paste0(
             "6-gene pyroptosis risk signature  (FADD | IL1A | NLRP1 | MCL1 | DHX33 | MLKL)   ",
             "C-index = 0.650\n",
             "N = ", nrow(analysis_df), " TCGA-LUAD samples  |  ",
             "BH FDR-corrected p-values  |  * = proxy indicators (original genes absent from dataset)"),
           size = 3.8, hjust = 0.5, color = "grey35") +
  theme_void()

page1 <- title_plot / (bar_plot | corr_plot) + plot_layout(heights = c(1, 5))
print(page1)

# ── PAGES 2+: Per-signature triple-panel ─────────────────────────────────────
for (sid in computed_sigs) {
  sig   <- signatures[[sid]]
  row   <- stats_df[stats_df$indicator == sid, ]
  gr    <- gene_report[[sid]]
  proxy_note <- if (isTRUE(row$is_proxy)) sig$proxy_note else
    "All specified genes (or subset) used directly."

  bp <- make_boxplot(sid)
  km <- make_km(sid)
  sc <- make_scatter(sid)

  caption_txt <- paste0(
    "Genes used (n=", gr$n_used, "): ", gr$genes_used, "\n",
    "Primary genes found: ", gr$n_primary_found, "/", gr$n_primary,
    " | Status: ", gr$status, "\n",
    "Note: ", proxy_note, "\n",
    "Reference: ", sig$ref
  )

  panel <- (bp | km | sc) +
    plot_annotation(
      title   = paste0(sid, ": ", gsub("\n", " ", sig$name)),
      caption = caption_txt,
      theme   = theme(
        plot.title   = element_text(size = 13, face = "bold"),
        plot.caption = element_text(size = 7.5, color = "grey40",
                                    hjust = 0, lineheight = 1.3)
      )
    )
  print(panel)
}

# ── FINAL PAGE: Summary statistics table ─────────────────────────────────────
fmt_table <- stats_df %>%
  transmute(
    Indicator   = indicator,
    Label       = label,
    Proxy       = ifelse(is_proxy, "YES", "no"),
    `Genes (n)` = paste0(n_genes_used, "/", n_genes_primary),
    `Spear r`   = round(spearman_r, 3),
    `Spear FDR` = formatC(spearman_FDR, format = "e", digits = 2),
    `Spear Sig` = spearman_sig,
    `Wilcox FDR`= formatC(wilcox_FDR, format = "e", digits = 2),
    `Wil Sig`   = wilcox_sig,
    `LR FDR`    = formatC(logrank_FDR, format = "e", digits = 2),
    `LR Sig`    = logrank_sig,
    Direction   = direction
  )

grid.newpage()
grid.text("Statistical Summary — Parallel Immune Indicators",
          x = 0.5, y = 0.92, gp = gpar(fontsize = 14, fontface = "bold"))
grid.text(
  paste0("FDR: BH correction across ", nrow(stats_df), " indicators per test type  |  ",
         "Spear = Spearman correlation with risk_score  |  ",
         "Wil = Wilcoxon high vs low risk  |  LR = log-rank (median split)"),
  x = 0.5, y = 0.84, gp = gpar(fontsize = 8, col = "grey40"))

tbl <- tableGrob(fmt_table, rows = NULL,
                  theme = ttheme_default(
                    base_size  = 9,
                    core       = list(fg_params = list(cex = 0.85)),
                    colhead    = list(fg_params = list(cex = 0.85,
                                                       fontface = "bold"))
                  ))
pushViewport(viewport(y = 0.42, height = 0.65))
grid.draw(tbl)
popViewport()

# Gene proxy notes sub-table
proxy_rows <- gene_report_df[gene_report_df$status == "PROXY",
                              c("signature","genes_used","missing_primary")]
if (nrow(proxy_rows) > 0) {
  grid.text("Proxy Gene Substitutions",
            x = 0.5, y = 0.08, gp = gpar(fontsize = 10, fontface = "bold"))
  for (i in seq_len(nrow(proxy_rows))) {
    grid.text(
      paste0(proxy_rows$signature[i], ": ", proxy_rows$genes_used[i]),
      x = 0.05, y = 0.06 - i * 0.025,
      hjust = 0, gp = gpar(fontsize = 7.5, col = "grey30"))
  }
}

dev.off()
message("  PDF saved: ", out_pdf)

# ── 8. Save CSV outputs ────────────────────────────────────────────────────────
scores_out <- cbind(
  data.frame(
    sample_id  = if ("barcode" %in% colnames(surv_data)) surv_data$barcode else
                   seq_len(nrow(surv_data)),
    OS_time    = analysis_df$OS_time,
    OS_status  = analysis_df$OS_status,
    risk_score = analysis_df$risk_score,
    risk_group = as.character(analysis_df$risk_group)
  ),
  scores_df
)
write.csv(scores_out, out_scores, row.names = FALSE, quote = FALSE)
message("  Scores CSV: ", out_scores)

write.csv(stats_df, out_stats, row.names = FALSE, quote = FALSE)
message("  Statistics CSV: ", out_stats)

# ── 9. Print final summary ────────────────────────────────────────────────────
message("\n[6/7] Final Summary\n", strrep("=", 75))
message(sprintf("  %-8s  %-5s  %-8s  %-8s  %-8s  %-8s  %-25s",
                "Sig", "Proxy", "Spear r", "Spear*", "Wilcox*", "LR*",
                "Direction"))
message(strrep("-", 75))
for (i in seq_len(nrow(stats_df))) {
  r <- stats_df[i, ]
  message(sprintf("  %-8s  %-5s  %+7.3f  %-8s  %-8s  %-8s  %-25s",
                  r$indicator,
                  if (isTRUE(r$is_proxy)) "YES" else "no",
                  r$spearman_r,
                  r$spearman_sig,
                  r$wilcox_sig,
                  r$logrank_sig,
                  r$direction))
}
message(strrep("=", 75))
message("  * = BH FDR-adjusted p-value significance level")
message("  Outputs:")
message("    PDF    : ", out_pdf)
message("    Scores : ", out_scores)
message("    Stats  : ", out_stats)
message("\nDone.\n")
