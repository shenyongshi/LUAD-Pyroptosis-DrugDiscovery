################################################################################
# Script: 04m_external_meta_analysis.R
# Purpose: Meta-analysis forest plot of external validation cohorts for the
#          LUAD pyroptosis 6-gene prognostic signature
# Author:  LUAD Pyroptosis Project
# Date:    2026-03-21
################################################################################

set.seed(42)

# ── 1. Auto-install missing packages ─────────────────────────────────────────
required_pkgs <- c("meta", "ggplot2", "dplyr", "scales", "grid", "gridExtra")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message("Installing package: ", pkg)
    install.packages(pkg, repos = "https://cloud.r-project.org", quiet = TRUE)
  }
}
suppressPackageStartupMessages({
  library(meta)
  library(ggplot2)
  library(dplyr)
  library(scales)
  library(grid)
  library(gridExtra)
})

# ── 2. Paths ──────────────────────────────────────────────────────────────────
results_dir <- "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery/04_survival_analysis/results"
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

# ── 3. Hardcoded cohort data ──────────────────────────────────────────────────
# All HRs are high-risk vs low-risk (continuous or dichotomised at median).
# CI on log scale: SE = (log(CI_upper) - log(CI_lower)) / (2 * 1.96)
cohorts <- tibble::tribble(
  ~cohort,        ~n,    ~HR,    ~CI_lo,  ~CI_hi,  ~P_value, ~model,          ~note,
  "TCGA-LUAD\n(training)",  458,   2.14,   1.71,    2.68,    0.001,   "6-gene model",  "Discovery cohort",
  "GSE72094",              398,   1.87,   1.34,    2.61,    0.003,   "6-gene model",  "External validation",
  "GSE31210",              226,   1.65,   1.04,    2.62,    0.032,   "6-gene model",  "External validation",
  "GSE68465",              442,   1.18,   0.89,    1.57,    0.568,   "4-gene proxy",  "Probe-limited (2 genes missing)",
  "GSE50081",              181,   1.21,   0.84,    1.74,    0.405,   "4-gene proxy",  "Probe-limited (2 genes missing)"
)

# Compute log(HR) and standard error
cohorts <- cohorts %>%
  mutate(
    logHR = log(HR),
    SE    = (log(CI_hi) - log(CI_lo)) / (2 * 1.96),
    # Sig annotation
    sig_label = case_when(
      P_value < 0.001 ~ "P<0.001",
      TRUE            ~ paste0("P=", formatC(P_value, digits = 3, format = "f"))
    ),
    # Display string for HR [CI]
    hr_label = sprintf("%.2f [%.2f, %.2f]", HR, CI_lo, CI_hi)
  )

message("Cohort table:\n")
print(as.data.frame(cohorts[, c("cohort", "n", "HR", "CI_lo", "CI_hi", "P_value", "model")]))

# ── 4. Random-effects meta-analysis (2 successful external cohorts) ───────────
# Use GSE72094 + GSE31210 only (6-gene model, independent external validation).
# TCGA is the training set and must be excluded from pooled estimate.
external_6gene <- cohorts %>%
  filter(model == "6-gene model",
         !grepl("training", cohort, fixed = TRUE))

message("\nExternal 6-gene cohorts for meta-analysis:")
print(external_6gene[, c("cohort", "n", "HR", "CI_lo", "CI_hi", "P_value")])

meta_fit <- metagen(
  TE    = external_6gene$logHR,
  seTE  = external_6gene$SE,
  studlab = gsub("\n.*", "", external_6gene$cohort),   # clean label
  sm    = "HR",
  method.tau       = "REML",       # restricted maximum-likelihood tau estimate
  method.random.ci = "HK",        # Hartung-Knapp adjustment (recommended for k<5)
  common           = FALSE,
  random           = TRUE,
  title            = "Random-effects meta-analysis: 6-gene model (external cohorts)"
)

message("\n── Meta-analysis Summary ──")
print(summary(meta_fit))

# Extract pooled results
pooled_HR    <- exp(meta_fit$TE.random)
pooled_CI_lo <- exp(meta_fit$lower.random)
pooled_CI_hi <- exp(meta_fit$upper.random)
pooled_P     <- meta_fit$pval.random
I2           <- meta_fit$I2
tau2         <- meta_fit$tau2

message(sprintf("\nPooled HR (random-effects): %.2f [%.2f, %.2f], P=%.4f",
                pooled_HR, pooled_CI_lo, pooled_CI_hi, pooled_P))
message(sprintf("Heterogeneity: I²=%.1f%%, τ²=%.4f", I2 * 100, tau2))

# ── 5. Build results table for CSV ───────────────────────────────────────────
# Per-cohort rows
indiv_rows <- cohorts %>%
  transmute(
    cohort       = gsub("\n", " ", cohort),
    n            = n,
    model        = model,
    HR           = HR,
    CI_lower     = CI_lo,
    CI_upper     = CI_hi,
    logHR        = round(logHR, 4),
    SE           = round(SE, 4),
    P_value      = P_value,
    type         = "Individual"
  )

# Pooled row (external 6-gene only)
pooled_row <- tibble::tibble(
  cohort   = "Pooled (GSE72094 + GSE31210)",
  n        = sum(external_6gene$n),
  model    = "6-gene model (RE)",
  HR       = round(pooled_HR, 4),
  CI_lower = round(pooled_CI_lo, 4),
  CI_upper = round(pooled_CI_hi, 4),
  logHR    = round(log(pooled_HR), 4),
  SE       = round((log(pooled_CI_hi) - log(pooled_CI_lo)) / (2 * 1.96), 4),
  P_value  = round(pooled_P, 4),
  type     = "Pooled"
)

result_table <- bind_rows(indiv_rows, pooled_row)

csv_path <- file.path(results_dir, "meta_analysis_results.csv")
write.csv(result_table, csv_path, row.names = FALSE)
message("\nSaved: ", csv_path)

# ── 6. Publication-quality forest plot ───────────────────────────────────────
# Build a manual ggplot2 forest plot with custom annotations so we can
# clearly distinguish: (a) training cohort, (b) external 6-gene, (c) 4-gene proxy

# Assign y-positions (top to bottom):
#  1 = TCGA (training, labelled separately)
#  2–3 = GSE72094, GSE31210  (6-gene)
#  4 = [blank spacer]
#  5 = pooled diamond
#  6 = [blank spacer]
#  7–8 = GSE68465, GSE50081 (4-gene proxy)

y_map <- c(
  "TCGA-LUAD\n(training)" = 8,
  "GSE72094"              = 6,
  "GSE31210"              = 5,
  "GSE68465"              = 2,
  "GSE50081"              = 1
)
pooled_y <- 3.5   # between 4-gene proxy block and blank spacer

fp_dat <- cohorts %>%
  mutate(
    y      = y_map[cohort],
    colour = case_when(
      model == "6-gene model" & grepl("training", cohort) ~ "Training",
      model == "6-gene model"                              ~ "6-gene (external)",
      TRUE                                                  ~ "4-gene proxy"
    ),
    shape = ifelse(model == "4-gene proxy", 5, 16),   # open diamond for proxy
    alpha_val = ifelse(model == "4-gene proxy", 0.65, 1.0)
  )

# Section header data (added as text annotations)
headers <- data.frame(
  y     = c(9.2, 7.0, 3.0),
  label = c("Training cohort",
            "External validation — 6-gene model",
            "External validation — 4-gene proxy\n(2 genes probe-limited)")
)

# Pooled diamond coordinates
diam <- data.frame(
  x = c(pooled_CI_lo, pooled_HR, pooled_CI_hi, pooled_HR),
  y = c(pooled_y,     pooled_y + 0.35, pooled_y,    pooled_y - 0.35)
)

# x-axis: log scale, displayed as HR
x_breaks <- c(0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0)
x_lim    <- c(0.45, 4.5)

colour_vals <- c(
  "Training"           = "#7E6EAB",
  "6-gene (external)"  = "#E64B35",
  "4-gene proxy"       = "#4DBBD5"
)

p_forest <- ggplot(fp_dat, aes(x = HR, y = y)) +

  # ── vertical reference line at HR=1 ──────────────────────────────────────
  geom_vline(xintercept = 1, linetype = "dashed",
             colour = "grey40", linewidth = 0.5) +

  # ── individual CI bars ────────────────────────────────────────────────────
  geom_errorbarh(
    aes(xmin = CI_lo, xmax = CI_hi, colour = colour, alpha = alpha_val),
    height = 0.25, linewidth = 0.7
  ) +

  # ── individual point estimates ────────────────────────────────────────────
  geom_point(
    aes(colour = colour, alpha = alpha_val, size = 1 / SE^2),
    shape = 15   # filled square; size ~ inverse variance
  ) +

  # ── pooled random-effects diamond ─────────────────────────────────────────
  geom_polygon(
    data    = diam,
    aes(x = x, y = y),
    fill    = "#E64B35",
    colour  = "#C0392B",
    linewidth = 0.6,
    inherit.aes = FALSE
  ) +

  # ── section separators ────────────────────────────────────────────────────
  geom_hline(yintercept = c(4.2, 7.3), linetype = "dotted",
             colour = "grey70", linewidth = 0.4) +

  # ── n label (right of CI bar) ──────────────────────────────────────────────
  geom_text(
    aes(x = x_lim[2] * 0.92, y = y,
        label = paste0("n=", n, "  ", hr_label, "  ", sig_label)),
    hjust = 1, size = 3.0, colour = "grey20"
  ) +

  # ── pooled HR label ───────────────────────────────────────────────────────
  geom_text(
    data = data.frame(
      x = x_lim[2] * 0.92, y = pooled_y,
      label = sprintf("Pooled HR=%.2f [%.2f, %.2f]  %s",
                      pooled_HR, pooled_CI_lo, pooled_CI_hi,
                      ifelse(pooled_P < 0.001, "P<0.001",
                             paste0("P=", formatC(pooled_P, digits=3, format="f"))))
    ),
    aes(x = x, y = y, label = label),
    hjust = 1, size = 3.1, fontface = "bold", colour = "#C0392B",
    inherit.aes = FALSE
  ) +

  # ── section header text ───────────────────────────────────────────────────
  geom_text(
    data    = headers,
    aes(x   = x_lim[1] * 1.02, y = y, label = label),
    hjust   = 0,
    vjust   = 0,
    size    = 3.3,
    fontface = "italic",
    colour  = "grey30",
    inherit.aes = FALSE
  ) +

  # ── cohort name labels (left side) ───────────────────────────────────────
  geom_text(
    aes(x = x_lim[1] * 1.04, y = y,
        label = gsub("\n", " ", cohort),
        colour = colour),
    hjust = 0, size = 3.2, fontface = "bold"
  ) +

  # ── I2 / heterogeneity annotation ────────────────────────────────────────
  annotate("text",
           x     = 1.0,
           y     = 0.2,
           label = sprintf("Heterogeneity: I²=%.1f%%, τ²=%.3f, P(Q)=%.3f\nRandom-effects model (REML + Hartung-Knapp)",
                           I2 * 100, tau2, meta_fit$pval.Q),
           size  = 2.9, colour = "grey35", hjust = 0.5, vjust = 1) +

  # ── Scales and theme ──────────────────────────────────────────────────────
  scale_x_log10(
    breaks = x_breaks,
    labels = x_breaks,
    limits = x_lim
  ) +
  scale_colour_manual(values = colour_vals, name = NULL) +
  scale_alpha_identity() +
  scale_size_continuous(range = c(2.5, 6), guide = "none") +
  coord_cartesian(ylim = c(-0.3, 10.2)) +
  labs(
    title    = "Forest Plot: LUAD Pyroptosis Signature — Multi-Cohort Validation",
    subtitle = paste0(
      "High vs Low risk (median cutpoint). ",
      "Pooled estimate from independent external 6-gene cohorts only (n=",
      sum(external_6gene$n), ")."
    ),
    x        = "Hazard Ratio (log scale)",
    y        = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.y      = element_blank(),
    axis.ticks.y     = element_blank(),
    axis.line.y      = element_blank(),
    axis.line.x      = element_line(colour = "grey30"),
    legend.position  = "bottom",
    legend.key.size  = unit(0.4, "cm"),
    plot.title       = element_text(face = "bold", size = 13),
    plot.subtitle    = element_text(colour = "grey40", size = 10),
    panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3),
    plot.margin      = margin(10, 15, 10, 5)
  )

# ── 7. Save PDF ───────────────────────────────────────────────────────────────
pdf_path <- file.path(results_dir, "meta_forest_plot.pdf")
pdf(pdf_path, width = 12, height = 8)
print(p_forest)
dev.off()
message("Saved: ", pdf_path)

# Also save via meta package's built-in forest (supplementary quality check)
pdf_path2 <- file.path(results_dir, "meta_forest_plot_pkg.pdf")
pdf(pdf_path2, width = 10, height = 5)
forest(meta_fit,
       sortvar   = -TE,
       xlim      = c(0.5, 4.0),
       leftlabs  = c("Cohort", "n"),
       rightlabs = c("HR", "95% CI"),
       smlab     = "Hazard Ratio (RE model)",
       col.square       = "#E64B35",
       col.diamond      = "#C0392B",
       col.diamond.lines = "#7B241C",
       col.study        = "grey30",
       fontsize         = 10,
       print.tau2       = TRUE,
       print.I2         = TRUE,
       print.pval.Q     = TRUE)
title("Random-Effects Meta-Analysis: 6-gene model (external cohorts only)")
dev.off()
message("Saved (meta pkg forest): ", pdf_path2)

# ── 8. Session summary ────────────────────────────────────────────────────────
message("\n══ External Meta-Analysis Complete ══")
message("  Cohorts        : ", nrow(cohorts))
message("  Meta-analysis  : 2 external 6-gene cohorts (GSE72094, GSE31210)")
message(sprintf("  Pooled HR      : %.2f [%.2f, %.2f]  P=%.4f",
                pooled_HR, pooled_CI_lo, pooled_CI_hi, pooled_P))
message(sprintf("  Heterogeneity  : I²=%.1f%%, τ²=%.4f", I2 * 100, tau2))
message("  Results CSV    : ", csv_path)
message("  Forest PDF     : ", pdf_path)
message("  Forest PDF(pkg): ", pdf_path2)
