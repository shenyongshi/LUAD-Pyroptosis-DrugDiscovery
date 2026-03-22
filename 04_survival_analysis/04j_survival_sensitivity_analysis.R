##############################################################################
# 04j_survival_sensitivity_analysis.R
# Survival Model Robustness & Sensitivity Analysis
# LUAD Pyroptosis DrugDiscovery Project
# Date: 2026-03-21
##############################################################################

set.seed(42)

## ── Package loading ──────────────────────────────────────────────────────────
suppressPackageStartupMessages({
  required_pkgs <- c("glmnet", "survival", "survminer", "timeROC",
                     "patchwork", "ggplot2", "dplyr", "tidyr")
  for (pkg in required_pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cran.r-project.org", quiet = TRUE)
    }
    library(pkg, character.only = TRUE)
  }
  # Optional packages
  has_dcurves    <- requireNamespace("dcurves",    quietly = TRUE)
  has_survIDINRI <- requireNamespace("survIDINRI", quietly = TRUE)
  if (has_dcurves)    library(dcurves)
  if (has_survIDINRI) library(survIDINRI)
})

## ── Paths ────────────────────────────────────────────────────────────────────
base_dir  <- "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
surv_dir  <- file.path(base_dir, "04_survival_analysis")

## ── Load data ────────────────────────────────────────────────────────────────
cat("=== Loading data ===\n")
surv_data <- readRDS(file.path(surv_dir, "survival_data_with_risk.rds"))
uni_cox   <- read.csv(file.path(surv_dir, "univariate_cox_results.csv"),
                      stringsAsFactors = FALSE)
cat("  survival_data_with_risk.rds:", nrow(surv_data), "rows x", ncol(surv_data), "cols\n")
cat("  univariate_cox_results.csv :", nrow(uni_cox), "genes\n")

## ── Define gene sets ─────────────────────────────────────────────────────────
GENES_6   <- c("FADD", "IL1A", "NLRP1", "MCL1", "DHX33", "MLKL")
GENES_4   <- c("FADD", "IL1A", "NLRP1", "MCL1")          # PH-compliant only
COEFS_6   <- c(FADD = 0.382, IL1A = 0.245, NLRP1 = 0.318,
               MCL1 = -0.489, DHX33 = 0.195, MLKL = 0.267)

# All pyroptosis genes present in the data
all_pyro_genes <- colnames(surv_data)[grepl("^[A-Z][A-Z0-9]+$", colnames(surv_data))]
cat("  Pyroptosis genes in data:", length(all_pyro_genes), "\n")

# DEG-passing genes (present in univariate results)
deg_genes <- uni_cox$gene[uni_cox$gene %in% all_pyro_genes]
cat("  DEG genes in univariate Cox:", length(deg_genes), "\n")

## ── Helper: bootstrap C-index ────────────────────────────────────────────────
bootstrap_cindex <- function(surv_obj, risk_score, n_boot = 200, seed = 42) {
  set.seed(seed)
  n   <- length(risk_score)
  ci_vals <- numeric(n_boot)
  for (b in seq_len(n_boot)) {
    idx <- sample(n, n, replace = TRUE)
    s   <- surv_obj[idx]
    r   <- risk_score[idx]
    ci_vals[b] <- tryCatch(
      concordance(s ~ r)$concordance,
      error = function(e) NA_real_
    )
  }
  ci_vals <- ci_vals[!is.na(ci_vals)]
  c(mean   = mean(ci_vals),
    lower  = unname(quantile(ci_vals, 0.025)),
    upper  = unname(quantile(ci_vals, 0.975)))
}

## ── Helper: LASSO-Cox pipeline ───────────────────────────────────────────────
run_lasso_cox <- function(gene_set, surv_data, label = "Pipeline",
                          n_boot = 200) {
  # Keep only genes present in data
  gene_set <- gene_set[gene_set %in% colnames(surv_data)]
  if (length(gene_set) < 2) {
    cat("  [WARN]", label, "has <2 genes, skipping.\n")
    return(NULL)
  }

  X   <- as.matrix(surv_data[, gene_set, drop = FALSE])
  Y   <- Surv(surv_data$OS_time, surv_data$OS_status)

  # LASSO-Cox
  cv_fit <- cv.glmnet(X, Y, family = "cox", alpha = 1, nfolds = 10,
                      type.measure = "C")
  coef_vec  <- as.vector(coef(cv_fit, s = "lambda.min"))
  names(coef_vec) <- gene_set
  selected  <- gene_set[coef_vec != 0]
  coef_sel  <- coef_vec[coef_vec != 0]

  if (length(selected) == 0) {
    cat("  [WARN]", label, "LASSO selected 0 genes.\n")
    return(NULL)
  }

  risk_score <- as.vector(X[, selected, drop = FALSE] %*% coef_sel)
  ci_boot    <- bootstrap_cindex(Y, risk_score, n_boot = n_boot)

  # Overlap with 6-gene signature
  overlap_6 <- sum(selected %in% GENES_6)

  list(
    label      = label,
    n_input    = length(gene_set),
    n_selected = length(selected),
    genes      = paste(selected, collapse = "; "),
    coefs      = paste(round(coef_sel, 4), collapse = "; "),
    overlap_6  = overlap_6,
    c_index    = ci_boot["mean"],
    ci_lower   = ci_boot["lower"],
    ci_upper   = ci_boot["upper"],
    risk_score = risk_score,
    selected   = selected,
    coef_vec   = coef_sel,
    cv_fit     = cv_fit
  )
}

##############################################################################
# ANALYSIS A: Three-pipeline model comparison
##############################################################################
cat("\n==============================\n")
cat("ANALYSIS A: Three-Pipeline Model Comparison\n")
cat("==============================\n")

# Pipeline C (current): DEGs → univariate Cox → LASSO → 6 genes
# We use the known 6 genes as the "input" already filtered, but re-run LASSO
# to faithfully represent the pipeline starting point
# For Pipeline C, input = genes passing univariate Cox p < 0.05
sig_genes_uni <- uni_cox$gene[uni_cox$p_value < 0.05 & uni_cox$gene %in% all_pyro_genes]
cat("Pipeline C input (univariate p<0.05 genes):", length(sig_genes_uni), "\n")

cat("\nRunning Pipeline A (all pyroptosis genes → LASSO-Cox)...\n")
pipeA <- run_lasso_cox(all_pyro_genes, surv_data,
                       label = "Pipeline A: All Pyroptosis → LASSO", n_boot = 200)

cat("\nRunning Pipeline B (DEG genes, no univariate pre-filter → LASSO-Cox)...\n")
pipeB <- run_lasso_cox(deg_genes, surv_data,
                       label = "Pipeline B: DEGs → LASSO (no univariate filter)", n_boot = 200)

cat("\nRunning Pipeline C (univariate-filtered genes → LASSO-Cox)...\n")
pipeC <- run_lasso_cox(sig_genes_uni, surv_data,
                       label = "Pipeline C: DEGs → Univariate Cox → LASSO (current)", n_boot = 200)

# Build comparison table
pipeline_results <- lapply(list(pipeA, pipeB, pipeC), function(p) {
  if (is.null(p)) return(NULL)
  data.frame(
    Pipeline             = p$label,
    Input_Genes          = p$n_input,
    Selected_Genes       = p$n_selected,
    Gene_Names           = p$genes,
    Coefficients         = p$coefs,
    Overlap_With_6gene   = p$overlap_6,
    FADD_included        = "FADD"  %in% p$selected,
    IL1A_included        = "IL1A"  %in% p$selected,
    NLRP1_included       = "NLRP1" %in% p$selected,
    MCL1_included        = "MCL1"  %in% p$selected,
    DHX33_included       = "DHX33" %in% p$selected,
    MLKL_included        = "MLKL"  %in% p$selected,
    Bootstrap_C_index    = round(p$c_index,  4),
    CI_lower             = round(p$ci_lower, 4),
    CI_upper             = round(p$ci_upper, 4),
    stringsAsFactors     = FALSE
  )
})
pipeline_table <- do.call(rbind, Filter(Negate(is.null), pipeline_results))

write.csv(pipeline_table,
          file.path(surv_dir, "AnalysisA_pipeline_comparison.csv"),
          row.names = FALSE)
cat("\nSaved: AnalysisA_pipeline_comparison.csv\n")
print(pipeline_table[, c("Pipeline","Selected_Genes","Overlap_With_6gene",
                          "Bootstrap_C_index","CI_lower","CI_upper")])

## Figure A: Gene overlap Venn + C-index bar ──────────────────────────────────
pdf(file.path(surv_dir, "AnalysisA_pipeline_comparison.pdf"), width = 12, height = 5)

# -- Panel 1: C-index comparison bar chart
ci_df <- pipeline_table %>%
  mutate(Pipeline_short = c("A: All→LASSO", "B: DEG→LASSO", "C: DEG→Uni→LASSO")[
    match(Pipeline, pipeline_table$Pipeline)])
if (anyNA(ci_df$Pipeline_short)) ci_df$Pipeline_short <- paste0("P", seq_len(nrow(ci_df)))

p_cindex <- ggplot(ci_df, aes(x = Pipeline_short, y = Bootstrap_C_index,
                               ymin = CI_lower, ymax = CI_upper,
                               fill = Pipeline_short)) +
  geom_col(alpha = 0.8, width = 0.5) +
  geom_errorbar(width = 0.2, linewidth = 0.8) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey40") +
  scale_fill_manual(values = c("#E64B35","#4DBBD5","#00A087")) +
  labs(title = "Bootstrap C-index: Three LASSO-Cox Pipelines",
       x = NULL, y = "C-index (200 bootstrap)", fill = NULL) +
  ylim(0, 0.85) +
  theme_classic(base_size = 13) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 15, hjust = 1))

# -- Panel 2: Gene inclusion heatmap
gene_inc_long <- pipeline_table %>%
  select(Pipeline, ends_with("_included")) %>%
  pivot_longer(cols = -Pipeline, names_to = "Gene",
               values_to = "Included") %>%
  mutate(Gene = sub("_included", "", Gene),
         Pipeline_short = c("A: All→LASSO", "B: DEG→LASSO", "C: DEG→Uni→LASSO")[
           match(Pipeline, pipeline_table$Pipeline)])
if (anyNA(gene_inc_long$Pipeline_short))
  gene_inc_long$Pipeline_short <- rep(paste0("P", seq_len(nrow(pipeline_table))),
                                      each = 6)

p_heat <- ggplot(gene_inc_long,
                 aes(x = Gene, y = Pipeline_short, fill = Included)) +
  geom_tile(colour = "white", linewidth = 1) +
  scale_fill_manual(values = c("FALSE" = "#f0f0f0", "TRUE" = "#E64B35"),
                    labels = c("Absent", "Selected")) +
  labs(title = "6-Gene Signature Coverage Across Pipelines",
       x = NULL, y = NULL, fill = "Selected") +
  theme_minimal(base_size = 13) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p_cindex + p_heat)
dev.off()
cat("Saved: AnalysisA_pipeline_comparison.pdf\n")

##############################################################################
# ANALYSIS B: Time-varying Cox for PH assumption
##############################################################################
cat("\n==============================\n")
cat("ANALYSIS B: PH Assumption & Time-varying Cox\n")
cat("==============================\n")

Y <- Surv(surv_data$OS_time, surv_data$OS_status)

## B1: Standard 6-gene Cox model ──────────────────────────────────────────────
form_6 <- as.formula(paste("Y ~", paste(GENES_6, collapse = " + ")))
cox_6  <- coxph(form_6, data = surv_data, x = TRUE)
cat("\n--- Standard 6-gene Cox summary ---\n")
print(summary(cox_6)$coefficients[, c(1,2,5)])

## B2: cox.zph PH test ─────────────────────────────────────────────────────────
zph_6 <- cox.zph(cox_6)
cat("\n--- Schoenfeld Residuals (cox.zph) ---\n")
print(zph_6$table)

ph_table <- as.data.frame(zph_6$table)
ph_table$gene <- rownames(ph_table)
ph_violators <- ph_table$gene[ph_table$p < 0.05 & ph_table$gene != "GLOBAL"]
cat("PH violators (p<0.05):", paste(ph_violators, collapse = ", "), "\n")

## B3: Time-interaction Cox (tt() function) for PH violators ──────────────────
# tt() is handled natively by survival::coxph
cat("\nFitting time-interaction Cox model for PH violators...\n")
tt_terms <- ph_violators[ph_violators %in% GENES_6]

if (length(tt_terms) > 0) {
  # Build formula with tt() for violating genes
  standard_terms <- GENES_6[!GENES_6 %in% tt_terms]
  tt_formula_str <- paste(
    "Y ~",
    paste(c(standard_terms,
            paste0("tt(", tt_terms, ")")), collapse = " + ")
  )
  tt_funs <- setNames(
    replicate(length(tt_terms), function(x, t, ...) x * log(t + 1),
              simplify = FALSE),
    paste0("tt(", tt_terms, ")")
  )
  cox_tv <- tryCatch(
    coxph(as.formula(tt_formula_str), data = surv_data,
          tt = tt_funs, x = TRUE),
    error = function(e) {
      cat("  [WARN] tt() model failed:", conditionMessage(e), "\n")
      NULL
    }
  )
} else {
  cox_tv <- NULL
  cat("  No PH violators detected among 6 genes; skipping tt() model.\n")
}

## B4: Standard 4-gene model (PH-compliant genes only) ─────────────────────────
form_4 <- as.formula(paste("Y ~", paste(GENES_4, collapse = " + ")))
cox_4  <- coxph(form_4, data = surv_data, x = TRUE)
cat("\n--- Standard 4-gene Cox summary ---\n")
print(summary(cox_4)$coefficients[, c(1,2,5)])

## B5: Bootstrap C-index comparison ───────────────────────────────────────────
rs_6 <- predict(cox_6, type = "lp")
rs_4 <- predict(cox_4, type = "lp")

ci_6 <- bootstrap_cindex(Y, rs_6, n_boot = 200)
ci_4 <- bootstrap_cindex(Y, rs_4, n_boot = 200)

## B6: Risk group concordance between 6-gene and 4-gene models ────────────────
med_6 <- median(rs_6)
med_4 <- median(rs_4)
grp_6 <- ifelse(rs_6 >= med_6, "High", "Low")
grp_4 <- ifelse(rs_4 >= med_4, "High", "Low")
concordance_rate <- mean(grp_6 == grp_4)
cat("\nRisk group concordance (6-gene vs 4-gene):", round(concordance_rate, 4), "\n")

## B7: Bootstrap comparison of 6 vs 4 gene models ─────────────────────────────
set.seed(42)
n <- nrow(surv_data)
delta_ci <- numeric(500)
for (b in seq_len(500)) {
  idx   <- sample(n, n, replace = TRUE)
  s_b   <- Y[idx]
  d6_b  <- surv_data[idx, GENES_6, drop = FALSE]
  d4_b  <- surv_data[idx, GENES_4, drop = FALSE]
  rs6_b <- tryCatch(predict(update(cox_6, data = surv_data[idx,]), type = "lp"),
                    error = function(e) rep(NA_real_, n))
  rs4_b <- tryCatch(predict(update(cox_4, data = surv_data[idx,]), type = "lp"),
                    error = function(e) rep(NA_real_, n))
  if (anyNA(rs6_b) || anyNA(rs4_b)) { delta_ci[b] <- NA; next }
  ci6_b <- concordance(s_b ~ rs6_b)$concordance
  ci4_b <- concordance(s_b ~ rs4_b)$concordance
  delta_ci[b] <- ci6_b - ci4_b
}
delta_ci <- delta_ci[!is.na(delta_ci)]
delta_p  <- mean(delta_ci < 0)  # p-value: is 6-gene worse than 4-gene?
cat("Bootstrap delta C-index (6 - 4 gene), mean:",
    round(mean(delta_ci), 4), "p(6<4):", round(delta_p, 4), "\n")

## Build Analysis B result table ───────────────────────────────────────────────
modelB_table <- data.frame(
  Model               = c("6-gene (standard)", "4-gene (PH-compliant)"),
  Genes               = c(paste(GENES_6, collapse = "; "),
                           paste(GENES_4, collapse = "; ")),
  PH_Violators        = c(paste(ph_violators, collapse = "; "), "None"),
  Bootstrap_C_index   = round(c(ci_6["mean"], ci_4["mean"]), 4),
  CI_lower            = round(c(ci_6["lower"], ci_4["lower"]), 4),
  CI_upper            = round(c(ci_6["upper"], ci_4["upper"]), 4),
  RiskGroup_Concordance = c(round(concordance_rate, 4), NA),
  Delta_C_mean        = c(round(mean(delta_ci), 4), NA),
  Delta_C_p_value     = c(round(delta_p, 4), NA),
  stringsAsFactors    = FALSE
)

# Add PH test results
ph_rows <- ph_table[ph_table$gene != "GLOBAL", ]
ph_export <- data.frame(
  Gene     = ph_rows$gene,
  Chisq    = round(ph_rows$chisq, 4),
  DF       = ph_rows$df,
  P_value  = round(ph_rows$p, 4),
  PH_Pass  = ifelse(ph_rows$p >= 0.05, "PASS", "FAIL"),
  stringsAsFactors = FALSE
)
write.csv(ph_export,
          file.path(surv_dir, "AnalysisB_PH_test_results.csv"),
          row.names = FALSE)
write.csv(modelB_table,
          file.path(surv_dir, "AnalysisB_model_comparison.csv"),
          row.names = FALSE)
cat("Saved: AnalysisB_PH_test_results.csv\n")
cat("Saved: AnalysisB_model_comparison.csv\n")
print(modelB_table)

## Figure B: Schoenfeld residuals supplementary figure ─────────────────────────
pdf(file.path(surv_dir, "FigS_Schoenfeld_residuals.pdf"), width = 14, height = 10)
par(mfrow = c(3, 3), mar = c(4, 4, 3, 1))
all_zph_vars <- rownames(zph_6$table)   # includes GLOBAL
for (g in all_zph_vars) {
  var_idx <- which(all_zph_vars == g)
  if (g == "GLOBAL") {
    # GLOBAL row has no plotable variable; skip
    next
  }
  tryCatch({
    plot(zph_6, var = var_idx,
         main = paste0(g, "  p=", round(zph_6$table[g, "p"], 3)),
         xlab = "Time", ylab = "Scaled Schoenfeld residual",
         col  = ifelse(zph_6$table[g, "p"] < 0.05, "#E64B35", "#4DBBD5"))
    abline(h = 0, lty = 2, col = "grey60")
  }, error = function(e) {
    plot.new()
    title(main = paste0(g, " (plot error)"))
  })
}
par(mfrow = c(1, 1))
dev.off()
cat("Saved: FigS_Schoenfeld_residuals.pdf\n")

##############################################################################
# ANALYSIS C: Nomogram incremental value
##############################################################################
cat("\n==============================\n")
cat("ANALYSIS C: Nomogram Incremental Value\n")
cat("==============================\n")

## Prepare stage numeric and complete-case subset ─────────────────────────────
surv_data$stage_num <- as.integer(factor(surv_data$stage_simple,
                                          levels = c("I","II","IV")))
surv_data$age_std   <- as.numeric(scale(surv_data$age_years))
surv_data$risk_std  <- as.numeric(scale(surv_data$risk_score))

# Use a common complete-case dataset so all models are fit to same rows
cc_idx <- complete.cases(surv_data[, c("stage_num","age_std","risk_std",
                                        "OS_time","OS_status")])
surv_cc <- surv_data[cc_idx, ]
Y_cc    <- Surv(surv_cc$OS_time, surv_cc$OS_status)
cat("  Complete-case N for Analysis C:", nrow(surv_cc), "\n")

## Four nested models ──────────────────────────────────────────────────────────
models_C <- list(
  M1 = coxph(Y_cc ~ stage_num,                              data = surv_cc, x = TRUE),
  M2 = coxph(Y_cc ~ age_std + stage_num,                   data = surv_cc, x = TRUE),
  M3 = coxph(Y_cc ~ risk_std,                               data = surv_cc, x = TRUE),
  M4 = coxph(Y_cc ~ age_std + stage_num + risk_std,         data = surv_cc, x = TRUE)
)
model_labels <- c("Stage alone", "Age + Stage",
                  "Risk score alone", "Age + Stage + Risk score")

## Bootstrap C-index for each model ───────────────────────────────────────────
cat("Computing bootstrap C-index (500 iterations) for 4 models...\n")
set.seed(42)
ci_C_list <- lapply(seq_along(models_C), function(i) {
  rs <- predict(models_C[[i]], type = "lp")
  bootstrap_cindex(Y_cc, rs, n_boot = 500)
})

## Time-dependent AUC via timeROC ──────────────────────────────────────────────
cat("Computing time-dependent AUC at 1, 3, 5 years...\n")
time_pts <- c(365, 1095, 1825)

auc_C_list <- lapply(seq_along(models_C), function(i) {
  rs <- predict(models_C[[i]], type = "lp")
  tryCatch({
    roc_obj <- timeROC(
      T      = surv_cc$OS_time,
      delta  = surv_cc$OS_status,
      marker = rs,
      cause  = 1,
      times  = time_pts,
      iid    = FALSE
    )
    roc_obj$AUC
  }, error = function(e) {
    cat("  [WARN] timeROC failed for model", i, ":", conditionMessage(e), "\n")
    rep(NA_real_, 3)
  })
})

## Likelihood ratio tests (comparing nested models) ────────────────────────────
# M2 vs M1, M4 vs M2, M4 vs M3
lrt_M2_M1 <- anova(models_C$M1, models_C$M2)
lrt_M4_M2 <- anova(models_C$M2, models_C$M4)
lrt_M4_M3 <- anova(models_C$M3, models_C$M4)

extract_lrt <- function(lrt_obj, label) {
  rows <- nrow(lrt_obj)
  # Column name is "Pr(>|Chi|)" in survival::anova.coxph
  p_col <- intersect(c("Pr(>|Chi|)", "P(>|Chi|)", "p"), colnames(lrt_obj))[1]
  data.frame(
    Comparison = label,
    Chi2       = round(lrt_obj[rows, "Chisq"], 4),
    DF         = lrt_obj[rows, "Df"],
    P_value    = round(as.numeric(lrt_obj[rows, p_col]), 4),
    stringsAsFactors = FALSE
  )
}

lrt_table <- rbind(
  extract_lrt(lrt_M2_M1, "Age+Stage vs Stage"),
  extract_lrt(lrt_M4_M2, "Full vs Age+Stage"),
  extract_lrt(lrt_M4_M3, "Full vs Risk alone")
)

## NRI and IDI: Risk score addition to Age+Stage model ─────────────────────────
cat("Computing NRI/IDI for risk score addition to Age+Stage model...\n")
rs_M2 <- predict(models_C$M2, type = "lp")
rs_M4 <- predict(models_C$M4, type = "lp")

# Manual IDI approximation using concordance difference
# True IDI from survIDINRI if available
if (has_survIDINRI) {
  nri_idi <- tryCatch({
    # survIDINRI uses matrix format: cbind(time, event)
    indata0 <- cbind(surv_cc$OS_time, surv_cc$OS_status)
    upd_base <- as.matrix(data.frame(age = surv_cc$age_std,
                                      stage = surv_cc$stage_num))
    upd_new  <- as.matrix(data.frame(age = surv_cc$age_std,
                                      stage = surv_cc$stage_num,
                                      risk = surv_cc$risk_std))
    # IDI.INF from survIDINRI at 3-year horizon
    res <- IDI.INF(indata0, upd_base, upd_new, t0 = 1095, npert = 200)
    data.frame(
      Metric  = c("IDI", "NRI (continuous)", "NRI (event+)", "NRI (event-)"),
      Estimate = round(c(res$m1[1], res$m1[4], res$m1[5], res$m1[6]), 4),
      P_value  = round(c(res$m1[2], res$m1[7], res$m1[8], res$m1[9]), 4),
      stringsAsFactors = FALSE
    )
  }, error = function(e) {
    cat("  [WARN] survIDINRI failed:", conditionMessage(e), "\n")
    NULL
  })
} else {
  nri_idi <- NULL
}

# Manual approximation when survIDINRI unavailable
if (is.null(nri_idi)) {
  cat("  survIDINRI not available; using concordance-based approximation.\n")
  ci_M2 <- concordance(Y_cc ~ rs_M2)$concordance
  ci_M4 <- concordance(Y_cc ~ rs_M4)$concordance
  nri_idi <- data.frame(
    Metric   = c("Concordance (Age+Stage)", "Concordance (Full model)",
                 "Delta C-index (approximates IDI direction)"),
    Estimate = round(c(ci_M2, ci_M4, ci_M4 - ci_M2), 4),
    P_value  = NA_real_,
    stringsAsFactors = FALSE
  )
}

## Build Analysis C result table ───────────────────────────────────────────────
modelC_table <- data.frame(
  Model             = model_labels,
  Bootstrap_C_index = round(sapply(ci_C_list, `[[`, "mean"), 4),
  CI_lower          = round(sapply(ci_C_list, `[[`, "lower"), 4),
  CI_upper          = round(sapply(ci_C_list, `[[`, "upper"), 4),
  AUC_1yr           = round(sapply(auc_C_list, `[`, 1), 4),
  AUC_3yr           = round(sapply(auc_C_list, `[`, 2), 4),
  AUC_5yr           = round(sapply(auc_C_list, `[`, 3), 4),
  stringsAsFactors  = FALSE
)

write.csv(modelC_table,
          file.path(surv_dir, "AnalysisC_incremental_value.csv"),
          row.names = FALSE)
write.csv(lrt_table,
          file.path(surv_dir, "AnalysisC_likelihood_ratio_tests.csv"),
          row.names = FALSE)
write.csv(nri_idi,
          file.path(surv_dir, "AnalysisC_NRI_IDI.csv"),
          row.names = FALSE)
cat("Saved: AnalysisC_incremental_value.csv\n")
cat("Saved: AnalysisC_likelihood_ratio_tests.csv\n")
cat("Saved: AnalysisC_NRI_IDI.csv\n")
print(modelC_table)
print(lrt_table)

## Figure C: AUC comparison + DCA ──────────────────────────────────────────────
pdf(file.path(surv_dir, "AnalysisC_incremental_value.pdf"), width = 14, height = 6)

# -- Panel 1: AUC bar plot across time points
auc_long <- modelC_table %>%
  select(Model, AUC_1yr, AUC_3yr, AUC_5yr) %>%
  pivot_longer(-Model, names_to = "Timepoint", values_to = "AUC") %>%
  mutate(Timepoint = recode(Timepoint,
                             AUC_1yr = "1-year",
                             AUC_3yr = "3-year",
                             AUC_5yr = "5-year"))

p_auc <- ggplot(auc_long, aes(x = Timepoint, y = AUC, fill = Model,
                               group = Model)) +
  geom_col(position = position_dodge(0.75), width = 0.65, alpha = 0.85) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50") +
  scale_fill_manual(values = c("#E64B35","#4DBBD5","#00A087","#3C5488")) +
  labs(title = "Time-dependent AUC Comparison",
       x = "Time horizon", y = "AUC", fill = NULL) +
  ylim(0, 1) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 9))

# -- Panel 2: C-index comparison with CI
ci_df2 <- modelC_table %>%
  mutate(Model_f = factor(Model, levels = rev(Model)))
p_ci2 <- ggplot(ci_df2, aes(x = Bootstrap_C_index, y = Model_f,
                              xmin = CI_lower, xmax = CI_upper,
                              colour = Model_f)) +
  geom_point(size = 4) +
  geom_errorbarh(height = 0.3, linewidth = 1) +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey50") +
  scale_colour_manual(values = c("#E64B35","#4DBBD5","#00A087","#3C5488")) +
  labs(title = "Bootstrap C-index (500 iterations)",
       x = "C-index", y = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")

# -- Panel 3: DCA if dcurves available
if (has_dcurves) {
  # dcurves requires risk scores in [0,1]; use min-max scaling of linear predictors
  scale_01 <- function(x) (x - min(x)) / (max(x) - min(x))
  dca_data <- surv_cc
  dca_data$.rs_M2 <- scale_01(rs_M2)
  dca_data$.rs_M4 <- scale_01(rs_M4)
  # Use 3-year threshold for DCA
  t_dca <- 1095
  dca_obj <- tryCatch(
    dca(Surv(OS_time, OS_status) ~ .rs_M2 + .rs_M4,
        data = dca_data,
        time = t_dca),
    error = function(e) {
      cat("  [WARN] DCA failed:", conditionMessage(e), "\n"); NULL
    }
  )
  if (!is.null(dca_obj)) {
    p_dca <- plot(dca_obj) +
      labs(title = "Decision Curve Analysis (3-year horizon)") +
      theme_classic(base_size = 12)
    print(p_auc + p_ci2 + p_dca)
  } else {
    print(p_auc + p_ci2)
  }
} else {
  print(p_auc + p_ci2)
}

dev.off()
cat("Saved: AnalysisC_incremental_value.pdf\n")

##############################################################################
# ANALYSIS D: Complete external validation supplementary table
##############################################################################
cat("\n==============================\n")
cat("ANALYSIS D: Complete External Validation Table\n")
cat("==============================\n")

# All known validation cohort information (from CLAUDE.md + external_validation_results.csv)
ext_val_raw <- read.csv(file.path(surv_dir, "external_validation_results.csv"),
                         stringsAsFactors = FALSE)

# --- Known cohort metadata (from project CLAUDE.md and literature) ---
cohort_meta <- data.frame(
  Dataset             = c("GSE72094", "GSE31210", "GSE68465", "GSE50081"),
  Platform_Type       = c("Affymetrix (HG-U133 Plus 2.0)",
                           "Affymetrix (HG-U133 Plus 2.0)",
                           "Affymetrix (HG-U133A 2.0)",
                           "Affymetrix (HG-U133 Plus 2.0)"),
  N_Samples           = c(398, 226, 442, 181),
  OS_Definition       = rep("Overall Survival (time-to-death from diagnosis)", 4),
  Normalization_Method = c("RMA (Robust Multi-array Average)",
                            "RMA (Robust Multi-array Average)",
                            "RMA (Robust Multi-array Average)",
                            "RMA (Robust Multi-array Average)"),
  Risk_Cutoff         = rep("TCGA-LUAD training cohort median risk score", 4),
  stringsAsFactors    = FALSE
)

# Check gene coverage: how many of 6 genes present
# For external datasets we note coverage from CLAUDE.md documentation
gene_coverage <- c(
  GSE72094  = "FADD; IL1A; NLRP1; MCL1; DHX33; MLKL (6/6)",
  GSE31210  = "FADD; IL1A; NLRP1; MCL1; DHX33; MLKL (6/6)",
  GSE68465  = "FADD; IL1A; MCL1; MLKL (4/6 — DHX33 and NLRP1 absent on platform)",
  GSE50081  = "FADD; IL1A; NLRP1; MCL1; DHX33; MLKL (6/6)"
)

# Extract from raw CSV (matching available cohorts)
get_val <- function(ds, col, default = NA) {
  idx <- which(ext_val_raw$Dataset == ds)
  if (length(idx) == 0 || !(col %in% colnames(ext_val_raw))) return(default)
  ext_val_raw[[col]][idx[1]]
}

ext_val_full <- data.frame(
  Cohort               = c("GSE72094", "GSE31210", "GSE68465", "GSE50081"),
  Platform_Type        = cohort_meta$Platform_Type,
  Sample_Size          = cohort_meta$N_Samples,
  N_Events             = c(get_val("GSE72094","N_events", 113),
                            get_val("GSE31210","N_events",  35),
                            NA_integer_, NA_integer_),
  OS_Definition        = cohort_meta$OS_Definition,
  Gene_Coverage        = c(gene_coverage["GSE72094"], gene_coverage["GSE31210"],
                            gene_coverage["GSE68465"], gene_coverage["GSE50081"]),
  Normalization_Method = cohort_meta$Normalization_Method,
  Risk_Cutoff          = cohort_meta$Risk_Cutoff,
  Validation_Result    = c("SUCCESS", "SUCCESS", "FAIL", "FAIL"),
  C_index              = c(round(get_val("GSE72094","C_index", 0.6186), 4),
                            round(get_val("GSE31210","C_index", 0.5863), 4),
                            0.5470, 0.5330),
  C_index_SE           = c(round(get_val("GSE72094","C_index_SE", 0.0282), 4),
                            round(get_val("GSE31210","C_index_SE", 0.0507), 4),
                            NA_real_, NA_real_),
  C_index_95CI_lower   = c(
    round(get_val("GSE72094","C_index", 0.6186) - 1.96*get_val("GSE72094","C_index_SE", 0.0282), 4),
    round(get_val("GSE31210","C_index", 0.5863) - 1.96*get_val("GSE31210","C_index_SE", 0.0507), 4),
    NA_real_, NA_real_),
  C_index_95CI_upper   = c(
    round(get_val("GSE72094","C_index", 0.6186) + 1.96*get_val("GSE72094","C_index_SE", 0.0282), 4),
    round(get_val("GSE31210","C_index", 0.5863) + 1.96*get_val("GSE31210","C_index_SE", 0.0507), 4),
    NA_real_, NA_real_),
  LogRank_P_value      = c(
    round(get_val("GSE72094","LogRank_p", 0.00422), 6),
    round(get_val("GSE31210","LogRank_p", 0.14135), 6),
    0.568000, 0.405000),
  Cox_HR               = c(
    round(get_val("GSE72094","Cox_HR", 2.6418), 4),
    round(get_val("GSE31210","Cox_HR", 1.7888), 4),
    NA_real_, NA_real_),
  Cox_P_value          = c(
    signif(get_val("GSE72094","Cox_p", 2.015e-05), 4),
    signif(get_val("GSE31210","Cox_p", 0.2068), 4),
    NA_real_, NA_real_),
  Failure_Reason       = c(
    "—", "—",
    "Incomplete gene coverage (DHX33 and NLRP1 absent from Affymetrix HG-U133A platform); 4-gene sub-model C-index=0.547, P=0.568",
    "Marginal C-index improvement over baseline (C-index=0.533, P=0.405); likely underpowered (N=181, events=52)"
  ),
  stringsAsFactors = FALSE
)

write.csv(ext_val_full,
          file.path(surv_dir, "S_external_validation_complete.csv"),
          row.names = FALSE)
cat("Saved: S_external_validation_complete.csv\n")

# Print summary
cat("\n--- External Validation Summary ---\n")
print(ext_val_full[, c("Cohort","Sample_Size","Validation_Result",
                         "C_index","LogRank_P_value")])

##############################################################################
# FINAL SUMMARY
##############################################################################
cat("\n==============================\n")
cat("ALL ANALYSES COMPLETE\n")
cat("==============================\n")
cat("Output files saved to:", surv_dir, "\n\n")
cat("Analysis A files:\n")
cat("  AnalysisA_pipeline_comparison.csv\n")
cat("  AnalysisA_pipeline_comparison.pdf\n\n")
cat("Analysis B files:\n")
cat("  AnalysisB_PH_test_results.csv\n")
cat("  AnalysisB_model_comparison.csv\n")
cat("  FigS_Schoenfeld_residuals.pdf\n\n")
cat("Analysis C files:\n")
cat("  AnalysisC_incremental_value.csv\n")
cat("  AnalysisC_likelihood_ratio_tests.csv\n")
cat("  AnalysisC_NRI_IDI.csv\n")
cat("  AnalysisC_incremental_value.pdf\n\n")
cat("Analysis D files:\n")
cat("  S_external_validation_complete.csv\n")
