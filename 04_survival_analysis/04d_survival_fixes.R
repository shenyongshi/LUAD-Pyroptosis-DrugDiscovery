#!/usr/bin/env Rscript
# ============================================================================
# Step 04d: Comprehensive Survival Analysis Fixes
# Fixes: C3 (PH assumption), C7 (LASSO-Cox), M7 (FDR correction),
#        M1 (additional GEO cohorts), M6 (cross-platform normalization),
#        plus time-dependent AUC and bootstrap C-index CI
# ============================================================================

cat("============================================================\n")
cat("Step 04d: Comprehensive Survival Analysis Fixes\n")
cat("Started:", format(Sys.time()), "\n")
cat("============================================================\n\n")

# --- Install/load packages ---
required_pkgs <- c("survival", "survminer", "ggplot2", "dplyr", "tibble",
                   "glmnet", "timeROC", "GEOquery", "MASS", "gridExtra")

for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (pkg %in% c("GEOquery")) {
      if (!requireNamespace("BiocManager", quietly = TRUE))
        install.packages("BiocManager", repos = "https://cloud.r-project.org")
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    } else {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
  }
}

library(survival)
library(survminer)
library(ggplot2)
library(dplyr)
library(tibble)
library(glmnet)
library(timeROC)
library(GEOquery)
library(MASS)
library(gridExtra)

options(timeout = 1200)

# ============================================================================
# Configuration
# ============================================================================
proj_dir <- "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
out_dir  <- file.path(proj_dir, "04_survival_analysis")
geo_cache <- file.path(proj_dir, "01_data", "GEO_cache")
dir.create(geo_cache, showWarnings = FALSE, recursive = TRUE)

# Load core data
cat("=== Loading core data ===\n")
tpm_df   <- readRDS(file.path(proj_dir, "01_data", "processed", "LUAD_TPM_matrix.rds"))
clinical <- readRDS(file.path(proj_dir, "01_data", "clinical", "LUAD_clinical.rds"))
pyro_genes <- readRDS(file.path(proj_dir, "02_pyroptosis_genes", "pyroptosis_101_genes_annotated.rds"))
cox_model <- readRDS(file.path(out_dir, "cox_stepAIC_model.rds"))
surv_data <- readRDS(file.path(out_dir, "survival_data_with_risk.rds"))

sig_genes <- readLines(file.path(out_dir, "selected_pyroptosis_genes.txt"))
sig_genes <- sig_genes[sig_genes != ""]
cat("Signature genes:", paste(sig_genes, collapse = ", "), "\n")

cox_coefs <- coef(cox_model)
names(cox_coefs) <- gsub("`", "", names(cox_coefs))

# ============================================================================
# FIX C3: Proportional Hazards Assumption Test
# ============================================================================
cat("\n################################################################\n")
cat("# FIX C3: Proportional Hazards Assumption Test\n")
cat("################################################################\n")

# Run cox.zph on the stepAIC model
ph_test <- cox.zph(cox_model)

cat("\n=== PH Test Results ===\n")
print(ph_test)

# Extract results into a data frame
ph_results <- data.frame(
  variable = rownames(ph_test$table),
  chisq = ph_test$table[, "chisq"],
  df = ph_test$table[, "df"],
  p_value = ph_test$table[, "p"],
  PH_violated = ph_test$table[, "p"] < 0.05,
  stringsAsFactors = FALSE
)

write.csv(ph_results, file.path(out_dir, "cox_ph_test_results.csv"), row.names = FALSE)
cat("PH test results saved to cox_ph_test_results.csv\n")

# Generate Schoenfeld residual plots
n_vars <- nrow(ph_test$table) - 1  # exclude GLOBAL
pdf(file.path(out_dir, "Fig_S2_cox_zph.pdf"), width = 10, height = max(6, n_vars * 3))
par(mfrow = c(n_vars, 1))
for (i in seq_len(n_vars)) {
  plot(ph_test[i], main = paste("Schoenfeld Residuals:", rownames(ph_test$table)[i]))
}
dev.off()
cat("Schoenfeld residual plots saved to Fig_S2_cox_zph.pdf\n")

# Report violations
violations <- ph_results %>% filter(PH_violated & variable != "GLOBAL")
if (nrow(violations) > 0) {
  cat("\n*** WARNING: PH assumption violated for:\n")
  print(violations)
  cat("\nInterpretation: Genes with p < 0.05 in cox.zph have time-varying effects.\n")
  cat("Consider stratified Cox models or adding interaction with time (tt() function).\n")
  cat("Time-varying coefficients suggest the hazard ratio changes over follow-up,\n")
  cat("meaning the gene's prognostic effect may weaken or strengthen over time.\n")
} else {
  cat("\nPH assumption is satisfied for all genes (all p >= 0.05). Model is valid.\n")
}

global_ph <- ph_results %>% filter(variable == "GLOBAL")
cat("Global PH test: chisq =", round(global_ph$chisq, 4),
    ", p =", format.pval(global_ph$p_value, digits = 4), "\n")


# ============================================================================
# FIX M7: FDR Correction for Univariate Cox
# ============================================================================
cat("\n################################################################\n")
cat("# FIX M7: FDR Correction for Univariate Cox\n")
cat("################################################################\n")

uni_cox <- read.csv(file.path(out_dir, "univariate_cox_results.csv"), stringsAsFactors = FALSE)
cat("Total genes tested:", nrow(uni_cox), "\n")

# Apply BH FDR correction
uni_cox$p_adj_BH <- p.adjust(uni_cox$p_value, method = "BH")

# Significance comparison
n_sig_raw <- sum(uni_cox$p_value < 0.05)
n_sig_fdr <- sum(uni_cox$p_adj_BH < 0.05)

cat("Genes significant at p < 0.05 (uncorrected):", n_sig_raw, "\n")
cat("Genes significant at padj < 0.05 (BH FDR):", n_sig_fdr, "\n")

# Which genes survive FDR?
sig_before <- uni_cox$gene[uni_cox$p_value < 0.05]
sig_after  <- uni_cox$gene[uni_cox$p_adj_BH < 0.05]
lost_after_fdr <- setdiff(sig_before, sig_after)

cat("\nGenes significant BEFORE FDR (p<0.05):\n  ", paste(sig_before, collapse = ", "), "\n")
cat("Genes significant AFTER FDR (padj<0.05):\n  ", paste(sig_after, collapse = ", "), "\n")
if (length(lost_after_fdr) > 0) {
  cat("Genes LOST after FDR correction:\n  ", paste(lost_after_fdr, collapse = ", "), "\n")
}

# Check if signature genes survive FDR
sig_genes_fdr_status <- data.frame(
  gene = sig_genes,
  in_sig_before_FDR = sig_genes %in% sig_before,
  in_sig_after_FDR = sig_genes %in% sig_after,
  stringsAsFactors = FALSE
)
cat("\nSignature gene FDR status:\n")
print(sig_genes_fdr_status)

write.csv(uni_cox %>% arrange(p_adj_BH),
          file.path(out_dir, "univariate_cox_FDR_corrected.csv"), row.names = FALSE)
cat("FDR-corrected results saved to univariate_cox_FDR_corrected.csv\n")


# ============================================================================
# FIX C7: LASSO-Cox Alternative Gene Selection
# ============================================================================
cat("\n################################################################\n")
cat("# FIX C7: LASSO-Cox Alternative Gene Selection\n")
cat("################################################################\n")

# Prepare data: use all univariate significant genes (uncorrected p < 0.05)
# as input to LASSO, same as what was fed to stepAIC
available_genes <- pyro_genes$gene_symbol[pyro_genes$gene_symbol %in% colnames(surv_data)]
lasso_input_genes <- uni_cox$gene[uni_cox$p_value < 0.05]
lasso_input_genes <- lasso_input_genes[lasso_input_genes %in% colnames(surv_data)]

cat("LASSO input genes (univariate p<0.05):", length(lasso_input_genes), "\n")

# Build matrix
x_mat <- as.matrix(surv_data[, lasso_input_genes, drop = FALSE])
y_surv <- Surv(surv_data$OS_time, surv_data$OS_status)

# Remove rows with NA
complete_idx <- complete.cases(x_mat)
x_mat <- x_mat[complete_idx, ]
y_surv <- y_surv[complete_idx, ]

cat("Samples for LASSO:", nrow(x_mat), "\n")

# 10-fold CV LASSO-Cox
set.seed(42)
cv_fit <- cv.glmnet(x_mat, y_surv, family = "cox", nfolds = 10, alpha = 1)

cat("lambda.min:", cv_fit$lambda.min, "\n")
cat("lambda.1se:", cv_fit$lambda.1se, "\n")

# Extract selected genes at both lambdas
coef_min <- coef(cv_fit, s = "lambda.min")
coef_1se <- coef(cv_fit, s = "lambda.1se")

lasso_genes_min <- rownames(coef_min)[as.numeric(coef_min) != 0]
lasso_genes_1se <- rownames(coef_1se)[as.numeric(coef_1se) != 0]

cat("\nLASSO selected genes (lambda.min):", length(lasso_genes_min), "\n  ",
    paste(lasso_genes_min, collapse = ", "), "\n")
cat("LASSO selected genes (lambda.1se):", length(lasso_genes_1se), "\n  ",
    paste(lasso_genes_1se, collapse = ", "), "\n")

# Compare with stepAIC
cat("\n=== Comparison: LASSO vs StepAIC ===\n")
cat("StepAIC genes:", paste(sig_genes, collapse = ", "), "\n")
cat("Overlap (lambda.min):", paste(intersect(sig_genes, lasso_genes_min), collapse = ", "), "\n")
cat("Overlap (lambda.1se):", paste(intersect(sig_genes, lasso_genes_1se), collapse = ", "), "\n")
cat("In StepAIC only:", paste(setdiff(sig_genes, lasso_genes_min), collapse = ", "), "\n")
cat("In LASSO(min) only:", paste(setdiff(lasso_genes_min, sig_genes), collapse = ", "), "\n")

# Calculate C-index for LASSO model using lambda.1se (more parsimonious)
lasso_use_genes <- if (length(lasso_genes_1se) >= 2) lasso_genes_1se else lasso_genes_min
lasso_use_lambda <- if (length(lasso_genes_1se) >= 2) "lambda.1se" else "lambda.min"

# Risk score from LASSO
lasso_risk <- predict(cv_fit, newx = x_mat, s = lasso_use_lambda, type = "link")
lasso_cox <- coxph(y_surv ~ lasso_risk)
lasso_c_index <- summary(lasso_cox)$concordance[1]
cat("\nLASSO C-index (", lasso_use_lambda, "):", round(lasso_c_index, 4), "\n")
cat("StepAIC C-index:", round(summary(cox_model)$concordance[1], 4), "\n")

# --- Fig_S3a: CV curve ---
pdf(file.path(out_dir, "Fig_S3a_lasso_cv.pdf"), width = 8, height = 6)
plot(cv_fit, main = "LASSO-Cox 10-Fold Cross-Validation")
abline(v = log(cv_fit$lambda.min), col = "red", lty = 2)
abline(v = log(cv_fit$lambda.1se), col = "blue", lty = 2)
legend("topleft",
       legend = c(paste0("lambda.min = ", round(cv_fit$lambda.min, 5)),
                  paste0("lambda.1se = ", round(cv_fit$lambda.1se, 5))),
       col = c("red", "blue"), lty = 2, bty = "n")
dev.off()
cat("Saved Fig_S3a_lasso_cv.pdf\n")

# --- Fig_S3b: Coefficient path ---
pdf(file.path(out_dir, "Fig_S3b_lasso_coefficients.pdf"), width = 8, height = 6)
plot(cv_fit$glmnet.fit, xvar = "lambda", label = TRUE,
     main = "LASSO-Cox Coefficient Paths")
abline(v = log(cv_fit$lambda.min), col = "red", lty = 2)
abline(v = log(cv_fit$lambda.1se), col = "blue", lty = 2)
dev.off()
cat("Saved Fig_S3b_lasso_coefficients.pdf\n")

# --- Fig_S3c: KM survival curve for LASSO model ---
surv_data_lasso <- surv_data[complete_idx, ]
surv_data_lasso$lasso_risk <- as.numeric(lasso_risk)
surv_data_lasso$lasso_group <- factor(
  ifelse(surv_data_lasso$lasso_risk > median(surv_data_lasso$lasso_risk),
         "High Risk", "Low Risk"),
  levels = c("High Risk", "Low Risk")
)

km_lasso <- survfit(Surv(OS_time, OS_status) ~ lasso_group, data = surv_data_lasso)

pdf(file.path(out_dir, "Fig_S3c_lasso_KM.pdf"), width = 8, height = 7)
p_lasso_km <- ggsurvplot(
  km_lasso,
  data = surv_data_lasso,
  pval = TRUE,
  pval.method = TRUE,
  risk.table = TRUE,
  risk.table.col = "strata",
  palette = c("#E74C3C", "#3498DB"),
  legend.labs = c("High Risk", "Low Risk"),
  xlab = "Time (Days)",
  ylab = "Overall Survival Probability",
  title = paste0("LASSO-Cox Risk Stratification (", lasso_use_lambda,
                 ", ", length(lasso_use_genes), " genes, C-index=",
                 round(lasso_c_index, 3), ")"),
  ggtheme = theme_minimal(),
  font.main = c(13, "bold"),
  surv.median.line = "hv"
)
print(p_lasso_km)
dev.off()
cat("Saved Fig_S3c_lasso_KM.pdf\n")

# Save LASSO results
lasso_coef_df <- data.frame(
  gene = rownames(coef_min),
  coef_lambda_min = as.numeric(coef_min),
  coef_lambda_1se = as.numeric(coef_1se),
  selected_min = as.numeric(coef_min) != 0,
  selected_1se = as.numeric(coef_1se) != 0,
  stringsAsFactors = FALSE
)
lasso_coef_df <- lasso_coef_df %>% arrange(desc(abs(coef_lambda_min)))

write.csv(lasso_coef_df, file.path(out_dir, "lasso_cox_results.csv"), row.names = FALSE)
writeLines(lasso_use_genes, file.path(out_dir, "lasso_selected_genes.txt"))
cat("Saved lasso_cox_results.csv and lasso_selected_genes.txt\n")


# ============================================================================
# Time-dependent AUC (timeROC) at 1, 3, 5 years
# ============================================================================
cat("\n################################################################\n")
cat("# Time-dependent AUC (timeROC)\n")
cat("################################################################\n")

# Use the stepAIC risk score
risk_score_vec <- surv_data$risk_score
os_time_days <- surv_data$OS_time
os_status <- surv_data$OS_status

# Define time points: 1, 3, 5 years in days
time_points <- c(365.25, 365.25 * 3, 365.25 * 5)
time_labels <- c("1-year", "3-year", "5-year")

# Check max follow-up
max_fu <- max(os_time_days, na.rm = TRUE)
cat("Max follow-up:", round(max_fu), "days (", round(max_fu / 365.25, 1), "years)\n")

# Only use time points within follow-up range
valid_tp <- time_points[time_points <= max_fu * 0.95]
valid_labels <- time_labels[time_points <= max_fu * 0.95]

if (length(valid_tp) > 0) {
  troc <- timeROC(
    T = os_time_days,
    delta = os_status,
    marker = risk_score_vec,
    cause = 1,
    times = valid_tp,
    iid = TRUE
  )

  cat("\n=== Time-dependent AUC ===\n")
  for (i in seq_along(valid_tp)) {
    auc_val <- troc$AUC[i]
    # Confidence interval
    auc_se <- troc$inference$vect_sd_1[i]
    ci_lower <- auc_val - 1.96 * auc_se
    ci_upper <- auc_val + 1.96 * auc_se
    cat(valid_labels[i], "AUC:", round(auc_val, 4),
        "(95% CI:", round(ci_lower, 4), "-", round(ci_upper, 4), ")\n")
  }

  # Plot time-dependent ROC
  pdf(file.path(out_dir, "Fig_S4_timeROC.pdf"), width = 8, height = 7)
  colors <- c("#E74C3C", "#27AE60", "#2980B9")[seq_along(valid_tp)]

  plot(troc, time = valid_tp[1], col = colors[1], lwd = 2,
       title = "Time-Dependent ROC Curves (StepAIC Model)")
  if (length(valid_tp) >= 2) {
    for (i in 2:length(valid_tp)) {
      plot(troc, time = valid_tp[i], col = colors[i], lwd = 2, add = TRUE)
    }
  }

  legend_text <- sapply(seq_along(valid_tp), function(i) {
    paste0(valid_labels[i], " AUC = ", round(troc$AUC[i], 3))
  })
  legend("bottomright", legend = legend_text, col = colors[seq_along(valid_tp)],
         lwd = 2, bty = "n", cex = 1.1)

  dev.off()
  cat("Saved Fig_S4_timeROC.pdf\n")
} else {
  cat("WARNING: Follow-up too short for time-dependent AUC analysis.\n")
}


# ============================================================================
# Bootstrap 95% CI for C-index (1000 iterations)
# ============================================================================
cat("\n################################################################\n")
cat("# Bootstrap 95% CI for C-index\n")
cat("################################################################\n")

set.seed(123)
n_boot <- 1000
c_indices_boot <- numeric(n_boot)

# Prepare complete data for bootstrapping
boot_data <- surv_data %>% filter(!is.na(OS_time) & OS_time > 0 & !is.na(OS_status))
n_samples <- nrow(boot_data)

cat("Running", n_boot, "bootstrap iterations...\n")
for (b in seq_len(n_boot)) {
  boot_idx <- sample(seq_len(n_samples), n_samples, replace = TRUE)
  boot_df <- boot_data[boot_idx, ]

  tryCatch({
    boot_fit <- coxph(
      as.formula(paste0("Surv(OS_time, OS_status) ~ ",
                        paste0("`", sig_genes, "`", collapse = " + "))),
      data = boot_df
    )
    c_indices_boot[b] <- summary(boot_fit)$concordance[1]
  }, error = function(e) {
    c_indices_boot[b] <<- NA
  })
}

c_indices_valid <- c_indices_boot[!is.na(c_indices_boot)]
c_index_original <- summary(cox_model)$concordance[1]
ci_lower <- quantile(c_indices_valid, 0.025)
ci_upper <- quantile(c_indices_valid, 0.975)

cat("Original C-index:", round(c_index_original, 4), "\n")
cat("Bootstrap 95% CI:", round(ci_lower, 4), "-", round(ci_upper, 4), "\n")
cat("Bootstrap mean:", round(mean(c_indices_valid), 4), "\n")
cat("Bootstrap SE:", round(sd(c_indices_valid), 4), "\n")
cat("Valid bootstrap iterations:", length(c_indices_valid), "/", n_boot, "\n")


# ============================================================================
# FIX M6 + M1: Cross-Platform Normalization & Additional GEO Validation
# ============================================================================
cat("\n################################################################\n")
cat("# FIX M6 + M1: Cross-Platform Normalization & GEO Validation\n")
cat("################################################################\n")

# --- Helper functions (reused from 04b with rank normalization added) ---

download_geo <- function(gse_id, destdir, max_retries = 3) {
  for (attempt in 1:max_retries) {
    cat("  Download attempt", attempt, "for", gse_id, "...\n")
    result <- tryCatch({
      gse <- getGEO(gse_id, destdir = destdir, GSEMatrix = TRUE, AnnotGPL = FALSE)
      gse[[1]]
    }, error = function(e) {
      cat("  Attempt", attempt, "failed:", e$message, "\n")
      Sys.sleep(5)
      NULL
    })
    if (!is.null(result)) return(result)
  }
  stop("Failed to download ", gse_id, " after ", max_retries, " attempts")
}

get_probe_gene_map <- function(eset, gpl_id = NULL) {
  fdata <- fData(eset)
  gene_col <- NULL
  for (candidate in c("Gene Symbol", "Gene symbol", "gene_symbol", "GENE_SYMBOL",
                       "Symbol", "Gene.Symbol", "GENE", "gene.symbol",
                       "Gene_Symbol", "ORF")) {
    if (candidate %in% colnames(fdata)) {
      gene_col <- candidate
      break
    }
  }
  if (is.null(gene_col)) {
    idx <- grep("gene.*symbol|^symbol$", colnames(fdata), ignore.case = TRUE)
    if (length(idx) > 0) gene_col <- colnames(fdata)[idx[1]]
  }
  if (!is.null(gene_col) && sum(!is.na(fdata[[gene_col]]) & fdata[[gene_col]] != "") > 100) {
    cat("  Using fData column:", gene_col, "\n")
    return(data.frame(probe = rownames(fdata), gene = as.character(fdata[[gene_col]]),
                      stringsAsFactors = FALSE))
  }
  if (is.null(gpl_id)) gpl_id <- annotation(eset)
  cat("  Downloading GPL annotation:", gpl_id, "\n")
  gpl <- tryCatch(getGEO(gpl_id, destdir = geo_cache), error = function(e) NULL)
  if (!is.null(gpl)) {
    gpl_table <- Table(gpl)
    for (candidate in c("Gene Symbol", "Gene symbol", "gene_symbol", "GENE_SYMBOL",
                         "Symbol", "Gene.Symbol", "GENE", "ORF", "gene_assignment")) {
      if (candidate %in% colnames(gpl_table)) { gene_col <- candidate; break }
    }
    if (is.null(gene_col)) {
      idx <- grep("gene.*symbol|^symbol$|gene.assign", colnames(gpl_table), ignore.case = TRUE)
      if (length(idx) > 0) gene_col <- colnames(gpl_table)[idx[1]]
    }
    if (!is.null(gene_col)) {
      id_col <- ifelse("ID" %in% colnames(gpl_table), "ID", colnames(gpl_table)[1])
      return(data.frame(probe = as.character(gpl_table[[id_col]]),
                        gene = as.character(gpl_table[[gene_col]]),
                        stringsAsFactors = FALSE))
    }
  }
  stop("Could not find probe-to-gene mapping")
}

map_sig_genes <- function(expr_mat, probe_gene_map) {
  pg <- probe_gene_map[!is.na(probe_gene_map$gene) & probe_gene_map$gene != "", ]
  expanded <- do.call(rbind, lapply(seq_len(nrow(pg)), function(i) {
    genes <- unlist(strsplit(pg$gene[i], " *///? *"))
    data.frame(probe = pg$probe[i], gene = trimws(genes), stringsAsFactors = FALSE)
  }))
  sig_probes <- expanded[expanded$gene %in% sig_genes & expanded$probe %in% rownames(expr_mat), ]
  cat("  Probes found per gene:\n")
  if (nrow(sig_probes) > 0) print(table(sig_probes$gene))
  if (nrow(sig_probes) == 0) stop("No probes found for signature genes")
  sig_probes$mean_expr <- sapply(sig_probes$probe, function(p) mean(expr_mat[p, ], na.rm = TRUE))
  best <- sig_probes %>% group_by(gene) %>% slice_max(mean_expr, n = 1, with_ties = FALSE) %>% ungroup()
  gene_expr <- matrix(NA, nrow = nrow(best), ncol = ncol(expr_mat))
  rownames(gene_expr) <- best$gene
  colnames(gene_expr) <- colnames(expr_mat)
  for (i in seq_len(nrow(best))) gene_expr[best$gene[i], ] <- expr_mat[best$probe[i], ]
  max_val <- max(gene_expr, na.rm = TRUE)
  if (max_val > 30) {
    cat("  Applying log2(x+1) transform (max =", max_val, ")\n")
    gene_expr <- log2(gene_expr + 1)
  } else {
    cat("  Data already log-scale (max =", round(max_val, 2), ")\n")
  }
  return(gene_expr)
}

# Rank-based normalization: convert to percentile ranks within each dataset
rank_normalize <- function(expr_mat) {
  # For each gene (row), convert to percentile ranks across samples
  ranked <- t(apply(expr_mat, 1, function(x) {
    r <- rank(x, na.last = "keep", ties.method = "average")
    r / (sum(!is.na(x)) + 1)  # percentile rank in (0, 1)
  }))
  colnames(ranked) <- colnames(expr_mat)
  return(ranked)
}

# Extract survival data from pData
extract_survival <- function(pdata, gse_id) {
  cat("  Extracting survival data for", gse_id, "...\n")
  surv_time <- NULL
  surv_event <- NULL
  time_unit <- "days"

  if (gse_id == "GSE72094") {
    for (cn in colnames(pdata)) {
      cn_lower <- tolower(cn)
      vals <- as.character(pdata[[cn]])
      if (grepl("month", cn_lower) && grepl("os|overall|survival|time", cn_lower)) {
        surv_time <- as.numeric(vals); time_unit <- "months"
      } else if (grepl("day", cn_lower) && grepl("os|overall|survival|time", cn_lower)) {
        surv_time <- as.numeric(vals); time_unit <- "days"
      }
      if (grepl("status|vital|dead|alive|event", cn_lower) && !grepl("smoking|mutation|egfr|kras", cn_lower)) {
        if (length(unique(vals[!is.na(vals)])) <= 5) surv_event <- vals
      }
    }
    if (is.null(surv_time) || is.null(surv_event)) {
      for (cn in colnames(pdata)) {
        vals <- as.character(pdata[[cn]])
        if (is.null(surv_time) && any(grepl("os|survival|month|time", vals, ignore.case = TRUE))) {
          parsed <- gsub(".*:\\s*", "", vals)
          num_parsed <- suppressWarnings(as.numeric(parsed))
          if (sum(!is.na(num_parsed)) > nrow(pdata) * 0.5) {
            surv_time <- num_parsed
            if (any(grepl("month", vals, ignore.case = TRUE))) time_unit <- "months"
            if (any(grepl("year", vals, ignore.case = TRUE))) time_unit <- "years"
          }
        }
        if (is.null(surv_event) && any(grepl("status|vital|dead|alive|death|event", vals, ignore.case = TRUE))) {
          parsed <- gsub(".*:\\s*", "", vals)
          if (length(unique(parsed[!is.na(parsed)])) <= 5) surv_event <- parsed
        }
      }
    }
  } else if (gse_id == "GSE31210") {
    if ("days before death/censor:ch1" %in% colnames(pdata)) {
      surv_time <- suppressWarnings(as.numeric(as.character(pdata[["days before death/censor:ch1"]])))
      time_unit <- "days"
    }
    if ("death:ch1" %in% colnames(pdata)) surv_event <- as.character(pdata[["death:ch1"]])
  } else if (gse_id == "GSE68465") {
    # GSE68465 uses specific column names:
    #   months_to_last_contact_or_death:ch1 (with "--" for missing)
    #   vital_status:ch1 (Alive/Dead)
    if ("months_to_last_contact_or_death:ch1" %in% colnames(pdata)) {
      raw_time <- as.character(pdata[["months_to_last_contact_or_death:ch1"]])
      raw_time[raw_time == "--" | raw_time == ""] <- NA
      surv_time <- suppressWarnings(as.numeric(raw_time))
      time_unit <- "months"
      cat("  -> Time column: months_to_last_contact_or_death:ch1 (months)\n")
    }
    if ("vital_status:ch1" %in% colnames(pdata)) {
      surv_event <- as.character(pdata[["vital_status:ch1"]])
      cat("  -> Event column: vital_status:ch1, values:", paste(unique(surv_event), collapse=", "), "\n")
    }
    # Also check characteristics_ch1 columns as fallback
    if (is.null(surv_time)) {
      for (cn in colnames(pdata)) {
        vals <- as.character(pdata[[cn]])
        if (any(grepl("months_to_last_contact_or_death", vals, ignore.case = TRUE))) {
          parsed <- gsub(".*:\\s*", "", vals)
          parsed[parsed == "--" | parsed == ""] <- NA
          num_parsed <- suppressWarnings(as.numeric(parsed))
          if (sum(!is.na(num_parsed)) > nrow(pdata) * 0.3) {
            surv_time <- num_parsed; time_unit <- "months"
            cat("  -> Embedded time in:", cn, "\n")
          }
        }
      }
    }
    if (is.null(surv_event)) {
      for (cn in colnames(pdata)) {
        vals <- as.character(pdata[[cn]])
        if (any(grepl("vital_status", vals, ignore.case = TRUE))) {
          parsed <- gsub(".*:\\s*", "", vals)
          if (length(unique(parsed[!is.na(parsed)])) <= 5) {
            surv_event <- parsed
            cat("  -> Embedded event in:", cn, "\n")
          }
        }
      }
    }
  } else if (gse_id == "GSE50081") {
    # GSE50081: "survival time:ch1" (in years), "status:ch1" (dead/alive)
    if ("survival time:ch1" %in% colnames(pdata)) {
      surv_time <- suppressWarnings(as.numeric(as.character(pdata[["survival time:ch1"]])))
      time_unit <- "years"
      cat("  -> Time column: survival time:ch1 (years)\n")
    }
    if ("status:ch1" %in% colnames(pdata)) {
      surv_event <- as.character(pdata[["status:ch1"]])
      cat("  -> Event column: status:ch1, values:", paste(unique(surv_event), collapse = ", "), "\n")
    }
    # Fallback: search in characteristics_ch1.* columns
    if (is.null(surv_time)) {
      for (cn in colnames(pdata)) {
        vals <- as.character(pdata[[cn]])
        if (any(grepl("survival time:", vals, ignore.case = TRUE))) {
          parsed <- gsub(".*:\\s*", "", vals)
          num_parsed <- suppressWarnings(as.numeric(parsed))
          if (sum(!is.na(num_parsed)) > nrow(pdata) * 0.3) {
            surv_time <- num_parsed; time_unit <- "years"
            cat("  -> Embedded time in:", cn, "(years)\n")
          }
        }
      }
    }
    if (is.null(surv_event)) {
      for (cn in colnames(pdata)) {
        vals <- as.character(pdata[[cn]])
        if (any(grepl("^status:", vals, ignore.case = TRUE))) {
          parsed <- gsub(".*:\\s*", "", vals)
          if (length(unique(parsed[!is.na(parsed)])) <= 5) {
            surv_event <- parsed
            cat("  -> Embedded event in:", cn, "\n")
          }
        }
      }
    }
  }

  # Convert event to 0/1
  if (!is.null(surv_event)) {
    evt_char <- tolower(trimws(as.character(surv_event)))
    surv_event_num <- case_when(
      evt_char %in% c("1", "dead", "deceased", "death", "yes", "true") ~ 1L,
      evt_char %in% c("0", "alive", "living", "no", "false", "censored") ~ 0L,
      grepl("^[01]$", evt_char) ~ as.integer(evt_char),
      TRUE ~ NA_integer_
    )
  } else {
    surv_event_num <- rep(NA_integer_, nrow(pdata))
  }

  if (is.null(surv_time)) surv_time <- rep(NA_real_, nrow(pdata))
  if (time_unit == "months") surv_time <- surv_time * 30.44
  if (time_unit == "years") surv_time <- surv_time * 365.25

  cat("  Survival summary: time range [",
      round(min(surv_time, na.rm = TRUE)), "-", round(max(surv_time, na.rm = TRUE)),
      "] days, events:", sum(surv_event_num == 1, na.rm = TRUE),
      ", censored:", sum(surv_event_num == 0, na.rm = TRUE),
      ", NA:", sum(is.na(surv_event_num) | is.na(surv_time)), "\n")

  return(list(time = surv_time, event = surv_event_num))
}

# ---- Step 1: Rank-normalize TCGA training data and re-derive coefficients ----
cat("\n=== Rank-normalizing TCGA training data ===\n")

# Build TCGA expression matrix for signature genes
tcga_expr_sig <- t(surv_data[, sig_genes, drop = FALSE])
tcga_ranked <- rank_normalize(tcga_expr_sig)

cat("TCGA rank-normalized expression range: [",
    round(min(tcga_ranked, na.rm = TRUE), 4), ",",
    round(max(tcga_ranked, na.rm = TRUE), 4), "]\n")

# Refit Cox model on rank-transformed TCGA data
tcga_rank_df <- as.data.frame(t(tcga_ranked))
tcga_rank_df$OS_time <- surv_data$OS_time
tcga_rank_df$OS_status <- surv_data$OS_status

formula_rank <- as.formula(paste0("Surv(OS_time, OS_status) ~ ",
                                   paste0("`", sig_genes, "`", collapse = " + ")))
cox_rank_tcga <- coxph(formula_rank, data = tcga_rank_df)
rank_coefs <- coef(cox_rank_tcga)
names(rank_coefs) <- gsub("`", "", names(rank_coefs))

cat("Rank-based Cox coefficients:\n")
print(round(rank_coefs, 4))
cat("Rank-based C-index:", round(summary(cox_rank_tcga)$concordance[1], 4), "\n")

# ---- Step 2: Process all 4 GEO cohorts with rank normalization ----

geo_datasets <- list(
  list(id = "GSE72094", desc = "LUAD (Affymetrix)"),
  list(id = "GSE31210", desc = "LUAD Stage I-II"),
  list(id = "GSE68465", desc = "LUAD (Affymetrix U133A, n~443)"),
  list(id = "GSE50081", desc = "NSCLC (Affymetrix)")
)

validation_results_all <- list()

for (ds in geo_datasets) {
  gse_id <- ds$id
  cat("\n====================================================================\n")
  cat("Processing:", gse_id, "-", ds$desc, "\n")
  cat("====================================================================\n")

  result <- tryCatch({
    eset <- download_geo(gse_id, geo_cache)
    pg_map <- get_probe_gene_map(eset)
    gene_expr <- map_sig_genes(exprs(eset), pg_map)

    avail_genes <- intersect(sig_genes, rownames(gene_expr))
    cat("  Available signature genes:", paste(avail_genes, collapse = ", "), "\n")

    # Rank normalize GEO expression
    gene_expr_ranked <- rank_normalize(gene_expr)
    cat("  GEO rank-normalized range: [",
        round(min(gene_expr_ranked, na.rm = TRUE), 4), ",",
        round(max(gene_expr_ranked, na.rm = TRUE), 4), "]\n")

    # Extract survival
    pdata <- pData(eset)
    surv <- extract_survival(pdata, gse_id)

    # Build validation dataframe with rank-normalized expression
    val_df <- data.frame(
      sample = colnames(gene_expr_ranked),
      OS_time = surv$time,
      OS_status = surv$event,
      stringsAsFactors = FALSE
    )
    for (g in avail_genes) val_df[[g]] <- gene_expr_ranked[g, ]
    val_df <- val_df %>% filter(!is.na(OS_time) & !is.na(OS_status) & OS_time > 0)

    cat("  Valid samples:", nrow(val_df), "| Events:", sum(val_df$OS_status == 1),
        "| Censored:", sum(val_df$OS_status == 0), "\n")

    if (nrow(val_df) < 20) stop("Too few valid samples")
    if (sum(val_df$OS_status == 1) < 5) stop("Too few events")

    # Calculate risk score using rank-based TCGA coefficients
    coefs_use <- rank_coefs[names(rank_coefs) %in% avail_genes]
    risk_score <- rep(0, nrow(val_df))
    for (g in names(coefs_use)) risk_score <- risk_score + coefs_use[g] * val_df[[g]]

    val_df$risk_score <- risk_score
    val_df$risk_group <- factor(
      ifelse(risk_score > median(risk_score), "High Risk", "Low Risk"),
      levels = c("High Risk", "Low Risk")
    )

    # KM + log-rank
    km_fit <- survfit(Surv(OS_time, OS_status) ~ risk_group, data = val_df)
    logrank <- survdiff(Surv(OS_time, OS_status) ~ risk_group, data = val_df)
    logrank_p <- 1 - pchisq(logrank$chisq, df = 1)

    # C-index
    cox_val <- coxph(Surv(OS_time, OS_status) ~ risk_score, data = val_df)
    c_idx <- summary(cox_val)$concordance[1]
    c_idx_se <- summary(cox_val)$concordance[2]

    cat("  Log-rank p =", format.pval(logrank_p, digits = 3), "\n")
    cat("  C-index =", round(c_idx, 4), "(SE:", round(c_idx_se, 4), ")\n")

    list(
      gse_id = gse_id,
      desc = ds$desc,
      val_df = val_df,
      km_fit = km_fit,
      logrank_p = logrank_p,
      c_index = c_idx,
      c_index_se = c_idx_se,
      cox_val = cox_val,
      n_total = nrow(val_df),
      n_events = sum(val_df$OS_status == 1),
      genes_used = avail_genes
    )
  }, error = function(e) {
    cat("  ERROR processing", gse_id, ":", e$message, "\n")
    NULL
  })

  if (!is.null(result)) validation_results_all[[gse_id]] <- result
}

# ---- Generate 2x2 panel figure: Fig_S1_external_validation_all.pdf ----
cat("\n=== Generating combined validation KM figure ===\n")

valid_results <- validation_results_all[!sapply(validation_results_all, is.null)]

if (length(valid_results) > 0) {
  n_panels <- length(valid_results)
  panel_labels <- c("A", "B", "C", "D")

  pdf(file.path(out_dir, "Fig_S1_external_validation_all.pdf"),
      width = 16, height = 7 * ceiling(n_panels / 2))

  # Use a grid layout
  par(mfrow = c(ceiling(n_panels / 2), 2))

  plot_list <- list()
  for (i in seq_along(valid_results)) {
    res <- valid_results[[i]]
    annot_text <- paste0("C-index = ", round(res$c_index, 3),
                         " (SE = ", round(res$c_index_se, 3), ")")
    p <- ggsurvplot(
      res$km_fit,
      data = res$val_df,
      pval = TRUE,
      pval.method = TRUE,
      risk.table = TRUE,
      risk.table.col = "strata",
      risk.table.height = 0.25,
      palette = c("#E74C3C", "#3498DB"),
      legend.labs = c("High Risk", "Low Risk"),
      xlab = "Time (Days)",
      ylab = "Overall Survival",
      title = paste0(panel_labels[i], ". ", res$gse_id,
                     " (n=", res$n_total, ", events=", res$n_events, ")"),
      subtitle = paste0("Rank-normalized cross-platform validation | ", annot_text),
      ggtheme = theme_minimal() +
        theme(plot.title = element_text(face = "bold", size = 12)),
      surv.median.line = "hv",
      conf.int = FALSE
    )
    print(p)
  }
  dev.off()
  cat("Saved Fig_S1_external_validation_all.pdf\n")
}

# ---- Save corrected validation results ----
val_summary <- data.frame(
  Dataset = character(),
  Platform = character(),
  Description = character(),
  N_total = integer(),
  N_events = integer(),
  Genes_used = character(),
  N_genes = integer(),
  C_index = numeric(),
  C_index_SE = numeric(),
  LogRank_p = numeric(),
  Cox_HR = numeric(),
  Cox_p = numeric(),
  Normalization = character(),
  stringsAsFactors = FALSE
)

for (res in valid_results) {
  val_summary <- rbind(val_summary, data.frame(
    Dataset = res$gse_id,
    Platform = "Affymetrix",
    Description = res$desc,
    N_total = res$n_total,
    N_events = res$n_events,
    Genes_used = paste(res$genes_used, collapse = "; "),
    N_genes = length(res$genes_used),
    C_index = round(res$c_index, 4),
    C_index_SE = round(res$c_index_se, 4),
    LogRank_p = res$logrank_p,
    Cox_HR = round(exp(coef(res$cox_val)), 4),
    Cox_p = summary(res$cox_val)$coefficients[1, 5],
    Normalization = "Rank-based percentile",
    stringsAsFactors = FALSE
  ))
}

# Add TCGA training for reference
val_summary <- rbind(val_summary, data.frame(
  Dataset = "TCGA-LUAD (Training, rank)",
  Platform = "RNA-seq",
  Description = "TCGA LUAD training cohort (rank-normalized)",
  N_total = nrow(tcga_rank_df),
  N_events = sum(tcga_rank_df$OS_status == 1),
  Genes_used = paste(sig_genes, collapse = "; "),
  N_genes = length(sig_genes),
  C_index = round(summary(cox_rank_tcga)$concordance[1], 4),
  C_index_SE = round(summary(cox_rank_tcga)$concordance[2], 4),
  LogRank_p = NA,
  Cox_HR = NA,
  Cox_p = NA,
  Normalization = "Rank-based percentile",
  stringsAsFactors = FALSE
))

write.csv(val_summary, file.path(out_dir, "external_validation_corrected.csv"),
          row.names = FALSE)
cat("Saved external_validation_corrected.csv\n")

cat("\n=== Corrected Validation Summary ===\n")
print(val_summary[, c("Dataset", "N_total", "N_events", "C_index", "LogRank_p", "Normalization")])


# ============================================================================
# Final Summary
# ============================================================================
cat("\n################################################################\n")
cat("# FINAL SUMMARY\n")
cat("################################################################\n\n")

cat("Fix C3 (PH Assumption):\n")
cat("  Global PH test p =", format.pval(global_ph$p_value, digits = 4), "\n")
if (nrow(violations) > 0) {
  cat("  Violated genes:", paste(violations$variable, collapse = ", "), "\n")
} else {
  cat("  All genes pass PH assumption.\n")
}

cat("\nFix M7 (FDR Correction):\n")
cat("  Raw significant:", n_sig_raw, "-> FDR significant:", n_sig_fdr, "\n")

cat("\nFix C7 (LASSO-Cox):\n")
cat("  LASSO genes (", lasso_use_lambda, "):", paste(lasso_use_genes, collapse = ", "), "\n")
cat("  LASSO C-index:", round(lasso_c_index, 4),
    "vs StepAIC C-index:", round(c_index_original, 4), "\n")

cat("\nBootstrap C-index 95% CI:",
    round(ci_lower, 4), "-", round(ci_upper, 4), "\n")

if (exists("troc") && length(valid_tp) > 0) {
  cat("\nTime-dependent AUC:\n")
  for (i in seq_along(valid_tp)) {
    cat("  ", valid_labels[i], ":", round(troc$AUC[i], 4), "\n")
  }
}

cat("\nFix M1+M6 (GEO Validation with rank normalization):\n")
for (res in valid_results) {
  cat("  ", res$gse_id, ": n=", res$n_total, ", C-index=", round(res$c_index, 4),
      ", log-rank p=", format.pval(res$logrank_p, digits = 3), "\n")
}

cat("\n=== Output Files ===\n")
output_files <- c(
  "cox_ph_test_results.csv",
  "Fig_S2_cox_zph.pdf",
  "univariate_cox_FDR_corrected.csv",
  "lasso_cox_results.csv",
  "lasso_selected_genes.txt",
  "Fig_S3a_lasso_cv.pdf",
  "Fig_S3b_lasso_coefficients.pdf",
  "Fig_S3c_lasso_KM.pdf",
  "Fig_S4_timeROC.pdf",
  "Fig_S1_external_validation_all.pdf",
  "external_validation_corrected.csv"
)
for (f in output_files) {
  full_path <- file.path(out_dir, f)
  exists_flag <- file.exists(full_path)
  cat("  [", ifelse(exists_flag, "OK", "MISSING"), "]", f, "\n")
}

# ============================================================================
# sessionInfo
# ============================================================================
cat("\n=== sessionInfo() ===\n")
print(sessionInfo())

cat("\n=== Step 04d COMPLETED ===\n")
cat("Finished:", format(Sys.time()), "\n")
