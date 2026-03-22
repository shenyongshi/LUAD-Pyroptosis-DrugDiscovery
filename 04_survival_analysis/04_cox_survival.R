#!/usr/bin/env Rscript
# ============================================================================
# Step 04: Cox回归 + AIC筛选核心焦亡预后基因 + K-M生存分析
# 对应原文: Fig.2e (森林图), Fig.2f (K-M曲线)
# ============================================================================

library(survival)
library(survminer)
library(ggplot2)
library(dplyr)
library(tibble)
library(MASS)
library(glmnet)

proj_dir <- "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
out_dir  <- file.path(proj_dir, "04_survival_analysis")
qc_dir   <- file.path(proj_dir, "QC")

# ============================================================================
# 1. 加载数据
# ============================================================================
cat("=== Loading data ===\n")

tpm_df   <- readRDS(file.path(proj_dir, "01_data", "processed", "LUAD_TPM_matrix.rds"))
clinical <- readRDS(file.path(proj_dir, "01_data", "clinical", "LUAD_clinical.rds"))
pyro_genes <- readRDS(file.path(proj_dir, "02_pyroptosis_genes", "pyroptosis_101_genes_annotated.rds"))

# 获取焦亡基因在TPM矩阵中的表达
available_genes <- pyro_genes$gene_symbol[pyro_genes$gene_symbol %in% rownames(tpm_df)]
cat("Available pyroptosis genes for survival:", length(available_genes), "\n")

# ============================================================================
# 2. 构建生存分析数据框
# ============================================================================
cat("\n=== Building survival dataframe ===\n")

# 匹配临床样本和表达样本
tumor_barcodes <- clinical$barcode
common_barcodes <- intersect(tumor_barcodes, colnames(tpm_df))
cat("Patients with both expression and survival data:", length(common_barcodes), "\n")

# 提取焦亡基因的TPM表达
pyro_expr <- t(tpm_df[available_genes, common_barcodes])
pyro_expr <- log2(pyro_expr + 1)  # log2(TPM+1)
pyro_expr_df <- as.data.frame(pyro_expr)
pyro_expr_df$barcode <- rownames(pyro_expr_df)

# 合并临床数据
surv_data <- clinical %>%
  filter(barcode %in% common_barcodes) %>%
  left_join(pyro_expr_df, by = "barcode") %>%
  filter(!is.na(OS_time) & OS_time > 0)

cat("Final cohort size:", nrow(surv_data), "\n")
cat("  Events (Death):", sum(surv_data$OS_status == 1), "\n")
cat("  Censored:", sum(surv_data$OS_status == 0), "\n")

# ============================================================================
# 3. 单因素Cox回归 - 筛选预后相关焦亡基因
# ============================================================================
cat("\n=== Univariate Cox regression ===\n")

uni_cox_results <- data.frame(
  gene = character(),
  HR = numeric(),
  HR_lower = numeric(),
  HR_upper = numeric(),
  p_value = numeric(),
  stringsAsFactors = FALSE
)

for (g in available_genes) {
  if (!g %in% colnames(surv_data)) next

  tryCatch({
    formula <- as.formula(paste0("Surv(OS_time, OS_status) ~ `", g, "`"))
    fit <- coxph(formula, data = surv_data)
    s <- summary(fit)

    uni_cox_results <- rbind(uni_cox_results, data.frame(
      gene = g,
      HR = s$conf.int[1, 1],
      HR_lower = s$conf.int[1, 3],
      HR_upper = s$conf.int[1, 4],
      p_value = s$coefficients[1, 5],
      stringsAsFactors = FALSE
    ))
  }, error = function(e) {
    cat("  Skipping", g, ":", e$message, "\n")
  })
}

uni_cox_results <- uni_cox_results %>% arrange(p_value)
uni_sig <- uni_cox_results %>% filter(p_value < 0.05)

cat("\nSignificant univariate Cox genes (p < 0.05):", nrow(uni_sig), "\n")
print(uni_sig)

write.csv(uni_cox_results, file.path(out_dir, "univariate_cox_results.csv"), row.names = FALSE)

# ============================================================================
# 4. 多因素Cox回归 + stepAIC筛选最优基因组合
# ============================================================================
cat("\n=== Multivariate Cox regression with stepAIC ===\n")

# 使用单因素显著的基因进行多因素分析
if (nrow(uni_sig) >= 2) {
  sig_genes <- uni_sig$gene

  # 构建多因素Cox公式
  formula_multi <- as.formula(
    paste0("Surv(OS_time, OS_status) ~ ",
           paste0("`", sig_genes, "`", collapse = " + "))
  )

  # 拟合完整模型
  fit_full <- coxph(formula_multi, data = surv_data)

  # stepAIC向后逐步回归
  fit_step <- stepAIC(fit_full, direction = "both", trace = FALSE)

  cat("\n=== StepAIC Selected Model ===\n")
  print(summary(fit_step))

  # 获取最终选定的基因
  selected_genes <- names(coef(fit_step))
  selected_genes <- gsub("`", "", selected_genes)

  cat("\nFinal selected genes:", paste(selected_genes, collapse = ", "), "\n")

  # 计算c-index
  c_index <- summary(fit_step)$concordance[1]
  cat("C-index:", round(c_index, 4), "\n")
  cat("AIC:", AIC(fit_step), "\n")

} else {
  cat("WARNING: Too few significant genes for multivariate analysis\n")
  # 如果单因素显著基因太少，放宽标准到p < 0.1
  uni_sig_relaxed <- uni_cox_results %>% filter(p_value < 0.1)
  sig_genes <- uni_sig_relaxed$gene

  if (length(sig_genes) >= 2) {
    formula_multi <- as.formula(
      paste0("Surv(OS_time, OS_status) ~ ",
             paste0("`", sig_genes, "`", collapse = " + "))
    )
    fit_full <- coxph(formula_multi, data = surv_data)
    fit_step <- stepAIC(fit_full, direction = "both", trace = FALSE)
    selected_genes <- gsub("`", "", names(coef(fit_step)))
    c_index <- summary(fit_step)$concordance[1]
    cat("Using relaxed threshold (p < 0.1):\n")
    cat("Selected genes:", paste(selected_genes, collapse = ", "), "\n")
    cat("C-index:", round(c_index, 4), "\n")
  } else {
    stop("Not enough significant genes for survival model")
  }
}

# 保存选定基因
writeLines(selected_genes, file.path(out_dir, "selected_pyroptosis_genes.txt"))
saveRDS(fit_step, file.path(out_dir, "cox_stepAIC_model.rds"))

# ============================================================================
# 5. 森林图 (对应原文Fig.2e)
# ============================================================================
cat("\n=== Generating forest plot (Fig.2e equivalent) ===\n")

# 对选定基因做多因素Cox
multi_results <- data.frame(
  gene = character(),
  HR = numeric(),
  HR_lower = numeric(),
  HR_upper = numeric(),
  p_value = numeric(),
  stringsAsFactors = FALSE
)

s_multi <- summary(fit_step)
for (i in seq_along(selected_genes)) {
  gene_name <- selected_genes[i]
  multi_results <- rbind(multi_results, data.frame(
    gene = gene_name,
    HR = s_multi$conf.int[i, 1],
    HR_lower = s_multi$conf.int[i, 3],
    HR_upper = s_multi$conf.int[i, 4],
    p_value = s_multi$coefficients[i, 5],
    stringsAsFactors = FALSE
  ))
}

write.csv(multi_results, file.path(out_dir, "multivariate_cox_results.csv"), row.names = FALSE)

# 森林图
multi_results$gene <- factor(multi_results$gene, levels = rev(multi_results$gene))
multi_results$sig_label <- ifelse(multi_results$p_value < 0.001, "***",
                           ifelse(multi_results$p_value < 0.01, "**",
                           ifelse(multi_results$p_value < 0.05, "*", "ns")))

p_forest <- ggplot(multi_results, aes(x = HR, y = gene)) +
  geom_point(size = 3, color = "#2C3E50") +
  geom_errorbarh(aes(xmin = HR_lower, xmax = HR_upper), height = 0.2, color = "#2C3E50") +
  geom_vline(xintercept = 1, linetype = "dashed", color = "red") +
  geom_text(aes(label = paste0(round(HR, 3), " (", round(HR_lower, 3), "-", round(HR_upper, 3), ")")),
            hjust = -0.1, size = 3) +
  geom_text(aes(label = sig_label, x = max(HR_upper) * 1.3), size = 4, color = "red") +
  theme_minimal() +
  labs(
    title = paste0("Pyroptosis Gene Hazard Ratios in LUAD (N=", nrow(surv_data), ")"),
    subtitle = paste0("C-index: ", round(c_index, 4)),
    x = "Hazard Ratio",
    y = ""
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    axis.text.y = element_text(size = 10, face = "bold")
  )

ggsave(file.path(out_dir, "Fig2e_forest_plot.pdf"), p_forest, width = 10, height = max(4, length(selected_genes) * 0.6))
cat("Forest plot saved\n")

# ============================================================================
# 6. Kaplan-Meier生存分析 (对应原文Fig.2f)
# ============================================================================
cat("\n=== Kaplan-Meier survival analysis (Fig.2f equivalent) ===\n")

# 计算风险评分
risk_score <- predict(fit_step, newdata = surv_data, type = "risk")
surv_data$risk_score <- risk_score
surv_data$risk_group <- ifelse(risk_score > median(risk_score), "High Risk", "Low Risk")

cat("High risk patients:", sum(surv_data$risk_group == "High Risk"), "\n")
cat("Low risk patients:", sum(surv_data$risk_group == "Low Risk"), "\n")

# K-M曲线
km_fit <- survfit(Surv(OS_time, OS_status) ~ risk_group, data = surv_data)

pdf(file.path(out_dir, "Fig2f_KM_survival.pdf"), width = 8, height = 6)
p_km <- ggsurvplot(
  km_fit,
  data = surv_data,
  pval = TRUE,
  pval.method = TRUE,
  risk.table = TRUE,
  risk.table.col = "strata",
  palette = c("#E74C3C", "#3498DB"),
  legend.labs = c("High Risk", "Low Risk"),
  xlab = "Time (Days)",
  ylab = "Overall Survival Probability",
  title = "Pyroptosis-based Risk Stratification in LUAD",
  ggtheme = theme_minimal(),
  font.main = c(14, "bold"),
  surv.median.line = "hv"
)
print(p_km)
dev.off()

cat("K-M curve saved\n")

# ============================================================================
# 7. 多因素Cox验证 - 基因签名独立于临床因素
# ============================================================================
cat("\n=== Multivariate analysis: Pyroptosis score vs clinical factors ===\n")

surv_data$age_group <- ifelse(surv_data$age_years > 65, ">65", "<=65")
surv_data$stage_simple <- case_when(
  grepl("Stage I", surv_data$ajcc_pathologic_stage) & !grepl("Stage II|Stage III|Stage IV", surv_data$ajcc_pathologic_stage) ~ "I",
  grepl("Stage II", surv_data$ajcc_pathologic_stage) ~ "II",
  grepl("Stage III", surv_data$ajcc_pathologic_stage) ~ "III",
  grepl("Stage IV", surv_data$ajcc_pathologic_stage) ~ "IV",
  TRUE ~ NA_character_
)

# 独立预后分析
tryCatch({
  fit_indep <- coxph(
    Surv(OS_time, OS_status) ~ risk_score + age_years + gender + stage_simple,
    data = surv_data %>% filter(!is.na(stage_simple) & !is.na(age_years) & !is.na(gender))
  )
  cat("\nIndependent prognostic analysis:\n")
  print(summary(fit_indep))
}, error = function(e) {
  cat("Independent analysis error:", e$message, "\n")
})

# ============================================================================
# 8. 保存结果和QC
# ============================================================================
saveRDS(surv_data, file.path(out_dir, "survival_data_with_risk.rds"))

qc_report <- list(
  timestamp = Sys.time(),
  step = "04_cox_survival",
  cohort_size = nrow(surv_data),
  events = sum(surv_data$OS_status == 1),
  censored = sum(surv_data$OS_status == 0),
  univariate_sig_genes = uni_sig$gene,
  selected_genes_stepAIC = selected_genes,
  c_index = c_index,
  AIC = AIC(fit_step),
  risk_high = sum(surv_data$risk_group == "High Risk"),
  risk_low = sum(surv_data$risk_group == "Low Risk"),
  multivariate_results = multi_results
)

saveRDS(qc_report, file.path(qc_dir, "QC_04_cox_survival.rds"))

qc_text <- paste0(
  "========== QC Report: Step 04 Cox Survival ==========\n",
  "Timestamp: ", qc_report$timestamp, "\n",
  "Cohort size: ", qc_report$cohort_size, "\n",
  "  Events: ", qc_report$events, "\n",
  "  Censored: ", qc_report$censored, "\n",
  "\nUnivariate significant genes (p<0.05): ", paste(qc_report$univariate_sig_genes, collapse = ", "), "\n",
  "StepAIC selected genes: ", paste(qc_report$selected_genes_stepAIC, collapse = ", "), "\n",
  "C-index: ", round(qc_report$c_index, 4), "\n",
  "AIC: ", round(qc_report$AIC, 2), "\n",
  "\nRisk stratification:\n",
  "  High risk: ", qc_report$risk_high, "\n",
  "  Low risk: ", qc_report$risk_low, "\n",
  "====================================================\n"
)
writeLines(qc_text, file.path(qc_dir, "QC_04_cox_survival.txt"))
cat(qc_text)

cat("\n=== Step 04 COMPLETED ===\n")
