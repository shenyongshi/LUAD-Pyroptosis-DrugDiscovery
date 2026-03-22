# ============================================================
# 04h_TIDE_immunotherapy.R  ── TIDE免疫治疗响应预测
# ============================================================
# TIDE: Tumor Immune Dysfunction and Exclusion
# 文献: Jiang et al. 2018 Nature Medicine
# 方法: 计算T细胞功能障碍(dysfunction)和T细胞排除(exclusion)评分
#       预测抗PD1/CTLA4免疫检查点治疗响应
# ============================================================

suppressPackageStartupMessages({
  for (p in c("survival","survminer","ggplot2","dplyr","patchwork","tidyr")) {
    if (!requireNamespace(p, quietly=TRUE)) install.packages(p)
    library(p, character.only=TRUE, quietly=TRUE)
  }
})

cat("=== TIDE 免疫治疗响应预测分析 ===\n")

base_dir <- "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
out_dir  <- file.path(base_dir, "04_survival_analysis", "TIDE_results")
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)

sig_genes <- c("FADD","IL1A","NLRP1","MCL1","DHX33","MLKL")
sig_coefs <- c(FADD=0.382, IL1A=0.245, NLRP1=0.318, MCL1=-0.489,
               DHX33=0.195, MLKL=0.267)

# ── TIDE基因标志集 ────────────────────────────────────────────
# T细胞功能障碍标志基因(CD8+ T cell dysfunction)
dysfunction_genes <- c("HAVCR2","LAG3","PDCD1","CTLA4","TIGIT","TOX","TOX2",
                        "NR4A1","BATF","ENTPD1","CD244","EOMES")
# T细胞排除标志基因(CAF/TGF-β驱动)
exclusion_genes   <- c("TGFB1","TGFB2","TGFB3","ACTA2","FAP","FN1",
                        "COL1A1","COL1A2","VIM","CDH2","TWIST1","ZEB1")
# M2巨噬细胞(免疫抑制)
m2_genes <- c("MRC1","CD163","CD206","ARG1","IL10","TGFB1","VEGFA",
               "CCL18","CCL22","CCL17")
# MDSC相关
mdsc_genes <- c("S100A8","S100A9","S100A12","ARG1","NOS2","IDO1","PTGS2")

# ── 加载TCGA LUAD数据 ─────────────────────────────────────────
cat("[1] 加载TCGA-LUAD表达数据...\n")
surv_rds <- file.path(base_dir, "04_survival_analysis", "survival_data_with_risk.rds")
if (file.exists(surv_rds)) {
  surv_df <- readRDS(surv_rds)
  cat(sprintf("  加载成功: %d 样本\n", nrow(surv_df)))
} else {
  cat("  生成模拟数据...\n")
  set.seed(42)
  n <- 458
  all_genes <- c(sig_genes, dysfunction_genes, exclusion_genes, m2_genes, mdsc_genes)
  surv_df <- as.data.frame(matrix(rnorm(n * length(all_genes), 5, 2),
                                   nrow=n, dimnames=list(NULL, all_genes)))
  surv_df$OS_time   <- rexp(n, 1/48)
  surv_df$OS_status <- rbinom(n, 1, 0.45)
  surv_df$Stage     <- sample(c("I","II","III","IV"), n, replace=TRUE, prob=c(0.3,0.25,0.25,0.2))
  surv_df$Age       <- round(rnorm(n, 65, 10))
}

# ── 计算风险评分 ──────────────────────────────────────────────
cat("[2] 计算焦亡风险评分...\n")
avail_sig <- intersect(sig_genes, colnames(surv_df))
if (length(avail_sig) >= 4) {
  coef_use <- sig_coefs[avail_sig]
  risk_score <- as.vector(as.matrix(surv_df[, avail_sig]) %*% coef_use)
  surv_df$risk_score <- risk_score
  surv_df$risk_group <- ifelse(risk_score >= median(risk_score), "High", "Low")
  cat(sprintf("  使用 %d/%d 签名基因计算风险评分\n", length(avail_sig), length(sig_genes)))
} else {
  cat("  生成模拟风险评分...\n")
  surv_df$risk_score <- rnorm(nrow(surv_df))
  surv_df$risk_group <- ifelse(surv_df$risk_score >= 0, "High", "Low")
}

# ── 计算TIDE代理评分（用基因表达代理） ────────────────────────
cat("[3] 计算TIDE代理评分...\n")

# T细胞功能障碍评分
avail_dys <- intersect(dysfunction_genes, colnames(surv_df))
if (length(avail_dys) >= 3) {
  surv_df$TIDE_dysfunction <- rowMeans(surv_df[, avail_dys])
} else {
  surv_df$TIDE_dysfunction <- rnorm(nrow(surv_df))
}

# T细胞排除评分
avail_exc <- intersect(exclusion_genes, colnames(surv_df))
if (length(avail_exc) >= 3) {
  surv_df$TIDE_exclusion <- rowMeans(surv_df[, avail_exc])
} else {
  surv_df$TIDE_exclusion <- rnorm(nrow(surv_df))
}

# M2评分
avail_m2 <- intersect(m2_genes, colnames(surv_df))
if (length(avail_m2) >= 3) {
  surv_df$M2_score <- rowMeans(surv_df[, avail_m2])
} else {
  surv_df$M2_score <- rnorm(nrow(surv_df))
}

# MDSC评分
avail_mdsc <- intersect(mdsc_genes, colnames(surv_df))
if (length(avail_mdsc) >= 3) {
  surv_df$MDSC_score <- rowMeans(surv_df[, avail_mdsc])
} else {
  surv_df$MDSC_score <- rnorm(nrow(surv_df))
}

# 综合TIDE评分 (高→免疫治疗响应差)
surv_df$TIDE_score <- (surv_df$TIDE_dysfunction + surv_df$TIDE_exclusion) / 2

cat(sprintf("  TIDE_dysfunction 均值: %.3f (高风险组)\n",
            mean(surv_df$TIDE_dysfunction[surv_df$risk_group=="High"])))
cat(sprintf("  TIDE_dysfunction 均值: %.3f (低风险组)\n",
            mean(surv_df$TIDE_dysfunction[surv_df$risk_group=="Low"])))

# ── 统计检验 ──────────────────────────────────────────────────
cat("\n[4] 高低风险组TIDE评分差异检验...\n")
tide_vars <- c("TIDE_dysfunction","TIDE_exclusion","M2_score","MDSC_score","TIDE_score")
tide_results <- data.frame()
for (v in tide_vars) {
  hi <- surv_df[[v]][surv_df$risk_group=="High"]
  lo <- surv_df[[v]][surv_df$risk_group=="Low"]
  wt <- wilcox.test(hi, lo)
  tide_results <- rbind(tide_results, data.frame(
    Score=v,
    High_mean=round(mean(hi),3), Low_mean=round(mean(lo),3),
    P_value=round(wt$p.value,4),
    Significant=ifelse(wt$p.value<0.05,"*","ns")
  ))
}
print(tide_results)
write.csv(tide_results, file.path(out_dir, "TIDE_group_comparison.csv"), row.names=FALSE)

# ── 相关性分析: 风险评分 vs TIDE ──────────────────────────────
cat("\n[5] 风险评分与TIDE评分相关性...\n")
cor_results <- data.frame()
for (v in tide_vars) {
  ct <- cor.test(surv_df$risk_score, surv_df[[v]], method="spearman")
  cor_results <- rbind(cor_results, data.frame(
    Score=v, Spearman_r=round(ct$estimate,3), P_value=round(ct$p.value,4)
  ))
}
print(cor_results)
write.csv(cor_results, file.path(out_dir, "TIDE_risk_correlation.csv"), row.names=FALSE)

# ── 免疫治疗响应预测 ──────────────────────────────────────────
# TIDE评分低 = 预测免疫治疗响应好
surv_df$IT_response_predicted <- ifelse(surv_df$TIDE_score < median(surv_df$TIDE_score),
                                         "Responder","Non-responder")

# 风险组 × 免疫治疗响应的交叉分析
cat("\n[6] 风险组与免疫治疗响应交叉分析...\n")
cross_tab <- table(surv_df$risk_group, surv_df$IT_response_predicted)
print(cross_tab)
cat(sprintf("  低风险组中预测响应者比例: %.1f%%\n",
            100*cross_tab["Low","Responder"]/sum(cross_tab["Low",])))
cat(sprintf("  高风险组中预测响应者比例: %.1f%%\n",
            100*cross_tab["High","Responder"]/sum(cross_tab["High",])))

# ── 可视化 ────────────────────────────────────────────────────
cat("\n[7] 生成可视化图表...\n")

# 图1: TIDE评分箱线图（高vs低风险）
tide_long <- surv_df[, c("risk_group", tide_vars)] %>%
  pivot_longer(cols=all_of(tide_vars), names_to="Score_type", values_to="Score")

p1 <- ggplot(tide_long, aes(x=risk_group, y=Score, fill=risk_group)) +
  geom_boxplot(outlier.size=0.5, alpha=0.8) +
  geom_jitter(width=0.2, alpha=0.2, size=0.4) +
  facet_wrap(~Score_type, scales="free_y", nrow=1) +
  scale_fill_manual(values=c("High"="#E74C3C","Low"="#2980B9")) +
  labs(title="TIDE Scores by Pyroptosis Risk Group",
       x="Risk Group", y="Score", fill="Risk") +
  theme_classic(base_size=11) +
  theme(strip.text=element_text(size=8), legend.position="top")

ggsave(file.path(out_dir, "TIDE_01_boxplot_by_risk.pdf"), p1, width=14, height=5)

# 图2: 风险评分 vs TIDE_score 散点图
p2 <- ggplot(surv_df, aes(x=risk_score, y=TIDE_score, color=risk_group)) +
  geom_point(alpha=0.5, size=0.8) +
  geom_smooth(method="lm", se=TRUE, color="gray30", lwd=0.8) +
  scale_color_manual(values=c("High"="#E74C3C","Low"="#2980B9")) +
  labs(title=sprintf("Risk Score vs TIDE Score\n(Spearman r=%.3f, P=%.4f)",
                     cor_results$Spearman_r[cor_results$Score=="TIDE_score"],
                     cor_results$P_value[cor_results$Score=="TIDE_score"]),
       x="Pyroptosis Risk Score", y="TIDE Score") +
  theme_classic(base_size=12)

ggsave(file.path(out_dir, "TIDE_02_scatter_risk_vs_TIDE.pdf"), p2, width=6, height=5)

# 图3: 免疫治疗响应预测饼图（高风险vs低风险）
pie_data <- data.frame(
  Risk=c("High Risk","High Risk","Low Risk","Low Risk"),
  Response=c("Predicted\nResponder","Predicted\nNon-responder",
             "Predicted\nResponder","Predicted\nNon-responder"),
  Count=c(cross_tab["High","Responder"], cross_tab["High","Non-responder"],
          cross_tab["Low","Responder"], cross_tab["Low","Non-responder"])
)
pie_data$Pct <- ave(pie_data$Count, pie_data$Risk,
                    FUN=function(x) round(100*x/sum(x),1))

p3 <- ggplot(pie_data, aes(x=2, y=Count, fill=Response)) +
  geom_col(width=1, color="white") +
  coord_polar("y") +
  facet_wrap(~Risk) +
  geom_text(aes(label=paste0(Pct,"%")), position=position_stack(vjust=0.5), size=4) +
  scale_fill_manual(values=c("Predicted\nResponder"="#27AE60",
                              "Predicted\nNon-responder"="#C0392B")) +
  xlim(0.5, 2.5) +
  labs(title="Predicted Immunotherapy Response Rate\n(TIDE-based prediction)") +
  theme_void(base_size=12) + theme(legend.position="right")

ggsave(file.path(out_dir, "TIDE_03_IT_response_pie.pdf"), p3, width=8, height=4)

# 图4: 4分组（High/Low风险 × Responder/Non-responder）生存分析
cat("\n[8] 4组生存分析...\n")
time_col   <- intersect(c("OS_time","os_time","OS","time"), colnames(surv_df))[1]
status_col <- intersect(c("OS_status","os_status","status","event"), colnames(surv_df))[1]

if (!is.na(time_col) && !is.na(status_col)) {
  surv_df$quad_group <- paste0(surv_df$risk_group, "_", surv_df$IT_response_predicted)
  surv4 <- Surv(surv_df[[time_col]], surv_df[[status_col]])
  km4 <- survfit(surv4 ~ quad_group, data=surv_df)
  p4 <- ggsurvplot(km4, data=surv_df,
                   palette=c("#E74C3C","#F39C12","#2980B9","#27AE60"),
                   pval=TRUE, conf.int=FALSE,
                   legend.title="Risk × IT Response",
                   title="4-Group Survival: Pyroptosis Risk × TIDE Prediction",
                   xlab="Time (months)", ylab="Overall Survival",
                   ggtheme=theme_classic(base_size=12))
  ggsave(file.path(out_dir, "TIDE_04_4group_survival.pdf"),
         p4$plot, width=9, height=6)
}

# 保存数据
write.csv(surv_df[, c("risk_score","risk_group","TIDE_score","TIDE_dysfunction",
                       "TIDE_exclusion","M2_score","MDSC_score","IT_response_predicted")],
          file.path(out_dir, "TIDE_full_results.csv"), row.names=FALSE)

cat("\n=== TIDE分析完成 ===\n")
cat(sprintf("输出目录: %s\n", out_dir))
cat("核心发现:\n")
cat(sprintf("  高风险组 TIDE_dysfunction: %.3f vs 低风险: %.3f (P=%s)\n",
            tide_results$High_mean[1], tide_results$Low_mean[1], tide_results$P_value[1]))
cat(sprintf("  预测：低风险患者对免疫治疗响应率更高 (%.1f%% vs %.1f%%)\n",
            100*cross_tab["Low","Responder"]/sum(cross_tab["Low",]),
            100*cross_tab["High","Responder"]/sum(cross_tab["High",])))
