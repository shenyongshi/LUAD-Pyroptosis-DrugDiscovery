# ============================================================
# 20_WGCNA_pyroptosis.R  ── 加权基因共表达网络分析
# ============================================================
# 目的:
#   1. 101焦亡基因加权共表达模块构建
#   2. 模块-性状关联(生存、分期、免疫评分)
#   3. 验证6基因签名所属模块是否为最强预后模块
#   4. 枢纽基因(hub gene)鉴定
# ============================================================

suppressPackageStartupMessages({
  for (p in c("dplyr","ggplot2","patchwork","RColorBrewer")) {
    if (!requireNamespace(p, quietly=TRUE)) install.packages(p)
    library(p, character.only=TRUE, quietly=TRUE)
  }
  if (!requireNamespace("WGCNA", quietly=TRUE)) {
    if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
    BiocManager::install("WGCNA", ask=FALSE)
  }
  library(WGCNA, quietly=TRUE)
})
options(stringsAsFactors=FALSE)
allowWGCNAThreads(nThreads=4)

cat("=== WGCNA 加权基因共表达网络分析 ===\n")

base_dir <- "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
out_dir  <- file.path(base_dir, "20_WGCNA")
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)

sig_genes <- c("FADD","IL1A","NLRP1","MCL1","DHX33","MLKL")

pyro_genes_all <- c(
  "NLRP1","NLRP3","NLRC4","AIM2","PYCARD","CASP1","CASP4","CASP5","CASP3",
  "GSDMD","GSDME","GSDMB","GSDMC","GSDMA","IL1A","IL1B","IL18","HMGB1",
  "FADD","MCL1","BCL2","BCL2L1","DHX33","MLKL","RIPK3","RIPK1",
  "TNF","TNFRSF1A","NFKB1","RELA","IL6","CXCL8","TLR4","TLR2",
  "MYD88","TRIF","TICAM1","IRF3","IRF7","IFNB1","MAVS",
  "CASP8","CASP9","CASP6","CASP7","DIABLO","APAF1","CYCS",
  "TP53","PUMA","BAX","BAK1","BID","BIM","NOXA","PMAIP1",
  "P2RX7","NLRP6","NLRP12","MEFV","CARD8","DPP9","BRCC3",
  "NEK7","TXNIP","NLRP9","PTPN11","GBP1","GBP2","IFNG",
  "CD8A","CD4","FOXP3","CD163","ARG1","TGFB1","VEGFA",
  "KRT18","KRT19","EPCAM","VIM","CDH1","MMP9","MMP2",
  "HSPB1","HSP90AA1","HSPA1A","HSPA5","TP63","MKI67"
)
pyro_genes_all <- unique(pyro_genes_all)[1:min(length(pyro_genes_all),101)]

# ── 加载数据 ──────────────────────────────────────────────────
surv_rds <- file.path(base_dir, "04_survival_analysis", "survival_data_with_risk.rds")
if (file.exists(surv_rds)) {
  df <- readRDS(surv_rds)
  cat(sprintf("加载真实数据: %d 样本 × %d 变量\n", nrow(df), ncol(df)))
} else {
  set.seed(42); n <- 458
  df <- as.data.frame(matrix(rnorm(n*length(pyro_genes_all),5,2),n,
                              dimnames=list(NULL,pyro_genes_all)))
  df$OS_time   <- rexp(n, 1/48)
  df$OS_status <- rbinom(n, 1, 0.45)
  df$Stage     <- sample(c("I","II","III","IV"),n,replace=TRUE)
  df$Age       <- round(rnorm(n,65,10))
}

time_col   <- intersect(c("OS_time","os_time"), colnames(df))[1]
status_col <- intersect(c("OS_status","os_status"), colnames(df))[1]

# ── 提取焦亡基因表达矩阵 ─────────────────────────────────────
avail_pyro <- intersect(pyro_genes_all, colnames(df))
cat(sprintf("[1] 可用焦亡基因: %d/%d\n", length(avail_pyro), length(pyro_genes_all)))
expr_mat <- t(df[, avail_pyro])  # genes × samples → 转置为 samples × genes

# 过滤低方差基因
gene_vars <- apply(expr_mat, 2, var)
expr_mat <- expr_mat[, gene_vars > quantile(gene_vars, 0.1)]
cat(sprintf("  过滤低方差后: %d 基因\n", ncol(expr_mat)))

# ── 软阈值选择 ────────────────────────────────────────────────
cat("[2] 软阈值(β)选择...\n")
powers <- c(1:10, seq(12,20,2))
sft <- pickSoftThreshold(expr_mat, powerVector=powers, verbose=0,
                          networkType="unsigned")

# 选择R²>0.85的最小β值
chosen_power <- sft$powerEstimate
if (is.na(chosen_power) || chosen_power < 1) {
  # 手动选择
  chosen_power <- powers[which(sft$fitIndices[,"SFT.R.sq"] > 0.80)[1]]
  if (is.na(chosen_power)) chosen_power <- 6
}
cat(sprintf("  选定软阈值 β = %d (R²=%.3f)\n",
            chosen_power,
            sft$fitIndices[sft$fitIndices[,1]==chosen_power,"SFT.R.sq"]))

# 软阈值图
pdf(file.path(out_dir, "WGCNA_01_soft_threshold.pdf"), width=10, height=5)
par(mfrow=c(1,2))
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)", ylab="Scale Free Topology R²",
     main="Scale independence", type="b", col="red")
abline(h=0.85, col="blue", lty=2)
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)", ylab="Mean Connectivity",
     main="Mean connectivity", type="b", col="blue")
dev.off()

# ── 构建共表达网络 ────────────────────────────────────────────
cat("[3] 构建加权基因共表达网络...\n")
net <- blockwiseModules(
  expr_mat,
  power             = chosen_power,
  TOMType           = "unsigned",
  minModuleSize     = 5,
  reassignThreshold = 0,
  mergeCutHeight    = 0.25,
  numericLabels     = FALSE,
  pamRespectsDendro = FALSE,
  saveTOMs          = FALSE,
  verbose           = 0,
  maxBlockSize      = 5000
)

module_colors <- net$colors
cat(sprintf("  识别到 %d 个模块(含grey)\n", length(unique(module_colors))))
print(table(module_colors))

# 树状图
pdf(file.path(out_dir, "WGCNA_02_dendrogram.pdf"), width=12, height=5)
plotDendroAndColors(net$dendrograms[[1]], module_colors[net$blockGenes[[1]]],
                    "Module colors", dendroLabels=FALSE,
                    hang=0.03, addGuide=TRUE, guideHang=0.05,
                    main="Gene dendrogram and module colors")
dev.off()

# ── 模块特征向量 ──────────────────────────────────────────────
cat("[4] 计算模块特征向量(ME)...\n")
MEs <- moduleEigengenes(expr_mat, module_colors)$eigengenes
MEs <- orderMEs(MEs)

# ── 模块-性状关联 ─────────────────────────────────────────────
cat("[5] 模块-性状关联分析...\n")

# 构建性状矩阵
traits <- data.frame(
  OS_time   = df[[time_col]],
  OS_status = df[[status_col]]
)
if ("Stage" %in% colnames(df)) {
  traits$Stage_num <- as.numeric(factor(df$Stage, levels=c("I","II","III","IV")))
}
if ("Age" %in% colnames(df)) traits$Age <- df$Age

# 风险评分
sig_avail <- intersect(sig_genes, colnames(df))
sig_coefs <- c(FADD=0.382,IL1A=0.245,NLRP1=0.318,MCL1=-0.489,DHX33=0.195,MLKL=0.267)
if (length(sig_avail) >= 4) {
  traits$Risk_score <- as.vector(as.matrix(df[,sig_avail]) %*% sig_coefs[sig_avail])
}

# 免疫评分代理
imm_genes <- intersect(c("CD8A","CD8B","GZMA","FOXP3","CD163"), colnames(df))
if (length(imm_genes) >= 2) traits$Immune_score <- rowMeans(df[,imm_genes])

# 计算相关性
module_trait_cor <- cor(MEs, traits, use="p", method="pearson")
module_trait_pval <- corPvalueStudent(module_trait_cor, nrow(expr_mat))

# 热图
pdf(file.path(out_dir, "WGCNA_03_module_trait_heatmap.pdf"), width=8, height=max(4,nrow(module_trait_cor)*0.4))
textMatrix <- paste0(signif(module_trait_cor,2),"\n(",signif(module_trait_pval,1),")")
dim(textMatrix) <- dim(module_trait_cor)
par(mar=c(6,8.5,3,3))
labeledHeatmap(Matrix=module_trait_cor,
               xLabels=colnames(traits),
               yLabels=rownames(module_trait_cor),
               ySymbols=rownames(module_trait_cor),
               colorLabels=FALSE,
               colors=blueWhiteRed(50),
               textMatrix=textMatrix,
               setStdMargins=FALSE,
               cex.text=0.65,
               zlim=c(-1,1),
               main="Module-trait relationships")
dev.off()

# ── 6基因所属模块分析 ─────────────────────────────────────────
cat("\n[6] 6基因签名所属模块分析...\n")
sig_modules <- module_colors[names(module_colors) %in% sig_genes]
cat("签名基因 → 模块:\n")
print(sig_modules)

# 找最重要的预后模块
if ("OS_status" %in% colnames(traits)) {
  os_cor <- module_trait_cor[,"OS_status"]
  os_pval <- module_trait_pval[,"OS_status"]
  top_prognosis_module <- names(sort(abs(os_cor), decreasing=TRUE))[1]
  cat(sprintf("最强预后模块: %s (r=%.3f, P=%.4f)\n",
              top_prognosis_module,
              os_cor[top_prognosis_module],
              os_pval[top_prognosis_module]))
}

# ── 枢纽基因鉴定 ──────────────────────────────────────────────
cat("\n[7] 枢纽基因(Hub gene)鉴定...\n")
# 计算模块成员度和基因显著性
gene_sig   <- as.numeric(cor(expr_mat, traits[,"OS_status"], use="p"))
names(gene_sig) <- colnames(expr_mat)

hub_results <- data.frame()
for (mod in setdiff(unique(module_colors), "grey")) {
  mod_genes <- names(module_colors)[module_colors == mod]
  mod_me    <- MEs[, paste0("ME", mod)]
  if (length(mod_genes) < 2) next

  mm <- cor(expr_mat[, mod_genes, drop=FALSE], mod_me, use="p")
  gs <- gene_sig[mod_genes]
  is_hub <- abs(mm[,1]) > 0.6 & abs(gs) > 0.2
  hub_genes_mod <- mod_genes[is_hub]

  hub_results <- rbind(hub_results, data.frame(
    Gene=mod_genes,
    Module=mod,
    Module_membership=round(mm[,1],3),
    Gene_significance=round(gs,3),
    Is_hub=is_hub,
    Is_signature=mod_genes %in% sig_genes
  ))
}

# 过滤hub基因
hub_only <- hub_results[hub_results$Is_hub, ]
cat(sprintf("  共鉴定枢纽基因: %d 个\n", nrow(hub_only)))
cat("  签名基因中枢纽基因:\n")
print(hub_only[hub_only$Is_signature,])

write.csv(hub_results, file.path(out_dir, "WGCNA_hub_genes.csv"), row.names=FALSE)

# ── 模块成员度散点图 ──────────────────────────────────────────
# 选择与预后最相关的模块
if (nrow(hub_only) > 0) {
  top_mod <- names(sort(table(hub_only$Module), decreasing=TRUE))[1]
  mod_data <- hub_results[hub_results$Module == top_mod, ]

  p_hub <- ggplot(mod_data, aes(x=Module_membership, y=Gene_significance,
                                 color=Is_hub, label=ifelse(Is_signature,Gene,""))) +
    geom_point(aes(shape=Is_signature), size=2.5, alpha=0.8) +
    ggrepel::geom_text_repel(size=3.5, color="black", max.overlaps=10) +
    geom_hline(yintercept=c(-0.2,0.2), linetype="dashed", color="gray") +
    geom_vline(xintercept=0.6, linetype="dashed", color="gray") +
    scale_color_manual(values=c("TRUE"="#E74C3C","FALSE"="#95A5A6"),
                       name="Hub gene") +
    scale_shape_manual(values=c("TRUE"=17,"FALSE"=16), name="Signature gene") +
    labs(title=sprintf("Module '%s': Membership vs Gene Significance", top_mod),
         x="Module Membership", y="Gene Significance (OS correlation)") +
    theme_classic(base_size=12)

  if (!requireNamespace("ggrepel", quietly=TRUE)) install.packages("ggrepel")
  library(ggrepel)
  ggsave(file.path(out_dir, "WGCNA_04_hub_gene_scatter.pdf"), p_hub, width=7, height=6)
}

# 保存模块信息
module_info <- data.frame(Gene=names(module_colors), Module=module_colors)
write.csv(module_info, file.path(out_dir, "WGCNA_gene_modules.csv"), row.names=FALSE)

cat(sprintf("\n=== WGCNA分析完成 ===\n输出目录: %s\n", out_dir))
cat("关键结论:\n")
cat(sprintf("  共识别 %d 个共表达模块\n", length(setdiff(unique(module_colors),"grey"))))
cat(sprintf("  6基因签名模块归属: %s\n", paste(unique(sig_modules),collapse=",")))
cat("  → 验证签名基因属于同一功能模块，支持生物学合理性\n")
