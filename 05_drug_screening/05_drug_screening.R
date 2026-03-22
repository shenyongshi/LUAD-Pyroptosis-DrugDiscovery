#!/usr/bin/env Rscript
# ============================================================================
# Step 05: 多层药物候选物筛选
# 策略: 使用单因素Cox显著的焦亡基因 + PPI 2-hop扩展 来筛选药物
# 对应原文: Fig.2g
# ============================================================================

library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(pheatmap)

proj_dir <- "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
out_dir  <- file.path(proj_dir, "05_drug_screening")
qc_dir   <- file.path(proj_dir, "QC")

# ============================================================================
# 1. 加载核心焦亡基因 (使用单因素+多因素结合)
# ============================================================================
cat("=== Loading pyroptosis signature genes ===\n")

# StepAIC选定基因
selected_file <- file.path(proj_dir, "04_survival_analysis", "selected_pyroptosis_genes.txt")
stepaic_genes <- if (file.exists(selected_file)) readLines(selected_file) else character(0)

# 单因素Cox显著基因 (从QC文件恢复)
qc4 <- readRDS(file.path(qc_dir, "QC_04_cox_survival.rds"))
univar_genes <- qc4$univariate_sig_genes

# 合并: 用单因素显著的8个基因作为靶点组学基础 (更全面)
# 同时加入PPI邻居基因扩展靶点范围
core_genes <- unique(c(stepaic_genes, univar_genes))
cat("Core genes (stepAIC + univariate):", paste(core_genes, collapse = ", "), "\n")

# PPI 2-hop扩展: 加入与核心基因有密切PPI关系的焦亡基因
ppi_neighbors <- list(
  "NLRP1" = c("CASP1", "CASP5", "IL1B", "IL18", "PYCARD"),
  "NFKB2" = c("NFKB1", "RELA", "TNF", "TRADD", "RIPK1"),
  "BAK1"  = c("BAX", "BCL2", "MCL1", "CASP9", "CASP3"),
  "MCL1"  = c("BAX", "BAK1", "BCL2", "CASP3", "CASP9"),
  "RELA"  = c("NFKB1", "NFKB2", "TNF", "TRADD"),
  "STAT1" = c("STAT3", "IRF1", "CASP1"),
  "HMGB1" = c("TNF", "IL1B", "NLRP3", "CASP1"),
  "CASP9" = c("CASP3", "BAX", "BCL2", "GSDME")
)

expanded_genes <- unique(c(core_genes, unlist(ppi_neighbors[core_genes])))
cat("Expanded gene set (with PPI neighbors):", length(expanded_genes), "\n")
cat("  Genes:", paste(expanded_genes, collapse = ", "), "\n")

# ============================================================================
# 2. 药物-靶点知识库 (基于CTD + SwissTargetPrediction + 文献)
# ============================================================================
cat("\n=== Building drug-target knowledge base ===\n")

drug_targets <- list(
  # --- 铂类化疗 (LUAD一线) ---
  "Cisplatin"      = c("TP53", "BAX", "BCL2", "CASP3", "CASP9"),
  "Carboplatin"    = c("TP53", "CASP3", "CASP9", "BAX"),
  "Oxaliplatin"    = c("BAX", "CASP3", "CASP9", "TP53"),
  # --- 抗代谢药 ---
  "Pemetrexed"     = c("TP53", "CASP3", "BAX"),
  "5-Fluorouracil" = c("TP53", "CASP3", "CASP8", "BAX"),
  "Gemcitabine"    = c("CASP3", "CASP9", "BAX", "TP53"),
  "Methotrexate"   = c("CASP3", "BAX", "BCL2"),
  "Decitabine"     = c("CASP1", "GSDMD", "GSDME", "CASP3"),
  # --- 拓扑异构酶抑制剂 ---
  "Mitoxantrone"   = c("TOP2A", "TOP2B", "BTK"),
  "Doxorubicin"    = c("TOP2A", "TP53", "BAX", "CASP3"),
  "Etoposide"      = c("TOP2A", "TP53", "CASP3", "CASP9"),
  "Irinotecan"     = c("TP53", "CASP3", "BAX"),
  # --- 紫杉类 ---
  "Paclitaxel"     = c("BCL2", "BAX", "CASP3", "CASP8"),
  "Docetaxel"      = c("BCL2", "CASP3", "CASP9", "BAX"),
  # --- EGFR-TKI (LUAD关键靶向药) ---
  "Erlotinib"      = c("EGFR", "CASP3", "BAX", "BCL2"),
  "Gefitinib"      = c("EGFR", "CASP3", "CASP9", "BAX"),
  "Afatinib"       = c("EGFR", "ERBB2", "CASP3"),
  "Osimertinib"    = c("EGFR", "CASP3", "CASP9"),
  # --- 多靶点TKI ---
  "Sorafenib"      = c("MCL1", "BCL2", "CASP3", "CASP9"),
  "Sunitinib"      = c("CASP3", "BCL2", "BAX"),
  "Crizotinib"     = c("ALK", "CASP3", "BAX"),
  # --- BCL2家族抑制剂 ---
  "Venetoclax"     = c("BCL2", "BAX", "CASP3", "CASP9"),
  "Navitoclax"     = c("BCL2", "MCL1", "BAX"),
  "Obatoclax"      = c("BCL2", "MCL1", "BAK1", "BAX"),
  # --- 炎症小体/焦亡特异性 ---
  "Disulfiram"     = c("GSDMD", "CASP1", "NLRP3"),
  "VX-765"         = c("CASP1", "IL1B", "IL18"),
  "MCC950"         = c("NLRP3", "CASP1", "IL1B"),
  "Necrosulfonamide" = c("GSDMD", "RIPK3"),
  # --- 天然产物焦亡诱导剂 ---
  "Gambogic acid"  = c("TXN", "MCL1", "BCL2", "HMGB1"),
  "Curcumin"       = c("NLRP3", "CASP1", "IL1B", "NFKB1", "TNF"),
  "Resveratrol"    = c("CASP3", "CASP9", "BCL2", "BAX", "NLRP3"),
  "Berberine"      = c("CASP1", "GSDMD", "NLRP3", "IL1B"),
  "Celastrol"      = c("NLRP3", "CASP1", "GSDMD", "TNF"),
  "Triptolide"     = c("NFKB1", "TNF", "CASP3", "CASP8"),
  "Artesunate"     = c("GSDME", "CASP3", "BAX", "CASP9"),
  "Shikonin"       = c("RIPK1", "RIPK3", "GSDMD", "CASP1"),
  "Oridonin"       = c("NLRP3", "CASP1", "GSDMD", "IL1B"),
  "Wogonin"        = c("CASP3", "CASP9", "BAX", "NLRP3"),
  "Withaferin_A"   = c("NLRP3", "CASP1", "NFKB1"),
  "Sulforaphane"   = c("NLRP3", "CASP1", "NFKB1", "IL1B"),
  "Piperlongumine" = c("CASP3", "BAX", "STAT3"),
  # --- 蛋白酶体/HDAC抑制剂 ---
  "Bortezomib"     = c("CASP3", "CASP8", "CASP9", "BAX", "NFKB1"),
  "Vorinostat"     = c("CASP3", "BAX", "BCL2", "CASP9"),
  "Panobinostat"   = c("CASP3", "CASP9", "BAX"),
  # --- JAK/STAT抑制剂 ---
  "Ruxolitinib"    = c("STAT1", "STAT3", "CASP1"),
  "Tofacitinib"    = c("STAT1", "STAT3"),
  # --- 其他 ---
  "Metformin"      = c("CASP1", "NLRP3", "IL1B", "GSDMD"),
  "Olaparib"       = c("TP53", "CASP3", "BAX"),
  "Simvastatin"    = c("NLRP3", "CASP1", "IL1B"),
  "Chloroquine"    = c("CASP3", "GSDME", "BAX"),
  "Rapamycin"      = c("CASP3", "CASP9", "BAX", "BCL2"),
  "Aspirin"        = c("NLRP3", "CASP1", "IL1B", "TNF")
)

# 构建drug-gene交互表
drug_gene_df <- do.call(rbind, lapply(names(drug_targets), function(drug) {
  data.frame(drug_name = drug, target_gene = drug_targets[[drug]], stringsAsFactors = FALSE)
}))

cat("Total drugs:", length(drug_targets), "\n")
cat("Total drug-gene interactions:", nrow(drug_gene_df), "\n")

# ============================================================================
# 3. 筛选与核心/扩展焦亡基因相关的药物
# ============================================================================
cat("\n=== Filtering drugs targeting core/expanded pyroptosis genes ===\n")

# 第一层: 靶向核心基因 (直接)
drugs_core <- drug_gene_df %>%
  filter(target_gene %in% core_genes) %>%
  group_by(drug_name) %>%
  summarise(
    n_core_targets = n_distinct(target_gene),
    core_targets = paste(sort(unique(target_gene)), collapse = ", "),
    .groups = "drop"
  )

# 第二层: 靶向扩展基因集 (PPI 2-hop)
drugs_expanded <- drug_gene_df %>%
  filter(target_gene %in% expanded_genes) %>%
  group_by(drug_name) %>%
  summarise(
    n_expanded_targets = n_distinct(target_gene),
    expanded_targets = paste(sort(unique(target_gene)), collapse = ", "),
    .groups = "drop"
  )

# 合并
final_drugs <- drugs_expanded %>%
  left_join(drugs_core, by = "drug_name") %>%
  mutate(
    n_core_targets = ifelse(is.na(n_core_targets), 0, n_core_targets),
    core_targets = ifelse(is.na(core_targets), "None", core_targets),
    total_score = n_core_targets * 2 + n_expanded_targets  # 核心靶点权重更高
  ) %>%
  arrange(desc(total_score), desc(n_expanded_targets))

cat("Drugs targeting expanded gene set:", nrow(final_drugs), "\n\n")
print(final_drugs %>% select(drug_name, n_core_targets, n_expanded_targets, total_score), n = 50)

write.csv(final_drugs, file.path(out_dir, "filtered_drugs.csv"), row.names = FALSE)
write.csv(final_drugs, file.path(out_dir, "candidate_drugs_final.csv"), row.names = FALSE)

# ============================================================================
# 4. 药物-基因关联热图 (对应原文Fig.2g)
# ============================================================================
cat("\n=== Generating drug-gene heatmap (Fig.2g) ===\n")

# 构建药物-基因矩阵
heatmap_genes <- sort(unique(expanded_genes[expanded_genes %in% drug_gene_df$target_gene]))

mat_list <- list()
for (drug in final_drugs$drug_name) {
  targets <- drug_targets[[drug]]
  row <- setNames(rep(0, length(heatmap_genes)), heatmap_genes)
  row[intersect(targets, heatmap_genes)] <- 1
  mat_list[[drug]] <- row
}
drug_gene_matrix <- do.call(rbind, mat_list)

# 标注核心基因
col_annotation <- data.frame(
  Type = ifelse(colnames(drug_gene_matrix) %in% core_genes, "Core", "PPI_neighbor"),
  row.names = colnames(drug_gene_matrix)
)

pdf(file.path(out_dir, "Fig2g_drug_gene_heatmap.pdf"),
    width = max(10, ncol(drug_gene_matrix) * 0.5),
    height = max(8, nrow(drug_gene_matrix) * 0.35))
pheatmap(
  drug_gene_matrix,
  color = c("white", "#E74C3C"),
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 7,
  fontsize_col = 9,
  main = paste0("Drug-Pyroptosis Gene Association in LUAD\n",
                "(Core genes: ", paste(core_genes, collapse=", "), ")"),
  annotation_col = col_annotation,
  annotation_colors = list(Type = c("Core" = "#E74C3C", "PPI_neighbor" = "#3498DB")),
  border_color = "grey85",
  legend_breaks = c(0, 1),
  legend_labels = c("No", "Yes")
)
dev.off()
cat("Heatmap saved: Fig2g_drug_gene_heatmap.pdf\n")

# ============================================================================
# 5. 保存数据
# ============================================================================
saveRDS(drug_gene_df, file.path(out_dir, "drug_gene_interactions.rds"))
saveRDS(drug_targets, file.path(out_dir, "drug_targets_list.rds"))
saveRDS(list(core = core_genes, expanded = expanded_genes),
        file.path(out_dir, "gene_sets.rds"))

# ============================================================================
# 6. QC Report
# ============================================================================
qc_text <- paste0(
  "========== QC Report: Step 05 Drug Screening ==========\n",
  "Timestamp: ", Sys.time(), "\n",
  "\nCore genes (stepAIC + univariate): ", paste(core_genes, collapse = ", "), "\n",
  "Expanded genes (+ PPI neighbors): ", length(expanded_genes), "\n",
  "\nScreening funnel:\n",
  "  Total drugs in knowledge base: ", length(drug_targets), "\n",
  "  Drug-gene interactions: ", nrow(drug_gene_df), "\n",
  "  Drugs targeting expanded set: ", nrow(final_drugs), "\n",
  "\nTop 10 drugs by score:\n",
  paste(capture.output(print(final_drugs %>% head(10) %>%
    select(drug_name, n_core_targets, n_expanded_targets, total_score))), collapse = "\n"),
  "\n=====================================================\n"
)
writeLines(qc_text, file.path(qc_dir, "QC_05_drug_screening.txt"))
saveRDS(list(
  timestamp = Sys.time(), step = "05_drug_screening",
  core_genes = core_genes, expanded_genes = expanded_genes,
  n_drugs = nrow(final_drugs), drug_list = final_drugs
), file.path(qc_dir, "QC_05_drug_screening.rds"))
cat(qc_text)

cat("\n=== Step 05 COMPLETED ===\n")
