#!/usr/bin/env Rscript
# ============================================================================
# Step 01: Download TCGA-LUAD RNA-seq and Clinical Data
# 复现文献: Nature Communications (2024) 15:7560
# 疾病替换: TNBC → LUAD (肺腺癌)
# ============================================================================

library(TCGAbiolinks)
library(SummarizedExperiment)
library(dplyr)
library(tibble)
library(data.table)

# --- 路径设置 ---
proj_dir <- "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
raw_dir  <- file.path(proj_dir, "01_data", "raw")
proc_dir <- file.path(proj_dir, "01_data", "processed")
clin_dir <- file.path(proj_dir, "01_data", "clinical")
qc_dir   <- file.path(proj_dir, "QC")

# ============================================================================
# 1. 下载TCGA-LUAD RNA-seq数据 (HTSeq-Counts + TPM)
# ============================================================================
cat("=== Step 1: Querying TCGA-LUAD RNA-seq data ===\n")

query_counts <- GDCquery(
  project = "TCGA-LUAD",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)

cat("Query completed. Number of samples:", nrow(query_counts$results[[1]]), "\n")

# 下载数据
cat("=== Downloading data ===\n")
GDCdownload(query_counts, directory = raw_dir)

# 准备数据
cat("=== Preparing SummarizedExperiment ===\n")
se <- GDCprepare(query_counts, directory = raw_dir)

# ============================================================================
# 2. 提取表达矩阵和样本信息
# ============================================================================
cat("=== Step 2: Extracting expression matrix ===\n")

# 获取TPM矩阵
tpm_matrix <- assay(se, "tpm_unstrand")
counts_matrix <- assay(se, "unstranded")

# 获取基因信息
gene_info <- as.data.frame(rowData(se))

# 获取样本信息
sample_info <- as.data.frame(colData(se))

# 区分肿瘤和正常样本
# TCGA barcode: 01-09 = tumor, 10-19 = normal
sample_info$sample_type_short <- ifelse(
  as.numeric(substr(sample_info$barcode, 14, 15)) < 10,
  "Tumor", "Normal"
)

n_tumor  <- sum(sample_info$sample_type_short == "Tumor")
n_normal <- sum(sample_info$sample_type_short == "Normal")
cat("Tumor samples:", n_tumor, "\n")
cat("Normal samples:", n_normal, "\n")

# ============================================================================
# 3. 基因名映射 (Ensembl → Gene Symbol)
# ============================================================================
cat("=== Step 3: Gene symbol mapping ===\n")

# 使用rowData中的gene_name
gene_symbols <- gene_info$gene_name
ensembl_ids   <- rownames(tpm_matrix)

# 去除重复基因名 (保留表达量最高的)
tpm_df <- as.data.frame(tpm_matrix)
tpm_df$gene_symbol <- gene_symbols
tpm_df$mean_expr <- rowMeans(tpm_matrix, na.rm = TRUE)

tpm_df <- tpm_df %>%
  filter(!is.na(gene_symbol) & gene_symbol != "") %>%
  arrange(desc(mean_expr)) %>%
  filter(!duplicated(gene_symbol))

rownames_final <- tpm_df$gene_symbol
tpm_df <- tpm_df %>% select(-gene_symbol, -mean_expr)
rownames(tpm_df) <- rownames_final

cat("Unique genes after dedup:", nrow(tpm_df), "\n")

# 同样处理counts矩阵
counts_df <- as.data.frame(counts_matrix)
counts_df$gene_symbol <- gene_symbols
counts_df$mean_expr <- rowMeans(counts_matrix, na.rm = TRUE)

counts_df <- counts_df %>%
  filter(!is.na(gene_symbol) & gene_symbol != "") %>%
  arrange(desc(mean_expr)) %>%
  filter(!duplicated(gene_symbol))

rownames_counts <- counts_df$gene_symbol
counts_df <- counts_df %>% select(-gene_symbol, -mean_expr)
rownames(counts_df) <- rownames_counts

# ============================================================================
# 4. 提取临床数据
# ============================================================================
cat("=== Step 4: Extracting clinical data ===\n")

clinical <- sample_info %>%
  filter(sample_type_short == "Tumor") %>%
  select(
    barcode, patient, sample_type_short,
    age_at_diagnosis, gender,
    ajcc_pathologic_stage, ajcc_pathologic_t, ajcc_pathologic_n, ajcc_pathologic_m,
    vital_status, days_to_death, days_to_last_follow_up,
    treatments_pharmaceutical_treatment_type,
    treatments_radiation_treatment_type,
    race, ethnicity, site_of_resection_or_biopsy,
    primary_diagnosis
  ) %>%
  mutate(
    # 构建生存数据
    OS_status = ifelse(vital_status == "Dead", 1, 0),
    OS_time = ifelse(vital_status == "Dead", days_to_death, days_to_last_follow_up),
    OS_time = as.numeric(OS_time),
    age_years = as.numeric(age_at_diagnosis) / 365.25
  ) %>%
  filter(!is.na(OS_time) & OS_time > 0)

cat("Patients with valid survival data:", nrow(clinical), "\n")

# ============================================================================
# 5. 保存数据
# ============================================================================
cat("=== Step 5: Saving processed data ===\n")

saveRDS(tpm_df, file.path(proc_dir, "LUAD_TPM_matrix.rds"))
saveRDS(counts_df, file.path(proc_dir, "LUAD_counts_matrix.rds"))
saveRDS(clinical, file.path(clin_dir, "LUAD_clinical.rds"))
saveRDS(sample_info, file.path(clin_dir, "LUAD_sample_info.rds"))
saveRDS(gene_info, file.path(proc_dir, "gene_info.rds"))

# 保存CSV方便检查
write.csv(clinical, file.path(clin_dir, "LUAD_clinical.csv"), row.names = FALSE)

# ============================================================================
# 6. QC Report
# ============================================================================
cat("=== Step 6: Generating QC report ===\n")

qc_report <- list(
  timestamp = Sys.time(),
  step = "01_download_TCGA_LUAD",
  data_source = "TCGA-LUAD via TCGAbiolinks",
  workflow = "STAR - Counts",
  total_samples = nrow(sample_info),
  tumor_samples = n_tumor,
  normal_samples = n_normal,
  unique_genes = nrow(tpm_df),
  patients_with_survival = nrow(clinical),
  survival_dead = sum(clinical$OS_status == 1, na.rm = TRUE),
  survival_alive = sum(clinical$OS_status == 0, na.rm = TRUE),
  median_OS_days = median(clinical$OS_time, na.rm = TRUE),
  stage_distribution = table(clinical$ajcc_pathologic_stage),
  gender_distribution = table(clinical$gender),
  tpm_matrix_dim = dim(tpm_df),
  counts_matrix_dim = dim(counts_df)
)

saveRDS(qc_report, file.path(qc_dir, "QC_01_data_download.rds"))

# 打印QC摘要
cat("\n========== QC SUMMARY ==========\n")
cat("Total samples:", qc_report$total_samples, "\n")
cat("Tumor samples:", qc_report$tumor_samples, "\n")
cat("Normal samples:", qc_report$normal_samples, "\n")
cat("Unique genes:", qc_report$unique_genes, "\n")
cat("Patients with survival:", qc_report$patients_with_survival, "\n")
cat("  - Dead:", qc_report$survival_dead, "\n")
cat("  - Alive:", qc_report$survival_alive, "\n")
cat("Median OS (days):", qc_report$median_OS_days, "\n")
cat("\nStage distribution:\n")
print(qc_report$stage_distribution)
cat("\nGender distribution:\n")
print(qc_report$gender_distribution)
cat("================================\n")

cat("\n=== Step 01 COMPLETED ===\n")
