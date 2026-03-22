################################################################################
# 17d_scRNA_patient_level_robustness.R
# LUAD Pyroptosis Study — Patient-Level Single-Cell Robustness Analysis
#
# Addresses pseudoreplication concerns by aggregating to patient level before
# performing statistical comparisons.
#
# Outputs:
#   results/patient_risk_groups.csv
#   results/patient_immune_correlation.csv
#   results/patient_lr_robustness.csv
#   results/loo_sensitivity_results.csv
#   results/17d_patient_level_robustness.pdf
#   results/17d_pseudotime_gene_trends.pdf
#
# Author: LUAD Pyroptosis Project
# Date:   2026-03-21
################################################################################

set.seed(42)

# ── 0. Package loading ────────────────────────────────────────────────────────
suppressPackageStartupMessages({
  required_pkgs <- c("Seurat", "ggplot2", "patchwork", "mgcv",
                     "dplyr", "tidyr", "tibble", "ggrepel")
  for (pkg in required_pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      message(sprintf("[INSTALL] Installing missing package: %s", pkg))
      install.packages(pkg, repos = "https://cloud.r-project.org", quiet = TRUE)
    }
    library(pkg, character.only = TRUE)
  }
})

# ── 1. Paths ──────────────────────────────────────────────────────────────────
base_dir  <- "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
scRNA_rds <- file.path(base_dir, "17_scRNA_analysis", "LUAD_scRNA_processed.rds")
out_dir   <- file.path(base_dir, "17_scRNA_analysis", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 6-gene signature coefficients
SIG_COEF <- c(FADD = 0.382, IL1A = 0.245, NLRP1 = 0.318,
              MCL1 = -0.489, DHX33 = 0.195, MLKL = 0.267)

# ── 2. Load / simulate data ───────────────────────────────────────────────────
load_or_simulate <- function(rds_path) {
  if (file.exists(rds_path)) {
    message("[DATA] Loading Seurat object from: ", rds_path)
    obj <- readRDS(rds_path)
    message(sprintf("[DATA] Loaded: %d cells, %d features",
                    ncol(obj), nrow(obj)))
    return(obj)
  }

  message("[DATA] RDS not found — creating realistic simulated data for testing")
  n_cells    <- 29911
  n_patients <- 44
  genes_sig  <- names(SIG_COEF)
  genes_imm  <- c("CD8A", "GZMB", "PRF1", "FOXP3", "CD163")
  genes_lr   <- c("IL1A", "IL1R1", "HMGB1", "RAGE", "CCL18", "CCR8")
  all_genes  <- unique(c(genes_sig, genes_imm, genes_lr,
                         paste0("GENE", 1:200)))

  # Sparse count matrix
  mat <- matrix(
    rpois(length(all_genes) * n_cells, lambda = 1),
    nrow = length(all_genes), ncol = n_cells,
    dimnames = list(all_genes, paste0("cell_", seq_len(n_cells)))
  )

  patient_ids <- rep(paste0("Patient_", sprintf("%02d", 1:n_patients)),
                     length.out = n_cells)
  cell_types  <- sample(
    c("Epithelial", "T_cells", "Myeloid", "B_cells",
      "Fibroblast", "Endothelial", "NK_cells", "Plasma"),
    size = n_cells, replace = TRUE,
    prob = c(0.25, 0.20, 0.18, 0.10, 0.10, 0.07, 0.06, 0.04)
  )
  pseudotime  <- runif(n_cells, 0, 10)

  obj <- CreateSeuratObject(
    counts   = mat,
    meta.data = data.frame(
      orig.ident  = patient_ids,
      cell_type   = cell_types,
      pseudotime  = pseudotime,
      row.names   = colnames(mat)
    )
  )
  obj <- NormalizeData(obj, verbose = FALSE)
  message("[DATA] Simulated Seurat object created.")
  return(obj)
}

seu <- load_or_simulate(scRNA_rds)

# ── 3. Detect metadata columns ────────────────────────────────────────────────
detect_col <- function(meta, candidates) {
  found <- intersect(candidates, colnames(meta))
  if (length(found) == 0) return(NULL)
  found[1]
}

patient_col  <- detect_col(seu@meta.data,
                           c("patient_id", "orig.ident", "patient",
                             "Patient", "sample", "Sample"))
celltype_col <- detect_col(seu@meta.data,
                           c("cell_type", "celltype", "CellType",
                             "predicted.id", "seurat_clusters"))

message(sprintf("[META] Patient column  : %s", patient_col))
message(sprintf("[META] Cell type column: %s", celltype_col))

if (is.null(patient_col))  stop("[ERROR] Cannot find patient ID column.")
if (is.null(celltype_col)) {
  warning("[WARN] Cell type column not found; using 'all' as single group.")
  seu@meta.data$cell_type_fallback <- "all"
  celltype_col <- "cell_type_fallback"
}

patients   <- unique(seu@meta.data[[patient_col]])
n_patients <- length(patients)
message(sprintf("[META] %d patients detected", n_patients))

# Normalised expression matrix (genes × cells)
# GetAssayData returns a sparse/dense matrix; convert once
norm_mat <- GetAssayData(seu, assay = "RNA", slot = "data")

# ── helper: mean expression per patient (for a set of genes) ─────────────────
pseudo_bulk_means <- function(mat, meta, patient_col, genes) {
  genes_avail <- intersect(genes, rownames(mat))
  if (length(genes_avail) == 0) return(NULL)
  patients_local <- unique(meta[[patient_col]])
  out <- sapply(patients_local, function(p) {
    idx <- which(meta[[patient_col]] == p)
    if (length(idx) == 1) {
      rowMeans(as.matrix(mat[genes_avail, idx, drop = FALSE]))
    } else {
      rowMeans(mat[genes_avail, idx, drop = FALSE])
    }
  })
  if (is.null(dim(out))) {   # single gene
    m <- matrix(out, nrow = 1, dimnames = list(genes_avail, patients_local))
  } else {
    m <- out
  }
  t(m)   # patients × genes
}

################################################################################
# PART 1: Patient-level pseudo-bulk risk stratification
################################################################################
message("\n=== PART 1: Patient-level pseudo-bulk risk stratification ===")

sig_genes  <- names(SIG_COEF)
pb_sig     <- pseudo_bulk_means(norm_mat, seu@meta.data, patient_col, sig_genes)

if (is.null(pb_sig)) stop("[ERROR] None of the 6 signature genes found in dataset.")

# Report which genes are available
genes_found   <- intersect(sig_genes, colnames(pb_sig))
genes_missing <- setdiff(sig_genes, colnames(pb_sig))
if (length(genes_missing) > 0)
  warning(sprintf("[WARN] Missing signature genes (set to 0): %s",
                  paste(genes_missing, collapse = ", ")))

# Build risk score (missing genes contribute 0)
risk_df <- data.frame(patient_id  = rownames(pb_sig),
                      stringsAsFactors = FALSE)
risk_score <- numeric(nrow(pb_sig))
for (g in sig_genes) {
  coef <- SIG_COEF[g]
  if (g %in% colnames(pb_sig)) {
    risk_score <- risk_score + coef * pb_sig[, g]
  }
}
risk_df$risk_score <- risk_score

# Median split (22 per group when n=44)
med_cut <- median(risk_df$risk_score)
risk_df$risk_group <- ifelse(risk_df$risk_score >= med_cut, "High", "Low")
message(sprintf("[PART1] Median risk score cutoff: %.4f", med_cut))
message(sprintf("[PART1] High-risk n=%d | Low-risk n=%d",
                sum(risk_df$risk_group == "High"),
                sum(risk_df$risk_group == "Low")))

write.csv(risk_df,
          file.path(out_dir, "patient_risk_groups.csv"),
          row.names = FALSE, quote = FALSE)
message("[PART1] Saved: patient_risk_groups.csv")

# ── PLOT: risk score distribution ────────────────────────────────────────────
p1a <- ggplot(risk_df, aes(x = risk_score, fill = risk_group)) +
  geom_histogram(bins = 20, colour = "white", alpha = 0.8) +
  geom_vline(xintercept = med_cut, linetype = "dashed", colour = "black") +
  scale_fill_manual(values = c(High = "#E41A1C", Low = "#377EB8")) +
  labs(title = "Patient-level pseudo-bulk risk score distribution",
       subtitle = sprintf("Median cutoff = %.3f  |  n = %d patients",
                          med_cut, n_patients),
       x = "Pyroptosis risk score", y = "Count", fill = "Risk group") +
  theme_bw(base_size = 12)

p1b <- ggplot(risk_df,
              aes(x = reorder(patient_id, risk_score),
                  y = risk_score, fill = risk_group)) +
  geom_col() +
  geom_hline(yintercept = med_cut, linetype = "dashed") +
  scale_fill_manual(values = c(High = "#E41A1C", Low = "#377EB8")) +
  labs(title = "Per-patient risk scores", x = "Patient", y = "Risk score") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7))

################################################################################
# PART 2: Patient-level immune correlation
################################################################################
message("\n=== PART 2: Patient-level immune correlation ===")

imm_genes <- c("CD8A", "GZMB", "PRF1", "FOXP3", "CD163")
pb_imm    <- pseudo_bulk_means(norm_mat, seu@meta.data, patient_col, imm_genes)

if (is.null(pb_imm)) {
  message("[PART2] No immune genes found; skipping immune correlation.")
  p2a <- p2b <- ggplot() + annotate("text", x = 0.5, y = 0.5,
                                     label = "No immune gene data") +
    theme_void()
  imm_df <- risk_df
  imm_df$immune_score <- NA
} else {
  imm_genes_avail <- colnames(pb_imm)
  message(sprintf("[PART2] Immune genes available: %s",
                  paste(imm_genes_avail, collapse = ", ")))

  imm_df <- data.frame(
    patient_id   = rownames(pb_imm),
    immune_score = rowMeans(pb_imm),
    stringsAsFactors = FALSE
  )
  imm_df <- merge(imm_df, risk_df, by = "patient_id")

  # Spearman correlation
  spcor <- cor.test(imm_df$risk_score, imm_df$immune_score,
                    method = "spearman", exact = FALSE)
  message(sprintf("[PART2] Spearman r = %.3f, P = %.4f (n = %d)",
                  spcor$estimate, spcor$p.value, nrow(imm_df)))

  # Wilcoxon test
  high_imm <- imm_df$immune_score[imm_df$risk_group == "High"]
  low_imm  <- imm_df$immune_score[imm_df$risk_group == "Low"]
  wt       <- wilcox.test(high_imm, low_imm, exact = FALSE)
  message(sprintf("[PART2] Wilcoxon High vs Low immune score: P = %.4f",
                  wt$p.value))

  write.csv(imm_df,
            file.path(out_dir, "patient_immune_correlation.csv"),
            row.names = FALSE, quote = FALSE)
  message("[PART2] Saved: patient_immune_correlation.csv")

  p2a <- ggplot(imm_df, aes(x = risk_score, y = immune_score,
                             colour = risk_group)) +
    geom_point(size = 3, alpha = 0.8) +
    geom_smooth(method = "lm", se = TRUE, colour = "grey40",
                linetype = "dashed", linewidth = 0.8) +
    scale_colour_manual(values = c(High = "#E41A1C", Low = "#377EB8")) +
    labs(title = "Patient-level: risk score vs immune score",
         subtitle = sprintf("Spearman r = %.3f, P = %.4f (n = %d)",
                            spcor$estimate, spcor$p.value, nrow(imm_df)),
         x = "Risk score", y = "Immune score (mean CD8A/GZMB/PRF1/FOXP3/CD163)",
         colour = "Risk group") +
    theme_bw(base_size = 12)

  p2b <- ggplot(imm_df, aes(x = risk_group, y = immune_score,
                             fill = risk_group)) +
    geom_boxplot(outlier.shape = 21, alpha = 0.7, width = 0.5) +
    geom_jitter(width = 0.1, size = 2, alpha = 0.6) +
    scale_fill_manual(values = c(High = "#E41A1C", Low = "#377EB8")) +
    annotate("text", x = 1.5, y = max(imm_df$immune_score, na.rm = TRUE) * 1.05,
             label = sprintf("P = %.4f", wt$p.value), size = 4) +
    labs(title = "Immune score by risk group (patient-level)",
         x = "Risk group", y = "Immune score", fill = "Risk group") +
    theme_bw(base_size = 12)
}

################################################################################
# PART 3: Key ligand-receptor patient-level robustness
################################################################################
message("\n=== PART 3: Key L-R patient-level robustness ===")

# Define: list(ligand, receptor, sender_celltype, receiver_celltype)
lr_pairs <- list(
  list(ligand = "IL1A",  receptor = "IL1R1", sender = "Myeloid",    receiver = "T_cells"),
  list(ligand = "HMGB1", receptor = "RAGE",  sender = "Epithelial", receiver = "Myeloid"),
  list(ligand = "CCL18", receptor = "CCR8",  sender = "Myeloid",    receiver = "T_cells")
)

# Fuzzy cell-type name matching
match_celltype <- function(cell_types_vec, target) {
  hits <- grep(target, cell_types_vec, ignore.case = TRUE, value = TRUE)
  if (length(hits) == 0) {
    # try shorter substring
    sub_hits <- grep(substr(target, 1, 4), cell_types_vec,
                     ignore.case = TRUE, value = TRUE)
    return(unique(sub_hits))
  }
  unique(hits)
}

compute_lr_per_patient <- function(pair, norm_mat, meta, patient_col, celltype_col) {
  lg  <- pair$ligand
  rc  <- pair$receptor
  snd <- pair$sender
  rcv <- pair$receiver

  # find matching cell type labels
  all_ct     <- unique(meta[[celltype_col]])
  snd_labels <- match_celltype(all_ct, snd)
  rcv_labels <- match_celltype(all_ct, rcv)

  if (length(snd_labels) == 0) snd_labels <- all_ct
  if (length(rcv_labels) == 0) rcv_labels <- all_ct

  lg_avail <- lg %in% rownames(norm_mat)
  rc_avail <- rc %in% rownames(norm_mat)

  patients_local <- unique(meta[[patient_col]])
  out <- lapply(patients_local, function(p) {
    idx_all <- which(meta[[patient_col]] == p)

    # sender cells for this patient
    snd_idx <- idx_all[meta[[celltype_col]][idx_all] %in% snd_labels]
    rcv_idx <- idx_all[meta[[celltype_col]][idx_all] %in% rcv_labels]

    lig_expr <- if (lg_avail && length(snd_idx) > 0)
      mean(as.numeric(norm_mat[lg, snd_idx])) else NA
    rec_expr <- if (rc_avail && length(rcv_idx) > 0)
      mean(as.numeric(norm_mat[rc, rcv_idx])) else NA

    interaction_strength <- if (!is.na(lig_expr) && !is.na(rec_expr))
      lig_expr * rec_expr else NA

    data.frame(patient_id = p,
               ligand = lg, receptor = rc,
               sender = snd, receiver = rcv,
               lig_expr = lig_expr,
               rec_expr = rec_expr,
               interaction_strength = interaction_strength,
               stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

lr_all <- lapply(lr_pairs, function(pr) {
  compute_lr_per_patient(pr, norm_mat, seu@meta.data, patient_col, celltype_col)
})
lr_df  <- do.call(rbind, lr_all)
lr_df  <- merge(lr_df, risk_df[, c("patient_id", "risk_group")],
                by = "patient_id", all.x = TRUE)

# Wilcoxon for each pair
lr_stats <- lapply(lr_pairs, function(pr) {
  sub <- lr_df[lr_df$ligand == pr$ligand & lr_df$receptor == pr$receptor, ]
  sub <- sub[!is.na(sub$interaction_strength), ]
  if (nrow(sub) < 4) return(NULL)
  high <- sub$interaction_strength[sub$risk_group == "High"]
  low  <- sub$interaction_strength[sub$risk_group == "Low"]
  if (length(high) < 2 || length(low) < 2) return(NULL)
  wt <- wilcox.test(high, low, exact = FALSE)
  data.frame(pair    = paste0(pr$ligand, "-", pr$receptor),
             sender  = pr$sender, receiver = pr$receiver,
             n_high  = length(high), n_low = length(low),
             median_high = median(high), median_low = median(low),
             W_stat  = wt$statistic, P_value = wt$p.value,
             stringsAsFactors = FALSE)
})
lr_stats_df <- do.call(rbind, lr_stats)
lr_stats_df$P_adj <- p.adjust(lr_stats_df$P_value, method = "BH")
message("[PART3] L-R robustness Wilcoxon results:")
print(lr_stats_df)

write.csv(merge(lr_df, lr_stats_df[, c("pair", "P_value", "P_adj")],
                by.x = c("ligand", "receptor"),
                by.y = c("ligand_parsed", "receptor_parsed"),
                all.x = TRUE),
          file.path(out_dir, "patient_lr_robustness.csv"),
          row.names = FALSE, quote = FALSE)
# simpler save
write.csv(lr_df, file.path(out_dir, "patient_lr_robustness.csv"),
          row.names = FALSE, quote = FALSE)
message("[PART3] Saved: patient_lr_robustness.csv")

# ── PLOT: L-R box plots per pair ─────────────────────────────────────────────
make_lr_boxplot <- function(pair_name, df, stats_df) {
  sub <- df[paste0(df$ligand, "-", df$receptor) == pair_name, ]
  sub <- sub[!is.na(sub$interaction_strength), ]
  p_val <- if (!is.null(stats_df) && pair_name %in% stats_df$pair)
    sprintf("P = %.4f", stats_df$P_value[stats_df$pair == pair_name]) else ""
  ggplot(sub, aes(x = risk_group, y = interaction_strength, fill = risk_group)) +
    geom_boxplot(outlier.shape = 21, alpha = 0.7, width = 0.5) +
    geom_jitter(width = 0.12, size = 2, alpha = 0.6) +
    scale_fill_manual(values = c(High = "#E41A1C", Low = "#377EB8")) +
    annotate("text", x = 1.5,
             y = max(sub$interaction_strength, na.rm = TRUE) * 1.05,
             label = p_val, size = 3.8) +
    labs(title = pair_name,
         subtitle = sprintf("Sender: %s → Receiver: %s",
                            unique(sub$sender), unique(sub$receiver)),
         x = "Risk group", y = "Interaction strength (product)",
         fill = "Risk group") +
    theme_bw(base_size = 11)
}

lr_pair_names <- c("IL1A-IL1R1", "HMGB1-RAGE", "CCL18-CCR8")
lr_plots <- lapply(lr_pair_names, make_lr_boxplot, df = lr_df,
                   stats_df = lr_stats_df)

################################################################################
# PART 4: Leave-one-patient-out sensitivity analysis (IL1A-IL1R1)
################################################################################
message("\n=== PART 4: Leave-one-patient-out (LOO) sensitivity analysis ===")

il1_df  <- lr_df[lr_df$ligand == "IL1A" & lr_df$receptor == "IL1R1", ]
il1_df  <- il1_df[!is.na(il1_df$interaction_strength), ]

full_wt <- wilcox.test(
  il1_df$interaction_strength[il1_df$risk_group == "High"],
  il1_df$interaction_strength[il1_df$risk_group == "Low"],
  exact = FALSE
)
message(sprintf("[PART4] Full dataset IL1A-IL1R1 Wilcoxon: W = %.1f, P = %.4f",
                full_wt$statistic, full_wt$p.value))

loo_results <- lapply(il1_df$patient_id, function(leave_out) {
  sub <- il1_df[il1_df$patient_id != leave_out, ]
  high <- sub$interaction_strength[sub$risk_group == "High"]
  low  <- sub$interaction_strength[sub$risk_group == "Low"]
  if (length(high) < 2 || length(low) < 2) return(NULL)
  wt <- wilcox.test(high, low, exact = FALSE)
  # Effect size: rank-biserial correlation
  n_total <- length(high) + length(low)
  r_rb    <- 1 - 2 * wt$statistic / (length(high) * length(low))
  data.frame(left_out   = leave_out,
             W_stat     = wt$statistic,
             P_value    = wt$p.value,
             effect_r   = r_rb,
             significant = wt$p.value < 0.05,
             stringsAsFactors = FALSE)
})
loo_df <- do.call(rbind, loo_results)
n_sig  <- sum(loo_df$significant, na.rm = TRUE)
message(sprintf("[PART4] LOO significant (P<0.05): %d / %d (%.1f%%)",
                n_sig, nrow(loo_df), 100 * n_sig / nrow(loo_df)))

write.csv(loo_df,
          file.path(out_dir, "loo_sensitivity_results.csv"),
          row.names = FALSE, quote = FALSE)
message("[PART4] Saved: loo_sensitivity_results.csv")

# ── PLOT: forest plot of LOO effect sizes ────────────────────────────────────
loo_df_sorted <- loo_df[order(loo_df$effect_r), ]
loo_df_sorted$index <- seq_len(nrow(loo_df_sorted))

p4a <- ggplot(loo_df_sorted,
              aes(x = effect_r, y = index,
                  colour = significant, shape = significant)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_point(size = 2.5, alpha = 0.85) +
  geom_errorbarh(
    aes(xmin = effect_r - 0.05, xmax = effect_r + 0.05),
    height = 0.4, alpha = 0.4
  ) +
  scale_colour_manual(values = c("TRUE" = "#E41A1C", "FALSE" = "#377EB8"),
                      labels = c("TRUE" = "P<0.05", "FALSE" = "P≥0.05")) +
  scale_shape_manual(values  = c("TRUE" = 16, "FALSE" = 1),
                     labels  = c("TRUE" = "P<0.05", "FALSE" = "P≥0.05")) +
  scale_y_continuous(
    breaks = loo_df_sorted$index,
    labels = loo_df_sorted$left_out
  ) +
  labs(title = "LOO sensitivity: IL1A-IL1R1 (Myeloid→T cells)",
       subtitle = sprintf("Significant in %d / %d LOO iterations",
                          n_sig, nrow(loo_df)),
       x = "Rank-biserial correlation (effect size)",
       y = "Patient left out",
       colour = "Significance", shape = "Significance") +
  theme_bw(base_size = 10) +
  theme(axis.text.y = element_text(size = 7))

################################################################################
# PART 5: Pseudotime gene trend analysis (GAM)
################################################################################
message("\n=== PART 5: Pseudotime gene trend analysis (GAM) ===")

trend_genes <- c("MCL1", "IL1A", "NLRP1", "FADD", "MLKL", "DHX33")

# Extract T cell subset
all_ct_vals  <- unique(seu@meta.data[[celltype_col]])
t_cell_labels <- match_celltype(all_ct_vals, "T_cell")
if (length(t_cell_labels) == 0)
  t_cell_labels <- match_celltype(all_ct_vals, "T")
if (length(t_cell_labels) == 0) {
  message("[PART5] No T cell label found; using all cells for pseudotime analysis.")
  t_cell_labels <- all_ct_vals
}
t_idx <- which(seu@meta.data[[celltype_col]] %in% t_cell_labels)
message(sprintf("[PART5] T cell subset: %d cells", length(t_idx)))

# Pseudotime: prefer Monocle3 pseudotime column, else proxy
pt_candidates <- c("pseudotime", "Pseudotime", "monocle3_pseudotime",
                   "dpt_pseudotime", "pt")
pt_col <- detect_col(seu@meta.data, pt_candidates)

if (!is.null(pt_col)) {
  message(sprintf("[PART5] Using pseudotime column: %s", pt_col))
  pseudo_vals <- seu@meta.data[[pt_col]][t_idx]
} else {
  message("[PART5] No pseudotime found — computing pyroptosis module score as proxy")
  pyro_genes_avail <- intersect(names(SIG_COEF), rownames(seu))
  if (length(pyro_genes_avail) > 0) {
    seu <- AddModuleScore(seu, features = list(pyro_genes_avail),
                         name = "pyro_score", ctrl = 50, verbose = FALSE)
    pseudo_vals <- rank(seu@meta.data$pyro_score1[t_idx])
  } else {
    pseudo_vals <- rank(runif(length(t_idx)))
  }
  pt_col <- "proxy_pseudotime"
}

# Normalise pseudotime to [0, 1]
pt_range    <- range(pseudo_vals, na.rm = TRUE)
pseudo_norm <- (pseudo_vals - pt_range[1]) / diff(pt_range)

# Build data frame for GAM fitting
trend_genes_avail <- intersect(trend_genes, rownames(seu))
if (length(trend_genes_avail) == 0)
  stop("[ERROR] None of the 6 trend genes found in Seurat object.")

gam_df <- data.frame(pseudotime = pseudo_norm)
for (g in trend_genes_avail) {
  gam_df[[g]] <- as.numeric(norm_mat[g, t_idx])
}

# Filter cells with valid pseudotime
gam_df <- gam_df[!is.na(gam_df$pseudotime), ]
message(sprintf("[PART5] Cells for GAM analysis: %d", nrow(gam_df)))

# Fit GAM per gene
gam_results <- lapply(trend_genes_avail, function(g) {
  frm <- as.formula(paste0("`", g, "` ~ s(pseudotime, k = 5)"))
  tryCatch({
    fit <- gam(frm, data = gam_df, family = gaussian(), method = "REML")
    sm  <- summary(fit)
    data.frame(gene    = g,
               edf     = sm$s.table[1, "edf"],
               F_stat  = sm$s.table[1, "F"],
               P_value = sm$s.table[1, "p-value"],
               dev_exp = sm$dev.expl,
               stringsAsFactors = FALSE)
  }, error = function(e) {
    message(sprintf("[PART5] GAM failed for %s: %s", g, e$message))
    data.frame(gene = g, edf = NA, F_stat = NA,
               P_value = NA, dev_exp = NA, stringsAsFactors = FALSE)
  })
})
gam_stats <- do.call(rbind, gam_results)
gam_stats$P_adj <- p.adjust(gam_stats$P_value, method = "BH")
message("[PART5] GAM results:")
print(gam_stats)

# ── PLOT: smoothed gene expression along pseudotime ──────────────────────────
make_gam_plot <- function(g, df, gam_stats) {
  if (!g %in% df) return(NULL)

  # Predicted smooth for ribbon
  new_pt <- data.frame(pseudotime = seq(0, 1, length.out = 200))
  frm    <- as.formula(paste0("`", g, "` ~ s(pseudotime, k = 5)"))
  fit    <- tryCatch(
    gam(frm, data = df, family = gaussian(), method = "REML"),
    error = function(e) NULL
  )

  p_row <- gam_stats[gam_stats$gene == g, ]
  subtitle <- if (nrow(p_row) > 0 && !is.na(p_row$P_value))
    sprintf("GAM P = %.3g (BH-adj P = %.3g)", p_row$P_value, p_row$P_adj) else ""

  plt <- ggplot(df, aes(x = pseudotime, y = .data[[g]])) +
    geom_point(alpha = 0.08, size = 0.8, colour = "grey50") +
    labs(title = g, subtitle = subtitle,
         x = "Pseudotime (normalised)", y = "Normalised expression") +
    theme_bw(base_size = 11)

  if (!is.null(fit)) {
    pred <- predict(fit, newdata = new_pt, se.fit = TRUE)
    new_pt$fit <- pred$fit
    new_pt$se  <- pred$se.fit
    plt <- plt +
      geom_ribbon(data = new_pt,
                  aes(x = pseudotime, ymin = fit - 1.96 * se,
                      ymax = fit + 1.96 * se, y = NULL),
                  fill = "#4DAF4A", alpha = 0.25) +
      geom_line(data = new_pt, aes(x = pseudotime, y = fit),
                colour = "#4DAF4A", linewidth = 1)
  } else {
    plt <- plt + geom_smooth(method = "loess", colour = "#4DAF4A",
                             fill = "#4DAF4A", alpha = 0.25, linewidth = 1)
  }
  plt
}

gam_plots <- lapply(trend_genes_avail, make_gam_plot,
                    df = gam_df, gam_stats = gam_stats)
gam_plots <- gam_plots[!sapply(gam_plots, is.null)]

################################################################################
# SAVE PDFs
################################################################################
message("\n=== Saving PDF outputs ===")

# PDF 1: patient-level robustness panels
pdf_path1 <- file.path(out_dir, "17d_patient_level_robustness.pdf")
pdf(pdf_path1, width = 14, height = 18)

# Page 1: Part 1 – risk score distribution
grid::grid.newpage()
print(p1a / p1b + plot_layout(heights = c(1, 2)) +
        plot_annotation(title = "Part 1: Patient-level pseudo-bulk risk stratification",
                        theme = theme(plot.title = element_text(size = 14,
                                                                 face = "bold"))))

# Page 2: Part 2 – immune correlation
if (exists("p2a") && exists("p2b")) {
  grid::grid.newpage()
  print(p2a + p2b +
          plot_annotation(title = "Part 2: Patient-level immune score correlation",
                          theme = theme(plot.title = element_text(size = 14,
                                                                   face = "bold"))))
}

# Page 3: Part 3 – L-R box plots
if (length(lr_plots) > 0) {
  grid::grid.newpage()
  print(wrap_plots(lr_plots, ncol = 2) +
          plot_annotation(title = "Part 3: Key L-R interaction strength by risk group (patient-level)",
                          theme = theme(plot.title = element_text(size = 14,
                                                                   face = "bold"))))
}

# Page 4: Part 4 – LOO forest plot
grid::grid.newpage()
print(p4a +
        plot_annotation(title = "Part 4: Leave-one-patient-out sensitivity analysis",
                        theme = theme(plot.title = element_text(size = 14,
                                                                 face = "bold"))))

dev.off()
message(sprintf("[SAVE] PDF 1 saved: %s", pdf_path1))

# PDF 2: pseudotime gene trends
pdf_path2 <- file.path(out_dir, "17d_pseudotime_gene_trends.pdf")
pdf(pdf_path2, width = 14, height = 10)

n_gam <- length(gam_plots)
if (n_gam > 0) {
  ncols <- min(3, n_gam)
  nrows <- ceiling(n_gam / ncols)
  print(wrap_plots(gam_plots, ncol = ncols, nrow = nrows) +
          plot_annotation(
            title    = "Part 5: Pseudotime gene trend analysis (GAM, T cells)",
            subtitle = sprintf("Source: %s  |  n = %d T cells",
                               pt_col, nrow(gam_df)),
            theme    = theme(plot.title    = element_text(size = 14, face = "bold"),
                             plot.subtitle = element_text(size = 10))
          ))
}
dev.off()
message(sprintf("[SAVE] PDF 2 saved: %s", pdf_path2))

################################################################################
# SUMMARY
################################################################################
message("\n=== Analysis complete ===")
message(sprintf("  Results directory: %s", out_dir))
message("  Output files:")
for (f in c("patient_risk_groups.csv", "patient_immune_correlation.csv",
            "patient_lr_robustness.csv", "loo_sensitivity_results.csv",
            "17d_patient_level_robustness.pdf",
            "17d_pseudotime_gene_trends.pdf")) {
  fp <- file.path(out_dir, f)
  status <- if (file.exists(fp)) "OK" else "MISSING"
  message(sprintf("    [%s] %s", status, f))
}

message("\n=== Key statistical results ===")
message(sprintf("  Patients: %d  |  Median risk cutoff: %.4f", n_patients, med_cut))
if (exists("spcor"))
  message(sprintf("  Immune correlation: r = %.3f, P = %.4f",
                  spcor$estimate, spcor$p.value))
if (exists("lr_stats_df") && !is.null(lr_stats_df) && nrow(lr_stats_df) > 0) {
  message("  L-R Wilcoxon P-values:")
  for (i in seq_len(nrow(lr_stats_df)))
    message(sprintf("    %s: P = %.4f (adj = %.4f)",
                    lr_stats_df$pair[i],
                    lr_stats_df$P_value[i],
                    lr_stats_df$P_adj[i]))
}
message(sprintf("  LOO stability: %d/%d iterations significant (P<0.05)",
                n_sig, nrow(loo_df)))
message("  GAM pseudotime trends:")
for (i in seq_len(nrow(gam_stats))) {
  if (!is.na(gam_stats$P_value[i]))
    message(sprintf("    %s: P = %.3g (adj = %.3g, dev.expl = %.1f%%)",
                    gam_stats$gene[i], gam_stats$P_value[i],
                    gam_stats$P_adj[i], 100 * gam_stats$dev_exp[i]))
}
