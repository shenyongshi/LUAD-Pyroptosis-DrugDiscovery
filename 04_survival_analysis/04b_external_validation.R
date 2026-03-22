#!/usr/bin/env Rscript
# ============================================================================
# Step 04b: GEO External Validation of 6-Gene Pyroptosis Signature in LUAD
# Validates the TCGA-derived Cox model in GSE72094 and GSE31210
# Output: Fig_S1a, Fig_S1b (KM curves), external_validation_results.csv
# ============================================================================

# --- Load packages (install if missing) ---
required_pkgs <- c("survival", "survminer", "GEOquery", "ggplot2", "dplyr")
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
library(GEOquery)
library(ggplot2)
library(dplyr)

options(timeout = 300)

# ============================================================================
# Configuration
# ============================================================================
proj_dir <- "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
out_dir  <- file.path(proj_dir, "04_survival_analysis")
geo_cache <- file.path(proj_dir, "01_data", "GEO_cache")
dir.create(geo_cache, showWarnings = FALSE, recursive = TRUE)

# 6-gene signature
sig_genes <- c("FADD", "IL1A", "NLRP1", "MCL1", "DHX33", "MLKL")

# Load Cox model coefficients from TCGA training
cox_model <- readRDS(file.path(out_dir, "cox_stepAIC_model.rds"))
cox_coefs <- coef(cox_model)
cat("=== TCGA Cox model coefficients ===\n")
print(cox_coefs)

# Clean coefficient names (remove backticks if present)
names(cox_coefs) <- gsub("`", "", names(cox_coefs))

# Verify all 6 genes are in the model
stopifnot(all(sig_genes %in% names(cox_coefs)))

# ============================================================================
# Helper: Download GEO with retries
# ============================================================================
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

# ============================================================================
# Helper: Get GPL annotation (probe to gene mapping)
# ============================================================================
get_probe_gene_map <- function(eset, gpl_id = NULL) {
  # First try fData
  fdata <- fData(eset)

  # Look for gene symbol column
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
    return(data.frame(
      probe = rownames(fdata),
      gene = as.character(fdata[[gene_col]]),
      stringsAsFactors = FALSE
    ))
  }

  # If fData is empty/unusable, download GPL annotation
  if (is.null(gpl_id)) {
    gpl_id <- annotation(eset)
  }
  cat("  Downloading GPL annotation:", gpl_id, "\n")

  gpl <- tryCatch({
    getGEO(gpl_id, destdir = geo_cache)
  }, error = function(e) {
    cat("  GPL download failed, trying Table method...\n")
    NULL
  })

  if (!is.null(gpl)) {
    gpl_table <- Table(gpl)
    gene_col <- NULL
    for (candidate in c("Gene Symbol", "Gene symbol", "gene_symbol", "GENE_SYMBOL",
                         "Symbol", "Gene.Symbol", "GENE", "ORF", "gene_assignment")) {
      if (candidate %in% colnames(gpl_table)) {
        gene_col <- candidate
        break
      }
    }
    if (is.null(gene_col)) {
      idx <- grep("gene.*symbol|^symbol$|gene.assign", colnames(gpl_table), ignore.case = TRUE)
      if (length(idx) > 0) gene_col <- colnames(gpl_table)[idx[1]]
    }

    if (!is.null(gene_col)) {
      id_col <- "ID"
      if (!"ID" %in% colnames(gpl_table)) id_col <- colnames(gpl_table)[1]

      cat("  Using GPL column:", gene_col, "\n")
      return(data.frame(
        probe = as.character(gpl_table[[id_col]]),
        gene = as.character(gpl_table[[gene_col]]),
        stringsAsFactors = FALSE
      ))
    }
  }

  stop("Could not find probe-to-gene mapping for ", gpl_id)
}

# ============================================================================
# Helper: Map probes to signature genes and extract expression
# ============================================================================
map_sig_genes <- function(expr_mat, probe_gene_map) {
  pg <- probe_gene_map
  pg <- pg[!is.na(pg$gene) & pg$gene != "", ]

  # Expand multi-gene entries (separated by /// or //)
  expanded <- do.call(rbind, lapply(seq_len(nrow(pg)), function(i) {
    genes <- unlist(strsplit(pg$gene[i], " *///? *"))
    data.frame(probe = pg$probe[i], gene = trimws(genes), stringsAsFactors = FALSE)
  }))

  # Filter to signature genes and probes present in expression matrix
  sig_probes <- expanded[expanded$gene %in% sig_genes & expanded$probe %in% rownames(expr_mat), ]

  cat("  Probes found per gene:\n")
  print(table(sig_probes$gene))

  if (nrow(sig_probes) == 0) stop("No probes found for signature genes")

  # Best probe per gene (highest mean expression)
  sig_probes$mean_expr <- sapply(sig_probes$probe, function(p) mean(expr_mat[p, ], na.rm = TRUE))
  best <- sig_probes %>% group_by(gene) %>% slice_max(mean_expr, n = 1, with_ties = FALSE) %>% ungroup()

  cat("  Best probes:\n")
  print(as.data.frame(best[, c("gene", "probe", "mean_expr")]))

  # Extract expression
  gene_expr <- matrix(NA, nrow = nrow(best), ncol = ncol(expr_mat))
  rownames(gene_expr) <- best$gene
  colnames(gene_expr) <- colnames(expr_mat)
  for (i in seq_len(nrow(best))) {
    gene_expr[best$gene[i], ] <- expr_mat[best$probe[i], ]
  }

  # Log transform if needed (Affymetrix usually already log2)
  max_val <- max(gene_expr, na.rm = TRUE)
  if (max_val > 30) {
    cat("  Applying log2(x+1) transform (max =", max_val, ")\n")
    gene_expr <- log2(gene_expr + 1)
  } else {
    cat("  Data already log-scale (max =", round(max_val, 2), ")\n")
  }

  return(gene_expr)
}

# ============================================================================
# Helper: Extract survival data from pData
# ============================================================================
extract_survival <- function(pdata, gse_id) {
  cat("  Searching for survival columns in", gse_id, "...\n")

  # Print all columns for debugging
  cat("  Available pData columns:\n")
  for (cn in colnames(pdata)) {
    vals <- head(unique(as.character(pdata[[cn]])), 4)
    # Only print columns that look potentially relevant
    cn_lower <- tolower(cn)
    vals_str <- paste(vals, collapse = " | ")
    if (grepl("surviv|death|dead|alive|vital|status|month|year|day|time|os|rfs|dfs|event|follow|relapse|recur|censor",
              paste(cn_lower, tolower(vals_str)), ignore.case = TRUE)) {
      cat("    ", cn, ":", vals_str, "\n")
    }
  }

  surv_time <- NULL
  surv_event <- NULL
  time_unit <- "days"

  if (gse_id == "GSE72094") {
    # GSE72094: look for OS time and status in columns
    for (cn in colnames(pdata)) {
      cn_lower <- tolower(cn)
      vals <- as.character(pdata[[cn]])

      if (grepl("month", cn_lower) && grepl("os|overall|survival|time", cn_lower)) {
        surv_time <- as.numeric(vals)
        time_unit <- "months"
        cat("  -> Time column:", cn, "(months)\n")
      } else if (grepl("day", cn_lower) && grepl("os|overall|survival|time", cn_lower)) {
        surv_time <- as.numeric(vals)
        time_unit <- "days"
        cat("  -> Time column:", cn, "(days)\n")
      }

      if (grepl("status|vital|dead|alive|event", cn_lower) && !grepl("smoking|mutation|egfr|kras", cn_lower)) {
        if (length(unique(vals[!is.na(vals)])) <= 5) {
          surv_event <- vals
          cat("  -> Event column:", cn, "values:", paste(unique(vals), collapse = ", "), "\n")
        }
      }
    }

    # Also search in characteristics columns for embedded values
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
            cat("  -> Embedded time in:", cn, "(", time_unit, ")\n")
          }
        }
        if (is.null(surv_event) && any(grepl("status|vital|dead|alive|death|event", vals, ignore.case = TRUE))) {
          parsed <- gsub(".*:\\s*", "", vals)
          if (length(unique(parsed[!is.na(parsed)])) <= 5) {
            surv_event <- parsed
            cat("  -> Embedded event in:", cn, "\n")
          }
        }
      }
    }
  } else if (gse_id == "GSE31210") {
    # GSE31210: specific column names known
    # Time: "days before death/censor:ch1"
    # Event: "death:ch1" (values: "dead", "alive")
    if ("days before death/censor:ch1" %in% colnames(pdata)) {
      surv_time <- suppressWarnings(as.numeric(as.character(pdata[["days before death/censor:ch1"]])))
      time_unit <- "days"
      cat("  -> Time column: days before death/censor:ch1 (days)\n")
    }
    if ("death:ch1" %in% colnames(pdata)) {
      surv_event <- as.character(pdata[["death:ch1"]])
      cat("  -> Event column: death:ch1, values:", paste(unique(surv_event), collapse = ", "), "\n")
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

  # Convert time to days
  if (is.null(surv_time)) surv_time <- rep(NA_real_, nrow(pdata))
  if (time_unit == "months") surv_time <- surv_time * 30.44
  if (time_unit == "years") surv_time <- surv_time * 365.25

  cat("  Survival data summary: time range [",
      round(min(surv_time, na.rm = TRUE)), "-", round(max(surv_time, na.rm = TRUE)),
      "] days, events:", sum(surv_event_num == 1, na.rm = TRUE),
      ", censored:", sum(surv_event_num == 0, na.rm = TRUE),
      ", NA:", sum(is.na(surv_event_num) | is.na(surv_time)), "\n")

  return(list(time = surv_time, event = surv_event_num))
}

# ============================================================================
# Helper: Build validation result
# ============================================================================
run_validation <- function(gene_expr, surv_time, surv_event, gse_id) {
  avail_genes <- intersect(sig_genes, rownames(gene_expr))

  val_df <- data.frame(
    sample = colnames(gene_expr),
    OS_time = surv_time,
    OS_status = surv_event,
    stringsAsFactors = FALSE
  )
  for (g in avail_genes) {
    val_df[[g]] <- gene_expr[g, ]
  }

  val_df <- val_df %>% filter(!is.na(OS_time) & !is.na(OS_status) & OS_time > 0)
  cat("  Valid samples:", nrow(val_df), "| Events:", sum(val_df$OS_status == 1),
      "| Censored:", sum(val_df$OS_status == 0), "\n")

  if (nrow(val_df) < 20) stop("Too few samples with valid survival data")
  if (sum(val_df$OS_status == 1) < 5) stop("Too few events for survival analysis")

  # Calculate risk score using TCGA coefficients
  coefs_use <- cox_coefs[names(cox_coefs) %in% avail_genes]
  risk_score <- rep(0, nrow(val_df))
  for (g in names(coefs_use)) {
    risk_score <- risk_score + coefs_use[g] * val_df[[g]]
  }
  val_df$risk_score <- risk_score
  val_df$risk_group <- factor(
    ifelse(risk_score > median(risk_score), "High Risk", "Low Risk"),
    levels = c("High Risk", "Low Risk")
  )

  cat("  Risk groups - High:", sum(val_df$risk_group == "High Risk"),
      " Low:", sum(val_df$risk_group == "Low Risk"), "\n")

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
  cat("  Cox HR =", round(exp(coef(cox_val)), 3), "\n")

  list(
    gse_id = gse_id,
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
}

# ============================================================================
# Helper: Plot KM curve
# ============================================================================
plot_km_validation <- function(result, filename) {
  val_df <- result$val_df

  annot_text <- paste0(
    "C-index = ", round(result$c_index, 3),
    " (SE = ", round(result$c_index_se, 3), ")"
  )

  p <- ggsurvplot(
    result$km_fit,
    data = val_df,
    pval = TRUE,
    pval.method = TRUE,
    risk.table = TRUE,
    risk.table.col = "strata",
    risk.table.height = 0.25,
    palette = c("#E74C3C", "#3498DB"),
    legend.labs = c("High Risk", "Low Risk"),
    legend.title = "Risk Group",
    xlab = "Time (Days)",
    ylab = "Overall Survival Probability",
    title = paste0("External Validation: ", result$gse_id,
                   " (n=", result$n_total, ")"),
    ggtheme = theme_minimal() +
      theme(
        plot.title = element_text(face = "bold", size = 13),
        legend.text = element_text(size = 10)
      ),
    surv.median.line = "hv",
    conf.int = FALSE
  )

  # Add C-index annotation
  p$plot <- p$plot +
    annotate("text", x = Inf, y = 0.05, label = annot_text,
             hjust = 1.1, vjust = 0, size = 4, fontface = "italic", color = "grey30")

  pdf(file.path(out_dir, filename), width = 8, height = 7)
  print(p)
  dev.off()

  cat("  Saved:", filename, "\n")
}

# ============================================================================
# Process GSE72094
# ============================================================================
cat("\n####################################################################\n")
cat("# Validation Dataset 1: GSE72094 (LUAD, Affymetrix)\n")
cat("####################################################################\n")

gse72094 <- tryCatch({
  eset <- download_geo("GSE72094", geo_cache)

  # Get probe-gene mapping
  pg_map <- get_probe_gene_map(eset)

  # Map to signature genes
  gene_expr <- map_sig_genes(exprs(eset), pg_map)

  # Extract survival
  pdata <- pData(eset)
  surv <- extract_survival(pdata, "GSE72094")

  # Run validation
  run_validation(gene_expr, surv$time, surv$event, "GSE72094")
}, error = function(e) {
  cat("ERROR processing GSE72094:", e$message, "\n")
  cat(traceback(), "\n")
  NULL
})

# ============================================================================
# Process GSE31210
# ============================================================================
cat("\n####################################################################\n")
cat("# Validation Dataset 2: GSE31210 (LUAD, Stage I-II)\n")
cat("####################################################################\n")

gse31210 <- tryCatch({
  eset <- download_geo("GSE31210", geo_cache)

  # Get probe-gene mapping
  pg_map <- get_probe_gene_map(eset)

  # Map to signature genes
  gene_expr <- map_sig_genes(exprs(eset), pg_map)

  # Extract survival
  pdata <- pData(eset)
  surv <- extract_survival(pdata, "GSE31210")

  # Run validation
  run_validation(gene_expr, surv$time, surv$event, "GSE31210")
}, error = function(e) {
  cat("ERROR processing GSE31210:", e$message, "\n")
  cat(traceback(), "\n")
  NULL
})

# ============================================================================
# Generate KM plots
# ============================================================================
cat("\n=== Generating KM plots ===\n")

if (!is.null(gse72094)) {
  plot_km_validation(gse72094, "Fig_S1a_GSE72094_KM.pdf")
}

if (!is.null(gse31210)) {
  plot_km_validation(gse31210, "Fig_S1b_GSE31210_KM.pdf")
}

# ============================================================================
# Save validation results
# ============================================================================
cat("\n=== Saving validation results ===\n")

results_list <- list()

if (!is.null(gse72094)) {
  results_list[[length(results_list) + 1]] <- data.frame(
    Dataset = "GSE72094",
    Platform = "Affymetrix",
    Description = "LUAD with clinical data",
    N_total = gse72094$n_total,
    N_events = gse72094$n_events,
    Genes_used = paste(gse72094$genes_used, collapse = "; "),
    N_genes = length(gse72094$genes_used),
    C_index = round(gse72094$c_index, 4),
    C_index_SE = round(gse72094$c_index_se, 4),
    LogRank_p = gse72094$logrank_p,
    Cox_HR = round(exp(coef(gse72094$cox_val)), 4),
    Cox_p = summary(gse72094$cox_val)$coefficients[1, 5],
    stringsAsFactors = FALSE
  )
}

if (!is.null(gse31210)) {
  results_list[[length(results_list) + 1]] <- data.frame(
    Dataset = "GSE31210",
    Platform = "Affymetrix",
    Description = "LUAD Stage I-II",
    N_total = gse31210$n_total,
    N_events = gse31210$n_events,
    Genes_used = paste(gse31210$genes_used, collapse = "; "),
    N_genes = length(gse31210$genes_used),
    C_index = round(gse31210$c_index, 4),
    C_index_SE = round(gse31210$c_index_se, 4),
    LogRank_p = gse31210$logrank_p,
    Cox_HR = round(exp(coef(gse31210$cox_val)), 4),
    Cox_p = summary(gse31210$cox_val)$coefficients[1, 5],
    stringsAsFactors = FALSE
  )
}

# Add TCGA training for comparison
results_list[[length(results_list) + 1]] <- data.frame(
  Dataset = "TCGA-LUAD (Training)",
  Platform = "RNA-seq",
  Description = "TCGA LUAD training cohort",
  N_total = NA,
  N_events = NA,
  Genes_used = paste(sig_genes, collapse = "; "),
  N_genes = length(sig_genes),
  C_index = round(summary(cox_model)$concordance[1], 4),
  C_index_SE = round(summary(cox_model)$concordance[2], 4),
  LogRank_p = NA,
  Cox_HR = NA,
  Cox_p = NA,
  stringsAsFactors = FALSE
)

validation_results <- do.call(rbind, results_list)
write.csv(validation_results, file.path(out_dir, "external_validation_results.csv"),
          row.names = FALSE)

cat("\n=== External Validation Summary ===\n")
print(validation_results[, c("Dataset", "N_total", "N_events", "C_index", "LogRank_p")])

cat("\n=== Step 04b External Validation COMPLETED ===\n")
cat("Output files:\n")
cat("  ", file.path(out_dir, "Fig_S1a_GSE72094_KM.pdf"), "\n")
cat("  ", file.path(out_dir, "Fig_S1b_GSE31210_KM.pdf"), "\n")
cat("  ", file.path(out_dir, "external_validation_results.csv"), "\n")
