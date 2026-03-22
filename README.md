# LUAD Pyroptosis Prognostic Signature & AI Drug Combination Prioritization

## Overview

This repository contains the complete analysis pipeline for:

> **A Six-Gene Pyroptosis Prognostic Signature and Computational Drug Combination Prioritization Framework in Lung Adenocarcinoma**

Target journal: *npj Precision Oncology*

## Key Findings

- **6-gene signature**: FADD, IL1A, NLRP1, MCL1, DHX33, MLKL (C-index = 0.650)
- **Risk formula**: 0.382×FADD + 0.245×IL1A + 0.318×NLRP1 − 0.489×MCL1 + 0.195×DHX33 + 0.267×MLKL
- **Top drug combination**: Oridonin + Afatinib (BFReg-NN C-index = 0.647)
- **External validation**: GSE72094 (P = 0.003), GSE31210 (P = 0.032)

## Pipeline Structure

```
01_data/                    Data download (TCGA-LUAD, GEO cohorts)
02_pyroptosis_genes/        101-gene pyroptosis set assembly
03_differential_expression/ DESeq2 DEG analysis + enrichment
04_survival_analysis/       LASSO-Cox signature + validation
05_drug_screening/          Three-layer drug screening funnel
06_AI_model/                BFReg-NN drug pair prioritization
15_figures/                 Publication-quality figure generation
16_ML_prognosis/            101-algorithm ML benchmark
17_scRNA_analysis/          Single-cell analysis (GSE131907)
18_manuscript/              Manuscript files
19_multi_PCD_integration.R  Multi-PCD integration
20_WGCNA_pyroptosis.R       WGCNA co-expression network
21_ceRNA_network.R          ceRNA regulatory network
22_drug_stratification.R    Precision stratification schema
```

## Data Availability

- **TCGA-LUAD**: [UCSC Xena browser](https://xenabrowser.net)
- **GEO cohorts**: GSE72094, GSE31210, GSE68465, GSE50081
- **Single-cell**: GSE131907

## Dependencies

### R packages
```r
# Install via Bioconductor
BiocManager::install(c("DESeq2", "GSVA", "clusterProfiler"))

# Install via CRAN
install.packages(c("glmnet", "survival", "survminer", "WGCNA",
                   "meta", "survRM2", "timeROC", "dcurves"))
```

### Python packages
```bash
pip install -r requirements.txt
```

## Reproducibility

- R version: 4.4.2 (DESeq2 under R 4.2 / Bioconductor 3.16)
- Python version: 3.10
- Random seeds: `set.seed(42)` (R); `torch.manual_seed(42)` (Python)
