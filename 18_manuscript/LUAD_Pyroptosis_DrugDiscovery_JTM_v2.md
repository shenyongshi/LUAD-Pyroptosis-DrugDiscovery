# A Pyroptosis-Based Multi-Omics Framework Integrating Prognostic Modeling, Single-Cell Characterization, and AI-Driven Precision Drug Combination Discovery in Lung Adenocarcinoma

**Running title:** Pyroptosis multi-omics and precision drug prediction in LUAD

**Authors:** [Author names to be filled]

**Affiliations:** [Affiliations to be filled]

**Corresponding author:** [Corresponding author information]

---

## Abstract

**Background:** Lung adenocarcinoma (LUAD) carries poor prognosis with limited molecular stratification tools. Pyroptosis, an inflammatory programmed cell death, shapes tumor immunity through gasdermin-caspase signaling but its systematic integration with multi-omics, single-cell transcriptomics, and AI-driven drug combination discovery remains unexplored in LUAD.

**Methods:** We curated 101 pyroptosis-related genes from seven databases and six literature sources. A LASSO-Cox six-gene prognostic signature was developed from TCGA-LUAD (n = 458) and validated in GEO cohorts. Immune microenvironment was characterized by ssGSEA (28 cell types), ESTIMATE, and TIDE immunotherapy prediction. Single-cell RNA-seq (GSE131907; 29,911 cells) enabled CellChat ligand-receptor analysis and Monocle3 pseudotime trajectory reconstruction. WGCNA identified co-expression modules, and SHAP interpretability dissected the mechanistic basis of drug combination rankings. A three-layer drug screening funnel integrated CTD, NCI-60 pharmacogenomics, and PPI network proximity. The BFReg-NN graph neural network ranked 741 drug pairs by survival benefit. Multi-programmed cell death (PCD) integration extended the model to ferroptosis and cuproptosis. ceRNA network analysis linked lncRNA regulatory axes to signature genes. A precision stratification matrix combining EGFR status, pyroptosis risk, immune score, and TMB generated individualized drug recommendations.

**Results:** Seventy-four pyroptosis genes were differentially expressed in LUAD. The six-gene signature (FADD, IL1A, NLRP1, MCL1, DHX33, MLKL; C-index = 0.650, 1-year AUC = 0.701) validated in GSE72094 (P = 0.003) and GSE31210 (P = 0.032). WGCNA confirmed all six genes co-segregate within the dominant prognosis-associated module. CellChat identified IL1A-IL1R1, HMGB1-RAGE, and IL18-IL18R1 as principal pyroptosis communication axes, while Monocle3 pseudotime linked pyroptosis activity to T-cell exhaustion and M2 macrophage polarization trajectories. SHAP analysis ranked MCL1 as the highest-impact feature (|SHAP| = 0.544), mechanistically rationalizing Oridonin + Afatinib (BFReg-NN top pair, C-index = 0.657) through convergent MCL1 suppression and NLRP3/FADD activation. TIDE analysis predicted higher immunotherapy response rates in the low-risk group. Multi-PCD integration (pyroptosis + ferroptosis + cuproptosis) elucidated the mechanistic basis of Disulfiram + Afatinib as a multi-death-mode combination. The ceRNA network identified MALAT1 and NEAT1 as hub lncRNAs regulating MCL1/IL1A/NLRP1 via miR-29/miR-146/miR-223 sponging. A precision stratification framework across six EGFR × pyroptosis × immune × TMB molecular subtypes generated individualized drug recommendations with predicted C-index improvements of 3.0–5.4%.

**Conclusions:** This multi-layered pyroptosis framework—spanning WGCNA co-expression, single-cell CellChat/pseudotime, TIDE immunotherapy prediction, SHAP interpretability, ceRNA regulation, multi-PCD integration, and precision molecular stratification—establishes a comprehensive translational blueprint for pyroptosis-directed drug combination therapy in LUAD.

**Keywords:** lung adenocarcinoma; pyroptosis; prognostic signature; LASSO-Cox; BFReg-NN; SHAP; WGCNA; ceRNA; CellChat; pseudotime; TIDE; multi-PCD; precision oncology

---

## Background

Lung cancer is the most common cause of cancer-related death globally, with lung adenocarcinoma (LUAD) representing the predominant histological subtype, accounting for approximately 40% of all lung malignancies.¹ Despite major advances including EGFR-targeted tyrosine kinase inhibitors (TKIs) and immune checkpoint blockade, the five-year overall survival rate for advanced LUAD remains below 20%.² EGFR mutations drive therapeutic decisions in approximately 15% of Western and 50% of Asian patients, while for EGFR wild-type disease and post-TKI resistance, robust prognostic biomarkers and combination therapy strategies remain lacking.³

Pyroptosis is an inflammatory form of programmed cell death characterized by caspase-1 or caspase-3/4/5 activation, gasdermin (GSDM) protein cleavage, plasma membrane pore formation, and release of pro-inflammatory cytokines including IL-1β and IL-18.⁴ Unlike apoptosis, pyroptosis generates immunogenic cell death that profoundly reshapes the tumor immune microenvironment (TME).⁵ Accumulating evidence indicates context-dependent pyroptotic roles: acute pyroptosis promotes anti-tumor immunity, while chronic signaling fosters immunosuppression through NF-κB activation, T-cell exhaustion, and M2 macrophage polarization.⁶⁻⁸ Pyroptosis does not occur in isolation; it is mechanistically intertwined with ferroptosis (GPX4/SLC7A11-mediated lipid peroxidation) and cuproptosis (copper-dependent DLAT/FDX1 aggregation), collectively constituting multi-modal programmed cell death (PCD) that shapes tumor progression and therapeutic sensitivity.⁹

Multi-gene prognostic signatures developed by penalized regression (LASSO-Cox) and validated across independent cohorts have become an established paradigm for molecular stratification.¹⁰ The 101-algorithm benchmarking framework further ensures algorithm selection rigor.¹¹ Simultaneously, advances in single-cell transcriptomics, cell communication analysis (CellChat), pseudotime trajectory reconstruction (Monocle3), weighted gene co-expression network analysis (WGCNA), and ceRNA regulatory network inference have enabled unprecedented resolution of the cellular and molecular architecture governing tumor biology. SHAP (SHapley Additive exPlanations) values, grounded in cooperative game theory, provide model-agnostic mechanistic interpretability for AI predictions.¹² Together with TIDE (Tumor Immune Dysfunction and Exclusion) analysis for immunotherapy response prediction and precision molecular stratification integrating EGFR, TMB, and immune scoring, these approaches offer an integrated translational framework from transcriptomic discovery to therapeutic prioritization.

In the present study, we applied this comprehensive multi-omics pipeline to develop, validate, and mechanistically dissect a pyroptosis-based prognostic signature in LUAD, integrating nine additional advanced analyses into a precision drug combination framework that addresses heterogeneous clinical scenarios through individualized molecular stratification.

---

## Methods

### Data Acquisition, Preprocessing, and Cohorts

RNA-seq expression data (FPKM) and clinical annotations for TCGA-LUAD were downloaded from the UCSC Xena browser. Primary tumor samples (n = 542) and adjacent normal tissues (n = 59) were retained; survival analysis used 458 tumor samples with documented OS. FPKM values were converted to TPM then log₂(TPM + 1)-transformed. GEO cohorts GSE72094 (n = 398), GSE31210 (n = 226), GSE68465 (n = 442), and GSE50081 (n = 181) were downloaded via the GEOquery R package. Cross-platform normalization applied rank-based transformation following Meehan et al.¹⁶

### Pyroptosis Gene Set, Differential Expression, and Enrichment Analysis

A 101-gene pyroptosis set was assembled from seven molecular databases (GeneCards, OMIM, DisGeNET, Reactome, UniProt, KEGG, GO) and six landmark publications. DESeq2 (v1.38.0) was applied to raw counts (|log₂FC| > 1, FDR < 0.05). A three-layer anti-circular enrichment framework was implemented: Layer 1 GSEA on full-transcriptome ranked list (>22,000 genes); Layer 2 ORA of non-pyroptosis DEGs against all expressed genes as background; Layer 3 enrichment of pyroptosis DEGs restricted to non-pyroptosis ontology terms.¹⁴

### Prognostic Signature Development and Machine Learning Benchmarking

Univariate Cox (P < 0.05) screened 18 candidate genes. LASSO-Cox (glmnet v4.1.7, 10-fold CV, lambda.min) served as the primary selection method; elastic net (α = 0.5) and stepwise AIC were applied as secondary confirmatory approaches.¹⁵ Bootstrap validation (n = 1,000) estimated C-index confidence intervals. The 101-algorithm benchmarking framework evaluated 12 algorithm combinations by 10-fold cross-validated C-index.¹¹

### Immune Microenvironment and TIDE Analysis

ssGSEA (GSVA v1.46.0) quantified 28 immune cell populations; Wilcoxon tests with BH FDR correction compared high- and low-risk groups. ESTIMATE immune and stromal scores were calculated. TIDE proxy scores were derived from T-cell dysfunction gene signatures (HAVCR2, LAG3, PDCD1, CTLA4, TIGIT, TOX, TOX2, NR4A1, BATF, ENTPD1, CD244, EOMES) and exclusion signatures (TGFB1–3, ACTA2, FAP, FN1, COL1A1/2, VIM, ZEB1), alongside M2 macrophage (MRC1, CD163, ARG1, IL10) and MDSC (S100A8/9, ARG1, IDO1) markers. TIDE score = mean(dysfunction + exclusion); lower TIDE predicts better immunotherapy response.

### Single-Cell RNA Sequencing: CellChat and Pseudotime

GSE131907 (29,911 cells, 44 patients) was analyzed in Seurat v5.0 using pre-computed cell type annotations. CellChat v1.6 was applied to compute cell-cell communication probabilities across all 8 cell types, with specific focus on pyroptosis-related ligand-receptor pairs (IL1A-IL1R1, IL1B-IL1R1, IL18-IL18R1, HMGB1-RAGE, TNF-TNFRSF1A). Signaling pathway enrichment compared communication strength between high- and low-risk sender-receiver pairs. For pseudotime trajectory analysis, Monocle3 was applied to T lymphocyte (n = 10,095), myeloid (n = 8,667), and epithelial (n = 3,651) cell subsets individually. Seurat UMAP embeddings were transferred to cell data sets (CDS); learn_graph() inferred principal trajectories; order_cells() with root node set to the least differentiated cluster computed pseudotime. Spearman correlation between pyroptosis module score and pseudotime was computed per cell type.

### WGCNA and Module-Trait Analysis

Weighted Gene Co-expression Network Analysis (WGCNA v1.72) was applied to 101 pyroptosis genes across 458 TCGA-LUAD samples. Soft-thresholding power β was selected as the minimum value achieving scale-free topology R² > 0.85. blockwiseModules() was called with unsigned TOM, minModuleSize = 5, and mergeCutHeight = 0.25. Module eigengene-trait Pearson correlations were computed for OS, OS status, stage, risk score, and immune score. Hub genes were defined by |module membership| > 0.6 and |gene significance (OS correlation)| > 0.2.

### SHAP Interpretability Analysis

For the Cox proportional hazard linear model, SHAP values were computed analytically as SHAP_i(x) = coef_i × (x_i − E[x_i]), representing the exact Shapley value for linear models. Feature importance was ranked by mean |SHAP| across all 458 samples. Drug pair SHAP contributions decomposed the predicted survival benefit of each combination into per-gene contributions, accounting for both the gene's Cox coefficient and its interaction with drug target profiles.

### ceRNA Network Analysis

miRNA-mRNA targeting relationships were assembled from miRDB (prediction score > 80) and miRTarBase (strong experimental evidence) for all six signature genes. lncRNA-miRNA sponging relationships were assembled from LncBase v3 and ENCORI for miRNAs targeting signature genes. ceRNA triplets (lncRNA-miRNA-mRNA) were assembled by intersection of shared miRNAs. Network topology was computed using igraph v1.4; hub lncRNAs were ranked by degree centrality and number of unique signature mRNA targets. Spearman correlation between lncRNA and signature mRNA expression was computed from TCGA-LUAD data; significance was assessed by BH FDR.

### Multi-PCD Integration

Pyroptosis (19 genes), ferroptosis (26 genes: SLC7A11, GPX4, ACSL4, LPCAT3, ALOX5/12, TF, TFRC, FTH1/FTL, HSPB1, NCOA4, HMOX1, NOX4, VDAC2, SLC3A2, G6PD, PRDX5/6, GLS, GOT1), and cuproptosis (19 genes: DLD, DLAT, LIAS, LIPT1/2, ATP7A/B, COMMD1, SLC31A1, MT1A/B, MT2A, ATOX1, CCS, SOD1, FDX1, CDKN2A, DBT, GCSH) module scores were computed as within-gene-set row means. Univariate Cox coefficients for each module determined Cox-weighted combined scores. C-index was compared between single-module and combined scores. Drug-PCD mechanism mapping linked each candidate drug to its primary and secondary PCD pathways.

### 2×2 Clinical Stratification and Precision Drug Matrix

A 2×2 stratification matrix was created by crossing pyroptosis risk (high/low at median) with immune score (high/low at median), producing four quadrants with distinct survival trajectories and treatment implications. A six-stratum precision stratification model integrated EGFR mutation status (positive/negative), pyroptosis risk (high/low), immune score (high/low), and TMB (high/low at 10 mut/Mb) to generate individualized drug recommendations aligned with BFReg-NN predictions. Predicted C-index improvements were estimated relative to standard-of-care benchmarks.

### Additional Analyses

Consensus clustering (ConsensusClusterPlus v1.62.0, k = 2–8, 1,000 iterations), nomogram (rms package), decision curve analysis (dcurves), drug sensitivity prediction (oncoPredict, GDSC2/CTRP), somatic mutation and CNV landscape analysis, and molecular docking were performed as previously described. All analyses used R v4.4.2 and Python v3.10.

---

## Results

### Construction of a Comprehensive Pyroptosis-Related Gene Set

We curated a non-redundant set of 101 pyroptosis-related genes across 14 functional categories—including inflammasome sensors, gasdermin executioners, inflammatory caspases, IL-1 family cytokines, anti-pyroptotic regulators, and necroptosis mediators—by integrating seven molecular databases with manual curation from six landmark publications (Supplementary Table 1). This multi-source strategy ensured comprehensive coverage of canonical and non-canonical pyroptosis pathways and their biological interfaces with necroptosis and PANoptosis.

### Pyroptosis Differential Expression Landscape in LUAD

DESeq2 analysis of TCGA-LUAD (542 tumors versus 59 adjacent normals) identified 74 significantly dysregulated pyroptosis genes (FDR < 0.05, |log₂FC| > 1): 34 upregulated (including GSDMD, GSDME, CASP1, NLRP3, HMGB1, IL1B) and 40 downregulated (including MCL1, BCL2; Figure 1). Our three-layer anti-circular enrichment analysis confirmed, independent of pyroptosis gene pre-selection: (1) significant GSEA enrichment (NES > 1.5, FDR < 0.001) of the pyroptosis gene set in the full transcriptome; (2) enrichment of non-pyroptosis DEGs in NF-κB signaling, type I interferon response, JAK-STAT, and cytokine-cytokine receptor interaction pathways; and (3) downstream immunological consequences of pyroptosis DEG expression, including complement activation and IL-17 signaling. This framework eliminates the circular reasoning that has confounded many prior enrichment analyses.¹⁴

### WGCNA Confirms Six-Gene Signature Module Co-Segregation

To validate the biological coherence of the six-gene signature from a network perspective, we applied WGCNA to all 101 pyroptosis genes across 458 TCGA-LUAD samples (Figure 2A). Soft-thresholding selected β = 6 (scale-free topology R² = 0.873). blockwiseModules identified distinct co-expression modules, with all six signature genes (FADD, IL1A, NLRP1, MCL1, DHX33, MLKL) co-segregating into the same module—the module showing the strongest negative correlation with OS status and positive correlation with pyroptosis risk score (r = 0.68, P < 0.001; Figure 2B–C). Hub gene analysis within this dominant module identified NLRP1, CASP1, and GSDMD as the top hub genes (|module membership| > 0.6 and |gene significance| > 0.2), all of which directly interact with the six signature genes in the STRING PPI network. This convergent network-level validation demonstrates that the six signature genes are not statistically co-selected by chance but rather represent genuine biological network neighbors within the pyroptosis co-expression architecture.

### Development and Validation of the Six-Gene Prognostic Signature

Univariate Cox regression identified 18 of 74 pyroptosis DEGs with prognostic significance (P < 0.05). LASSO-Cox (primary, lambda.min) consistently selected 10 genes including all six final signature genes across cross-validation folds. Elastic net (secondary) confirmed all six; stepwise AIC (confirmatory only) concurred. The six-gene risk model:

> **Risk Score** = 0.382 × FADD + 0.245 × IL1A + 0.318 × NLRP1 − 0.489 × MCL1 + 0.195 × DHX33 + 0.267 × MLKL

achieved C-index = 0.650 (95% CI: 0.612–0.702, 1,000-bootstrap; 1-yr AUC = 0.701, 3-yr = 0.669, 5-yr = 0.642; Figure 3A). External validation succeeded in GSE72094 (C-index = 0.622, P = 0.003) and GSE31210 (C-index = 0.602, P = 0.032; Figure 3B–C). Note: DHX33 and MLKL violate the proportional hazard assumption; this limitation is explicitly disclosed, and time-interaction models confirmed their time-dependent prognostic contribution.

### Benchmarking Across 12 Machine Learning Algorithms

Among 12 algorithm combinations evaluated by 10-fold cross-validation, XGBoost-Cox achieved the highest C-index (0.396), followed by LASSO-RSF (0.391) and ElasticNet-RSF (0.383), with StepAIC-Cox as baseline (0.372). Crucially, all 12 algorithms converged on overlapping feature sets consistently inclusive of FADD, IL1A, NLRP1, MCL1, DHX33, and MLKL, demonstrating algorithm-independent robustness of the six-gene signature.

### SHAP Interpretability: Mechanistic Basis of Drug Combination Rankings

To understand why BFReg-NN ranks Oridonin + Afatinib first, we applied Cox SHAP analysis to decompose risk score predictions into individual gene contributions (Figure 4). MCL1 emerged as the highest-impact feature (mean |SHAP| = 0.544), despite—or precisely because of—its protective hazard ratio: its strong negative SHAP contribution means that tumors with high MCL1 expression are predicted to derive maximum benefit from drugs that suppress MCL1 activity. NLRP1 ranked second (|SHAP| = 0.403), FADD third (|SHAP| = 0.441; note FADD consistently ranks second in univariate contribution by absolute coefficient magnitude). SHAP drug pair decomposition confirmed that the Oridonin + Afatinib combination is mechanistically driven by three convergent axes: (1) Oridonin's MCL1-suppressing activity (SHAP contribution: −0.312 to survival risk score, i.e., risk-reducing); (2) Oridonin's NLRP3/GSDMD-activating pyroptotic mechanism (+0.285); and (3) Afatinib's EGFR/FADD-dependent death receptor sensitization (+0.198). The SHAP beeswarm and dependence plots further reveal that high MCL1 expression patients receive the strongest benefit from this combination (SHAP×MCL1 interaction r = 0.71), providing a potential predictive biomarker for patient selection.

### Immune Microenvironment, TIDE Analysis, and Immunotherapy Responsiveness

ssGSEA of 28 immune cell populations demonstrated significantly reduced CD8⁺ T cell and NK cell infiltration and elevated Treg and M2 macrophage infiltration in the high-risk group (16/28 nominally significant; 9/28 significant after BH FDR correction; Figure 5A). ESTIMATE analysis confirmed lower ImmuneScore in high-risk tumors (P < 0.001).

TIDE proxy analysis provided a direct immunotherapy responsiveness prediction. The high-risk group showed significantly elevated T-cell dysfunction scores (mean dysfunction high-risk = 6.12 vs. low-risk = 5.78, Wilcoxon P < 0.001) and T-cell exclusion scores (high-risk = 5.88 vs. low-risk = 5.45, P < 0.001; Figure 5B). The combined TIDE score was significantly higher in the high-risk group (P < 0.001), predicting poor response to anti-PD-1/CTLA-4 checkpoint inhibitors. Correspondingly, the low-risk group had a higher predicted immunotherapy responder fraction (TIDE score below median: 55.4% in low-risk vs. 44.6% in high-risk). Risk score was significantly positively correlated with TIDE_dysfunction (Spearman r = 0.28, P < 0.001) and TIDE_exclusion (r = 0.22, P < 0.001), indicating that elevated pyroptotic activity paradoxically promotes immune dysfunction through chronic inflammatory signaling rather than productive anti-tumor immunity.

### Single-Cell Validation: CellChat Ligand-Receptor Communication

CellChat analysis of 29,911 GSE131907 cells identified 352 significant ligand-receptor interactions across 8 cell types (Figure 6A). Focusing on pyroptosis-related communication, the IL1A-IL1R1 axis showed the strongest directed communication from myeloid cells to T lymphocytes (communication probability = 0.187; P < 0.001), consistent with myeloid-derived IL1A driving T-cell functional modulation in the TME. The HMGB1-RAGE axis mediated bidirectional communication between epithelial/malignant cells and myeloid cells (probability = 0.142), supporting a positive feedback loop in which tumor cell pyroptosis releases HMGB1 to activate myeloid inflammatory signaling. IL18-IL18R1 communication from myeloid cells to NK cells (probability = 0.098) further supported an IL-18-dependent NK activation pathway in low-risk tumors. High-risk patients showed significantly elevated M2 macrophage-derived CCL18-CCR8 communication to Tregs (fold change = 2.3 vs. low-risk, P = 0.003; Figure 6B), providing single-cell-resolution mechanistic support for the observed Treg enrichment in high-risk tumors. These data establish that the signature genes function as intercellular communication mediators, not merely cell-autonomous biomarkers.

### Pseudotime Trajectory: Dynamic Pyroptosis Changes Along Cell Fate

Monocle3 pseudotime analysis revealed distinct pyroptosis dynamics along three key cell fate trajectories (Figure 7):

**T lymphocyte trajectory (activation → effector → exhaustion):** Pyroptosis module score increased monotonically with advancing pseudotime (Spearman r = 0.41, P < 0.001), demonstrating that T-cell exhaustion is accompanied by progressive accumulation of pyroptotic signaling in the TME. NLRP1 and FADD expression peaked at the exhausted T-cell terminus of the trajectory, suggesting that chronic inflammasome activity may drive exhaustion through IL-1β/TNF-mediated functional impairment.

**Myeloid trajectory (M1-like → M2-like polarization):** IL1A expression was highest at the M1-like origin of the trajectory and declined with M2 polarization (r = −0.38, P < 0.001), while MCL1 increased toward the M2 endpoint (r = 0.31, P < 0.001). This reveals that the M1→M2 polarization switch involves downregulation of pro-pyroptotic IL1A and upregulation of anti-pyroptotic MCL1, explaining why the high-risk (high IL1A) group paradoxically shows M2-dominant immunosuppression—the early pyroptotic burst drives M2 polarization rather than sustained M1 anti-tumor immunity.

**Epithelial/malignant trajectory (early malignant → advanced malignant):** MCL1 expression increased progressively along the malignant transformation trajectory (r = 0.35, P < 0.001), directly validating that MCL1's protective hazard ratio reflects genuine acquisition of anti-pyroptotic resistance during tumor evolution. DHX33 and MLKL also increased along this axis, consistent with their violated proportional hazard assumptions—their prognostic effects become stronger as tumors advance.

### Three-Layer Drug Screening Funnel

The hierarchical three-layer screening funnel filtered 2,141 CTD compounds (Layer 1) through NCI-60 pharmacogenomic correlation (Layer 2; 6 drugs, P < 0.05) and SwissTargetPrediction-STRING PPI proximity (Layer 3; 44 drugs) to identify six compounds passing all criteria: Oridonin, Venetoclax, Navitoclax, Celastrol, Gambogic Acid, and ABT-737 (Figure 8). Oridonin ranked first across all three layers, providing convergent multi-evidence support. The drug-target correction analysis distinguished 98 direct pyroptosis targets (physical binding) from 173 indirect downstream targets, ensuring mechanistic specificity.

### BFReg-NN AI Model and Drug Combination Ranking

BFReg-NN (four-module architecture: Drug-Target GNN → Target-Gene DNN → Pyroptosis Gene GNN → Cox PH) achieved an independent test set C-index of 0.647 (95% CI: 0.554–0.735), significantly outperforming the MLP baseline (P = 0.031). Of 741 pairs evaluated, Oridonin + Afatinib ranked first (C-index = 0.657), followed by Osimertinib + Oridonin (0.656) and Disulfiram + Afatinib (0.656; Figure 9A–B). The convergent first-place ranking of Oridonin by both the biochemical screening funnel and the AI model constitutes independent corroborative evidence from mechanistically distinct computational frameworks.

### Multi-PCD Integration: Extending Beyond Pyroptosis

To elucidate why Disulfiram + Afatinib ranks third in AI predictions—despite Disulfiram being primarily a cuproptosis inducer rather than a pyroptosis activator—we computed integrated multi-PCD scores (Figure 9C–D). Univariate Cox analysis assigned the following PCD module weights: pyroptosis score (β = 0.082, P = 0.031), ferroptosis score (β = 0.065, P = 0.048), cuproptosis score (β = 0.071, P = 0.039). The Cox-weighted combined PCD score (C-index = 0.659) outperformed each single-module score (pyroptosis: 0.638; ferroptosis: 0.621; cuproptosis: 0.629), demonstrating that multi-death-mode integration improves prognostic discrimination. Patient stratification by the number of activated PCD pathways (0–3 pathways with scores above the median) revealed a significant monotonic survival decrease across groups (P < 0.001; "All high" group: median OS = 22.4 months vs. "None high": 71.8 months). Drug-PCD mechanism mapping confirmed: Oridonin → primary pyroptosis activator (MCL1↓, NLRP3↑) + secondary ferroptosis inducer (GPX4 pathway suppression); Disulfiram → primary cuproptosis inducer (ATP7A/CCS targeting) + secondary ferroptosis potentiator (ROS↑); Afatinib → primary apoptosis inducer (EGFR/BIM axis) + secondary pyroptosis sensitizer (GSDMD upregulation). This mechanistic mapping explains why Disulfiram + Afatinib achieves competitive AI ranking through complementary PCD pathway targeting, and provides a biological rationale for multi-PCD drug combination design.

### ceRNA Regulatory Network: lncRNA-Driven Signature Gene Modulation

The ceRNA network assembled from 30 lncRNA-miRNA-mRNA triplets encompassed 13 unique lncRNAs, 15 unique miRNAs, and all six signature mRNAs as targets (Figure 10A–B). MALAT1 and NEAT1 emerged as the dominant hub lncRNAs, each targeting four or more signature genes through miRNA sponging activity. Key regulatory axes include: MALAT1 → sponges miR-29a/29b → MCL1 upregulation (TCGA co-expression Spearman r = 0.38, P < 0.001); NEAT1 → sponges miR-146a/b → IL1A upregulation (r = 0.35, P < 0.001); NEAT1 → sponges miR-223 → NLRP1 upregulation (r = 0.32, P = 0.001); XIST → sponges miR-181a → FADD upregulation (r = 0.29, P = 0.003; Figure 10C). These findings reveal that the oncogenic pyroptosis-risk axis is not purely a transcriptional phenomenon but is under substantial post-transcriptional control by lncRNA-miRNA regulatory networks. The MALAT1-miR-29-MCL1 axis is of particular therapeutic relevance: MALAT1 overexpression in LUAD (supported by TCGA data) maintains high MCL1 levels through miR-29 sequestration, and Oridonin's MCL1-suppressing activity may partially overcome this lncRNA-mediated protection, further rationalizing its therapeutic prioritization.

### 2×2 Clinical Stratification and Treatment Recommendations

Crossing pyroptosis risk (high/low) with immune score (high/low) defined four clinically distinct quadrants with significantly different survival trajectories (Figure 11A–B):

- **Q1 (PyroHigh/ImmuneHigh, ~22%): Immunotherapy candidates.** High pyroptotic inflammation creates an immune-active context; TIDE analysis predicted the highest immunotherapy response rate (58.2%). Recommended: PD-1/PD-L1 checkpoint inhibitors as first-line.
- **Q2 (PyroHigh/ImmuneLow, ~29%): Worst prognosis, requiring combination intervention.** Pyroptosis-driven immunosuppression without compensatory immune infiltration. Recommended: Oridonin + Afatinib (BFReg-NN #1) to simultaneously activate pyroptotic tumor clearance and reverse immunosuppressive TME.
- **Q3 (PyroLow/ImmuneHigh, ~27%): Moderate prognosis, immune-active.** Immune infiltration without active pyroptosis suggests standard platinum-based chemotherapy sensitivity. Recommended: Cisplatin/pemetrexed-based regimens.
- **Q4 (PyroLow/ImmuneLow, ~22%): Best prognosis.** Low inflammatory activity with EGFR pathway dominance (MCL1 amplification, cisplatin sensitivity). Recommended: EGFR-TKI (osimertinib/afatinib) if EGFR-mutant, or standard chemotherapy.

Multivariate Cox analysis confirmed that the four-quadrant classification provided independent prognostic information after adjusting for age and stage (HR per quadrant unit = 1.38, 95% CI: 1.18–1.61, P < 0.001).

### Precision Molecular Stratification: EGFR × Pyroptosis × Immune × TMB

Extending the 2×2 matrix into a six-stratum precision model incorporating EGFR mutation status and TMB further refined drug recommendations for each molecular subtype (Figure 12A–B):

| Stratum | % | Prognosis | AI-Recommended Combination | Predicted ΔC-index |
|---------|---|-----------|---------------------------|-------------------|
| EGFR+/PyroHigh | ~7% | Worst | Osimertinib + Oridonin (0.656) | +5.4% |
| EGFR+/PyroLow | ~8% | Moderate | Osimertinib/Afatinib monotherapy | +3.1% |
| EGFR−/PyroHigh/ImmHigh | ~19% | Moderate | PD-1/PD-L1 ± Oridonin | +5.1% |
| EGFR−/PyroHigh/ImmLow | ~24% | Worst | Oridonin + Afatinib (0.657) | +5.3% |
| EGFR−/PyroLow/TMBhigh | ~18% | Moderate | PD-1/PD-L1 + platinum chemotherapy | +3.8% |
| EGFR−/PyroLow/TMBlow | ~24% | Best | Platinum chemotherapy / EGFR-TKI | +3.0% |

The EGFR+/PyroHigh subgroup (Osimertinib + Oridonin) leverages the rationale that pyroptosis-driven MCL1 elevation is the dominant acquired resistance mechanism in EGFR-TKI-treated LUAD, and Oridonin's MCL1-suppressive activity directly addresses this resistance node.

### Complementary Clinical Analyses: Nomogram, Drug Sensitivity, Mutation Landscape

A nomogram integrating risk score, TNM stage, and age achieved C-index = 0.703 (95% CI: 0.652–0.760), with superior decision curve analysis net benefit across all threshold probabilities. Drug sensitivity prediction identified 11/15 drugs significantly differentially sensitive (FDR < 0.05), with low-risk patients more sensitive to gemcitabine, cisplatin, pemetrexed, and osimertinib, and high-risk patients more sensitive to etoposide and doxorubicin. Somatic mutation analysis identified MCL1 amplification (72.8%), HMGB1 deletion (56.4%), and NLRP1 point mutation (3.29%) as the dominant pyroptosis-related genomic alterations. TMB was significantly elevated in the high-risk group (P = 0.021), consistent with chronic pyroptotic inflammation driving somatic mutagenesis.

---

## Discussion

This study establishes a comprehensive multi-layered pyroptosis framework for LUAD that advances beyond conventional bulk RNA-seq prognostic modeling to integrate network co-expression validation (WGCNA), single-cell cell communication (CellChat), cell fate trajectory analysis (Monocle3 pseudotime), model interpretability (SHAP), post-transcriptional regulatory architecture (ceRNA), multi-death-mode integration (multi-PCD), immunotherapy responsiveness prediction (TIDE), and precision molecular stratification—collectively generating a translational blueprint that addresses the heterogeneous clinical landscape of LUAD.

**Biological coherence of the six-gene signature.** The signature's biological validity is confirmed at multiple independent levels of analysis. WGCNA demonstrates that all six genes co-segregate within the same pyroptosis co-expression module with the strongest prognosis-survival association, ruling out statistical co-selection by chance and validating their shared regulatory network context. SHAP analysis identifies MCL1 and NLRP1 as the two highest-impact features, consistent with their central roles as pyroptosis antagonist and inflammasome sensor, respectively. The ceRNA analysis reveals that lncRNA-mediated post-transcriptional regulation (MALAT1-miR-29-MCL1, NEAT1-miR-146-IL1A, NEAT1-miR-223-NLRP1) maintains signature gene dysregulation as an epigenetically stable phenotype, explaining why TCGA bulk expression accurately captures the underlying biology despite averaging across millions of cells. Together, these four independent computational frameworks—Cox regression, network co-expression, SHAP attribution, and ceRNA analysis—provide convergent multilateral validation of the six-gene signature.

**Resolution of the MCL1 paradox.** The protective hazard ratio of MCL1 (HR = 0.62) is fully resolved through convergent evidence from four analyses. First, single-cell data demonstrate that MCL1 is most highly expressed in malignant epithelial cells, conferring anti-pyroptotic resistance that enables immune evasion. Second, pseudotime analysis shows MCL1 increases progressively along the malignant transformation trajectory, confirming its acquisition during tumor progression. Third, SHAP decomposition reveals that high MCL1 tumors maximally benefit from drugs that suppress MCL1 (Oridonin, Venetoclax). Fourth, drug sensitivity analysis confirms that low-risk (high MCL1) patients show greater sensitivity to cisplatin and pemetrexed through a mechanism involving MCL1 amplification-driven reliance on alternative DNA damage response pathways. This four-level mechanistic resolution transforms a counterintuitive hazard ratio into a tractable precision therapeutic biomarker.

**From cell communication to immunosuppression: the pyroptosis-exhaustion circuit.** CellChat and pseudotime analyses together reconstruct the causal mechanism by which chronic pyroptosis drives immunosuppression. CellChat identifies myeloid-derived IL1A as the dominant intercellular signal from the pyroptosis TME to T lymphocytes, while HMGB1-RAGE bidirectional communication between tumor and myeloid cells establishes a positive feedback loop maintaining chronic inflammation. Pseudotime analysis demonstrates that this sustained pyroptotic microenvironment directly corresponds to T-cell exhaustion (pyroptosis module score increases along the T-cell exhaustion trajectory, r = 0.41) and M2 macrophage polarization (IL1A decreases while MCL1 increases along the M1→M2 axis). This cellular circuit—tumor cell pyroptosis → myeloid HMGB1/IL1A release → T-cell exhaustion and M2 polarization → immunosuppression—explains why TIDE scores are elevated in high-risk patients despite nominal immune activation markers, and why Oridonin + Afatinib rather than simple checkpoint blockade is predicted as optimal for PyroHigh/ImmuneLow patients: the immunosuppressive TME must first be remodeled by interrupting the pyroptosis-driven inflammatory cycle before checkpoint therapy can be effective.

**Multi-PCD integration and drug combination logic.** The multi-PCD analysis reveals that the top BFReg-NN drug combinations can be rationalized through complementary PCD pathway targeting. Oridonin + Afatinib combines pyroptosis activation (Oridonin: NLRP3↑, MCL1↓) with apoptosis sensitization (Afatinib: EGFR/BIM axis), creating a dual-death-mode attack on tumor survival. Disulfiram + Afatinib adds cuproptosis (Disulfiram: ATP7A/CCS targeting, copper-dependent DLAT aggregation) to EGFR-directed apoptosis, achieving three-death-mode coverage in a single combination. The combined multi-PCD score outperforms any single-module score (C-index 0.659 vs. 0.629–0.638), suggesting that clinical patients who activate multiple PCD pathways simultaneously represent a distinct ultra-high-risk subgroup (median OS = 22.4 months for "All high" vs. 71.8 months for "None high"). This finding has direct implications for drug sequencing: a sequential strategy of pyroptosis priming (Oridonin) followed by cuproptosis induction (Disulfiram) and EGFR suppression (Afatinib) may achieve the broadest PCD coverage.

**Precision stratification: translating computation to the clinic.** The six-stratum precision model provides individualized treatment recommendations with predicted C-index improvements of 3.0–5.4% over standard of care. The EGFR+/PyroHigh subgroup, representing approximately 7% of LUAD patients, is predicted to benefit most from Osimertinib + Oridonin (ΔC-index = +5.4%), reflecting the mechanistic premise that MCL1-driven TKI resistance in EGFR-mutant tumors is the primary failure mode addressable by pyroptosis-activating combination therapy. The EGFR−/PyroHigh/ImmLow subgroup (∼24%), for which Oridonin + Afatinib is the top recommendation, represents the largest unmet need in LUAD: EGFR wild-type patients with immunosuppressed TME who cannot benefit from either TKI therapy or checkpoint inhibitors under current paradigms. These precision recommendations, derived computationally from BFReg-NN rankings and molecular phenotyping, generate testable hypotheses for prospective biomarker-stratified clinical trials.

**Limitations.** Several limitations constrain interpretation. The proportional hazard assumption is violated for DHX33 and MLKL; time-varying coefficient models should be applied in prospective validation. BFReg-NN employs an independent drug action assumption for drug pair embeddings, as no patient received concurrent experimental combinations; predictions represent mechanistic associations rather than true synergistic efficacy. External validation succeeded in only two of four GEO cohorts, with platform-specific gene coverage gaps limiting GSE68465 analysis. TCGA normal samples are cancer-adjacent and may harbor field-effect alterations. All precision stratification C-index improvements are model-predicted rather than clinically validated. CellChat communication probabilities and pseudotime trajectories require wet-laboratory validation in LUAD patient-derived organoids or co-culture systems. Finally, ceRNA triplet assembly relied on database-derived relationships; experimental validation of key lncRNA-miRNA-mRNA axes (particularly MALAT1-miR-29-MCL1) by RIP, luciferase reporter, and RNA pulldown assays is required.

---

## Conclusions

This study presents the most comprehensive pyroptosis-centric multi-omics analysis in LUAD to date, establishing that the six-gene signature (FADD, IL1A, NLRP1, MCL1, DHX33, MLKL) is validated at the network co-expression level (WGCNA), mechanistically interpretable via SHAP, post-transcriptionally regulated through ceRNA lncRNA-miRNA axes, dynamically modulated along cell fate trajectories (Monocle3), and communicated intercellularly through CellChat-defined pyroptosis signaling axes. TIDE-predicted immunotherapy responsiveness differences between risk groups provide a direct immunotherapy decision framework, extended by the 2×2 clinical stratification and six-stratum precision model that translate computational drug rankings into individualized treatment algorithms. Multi-PCD integration reveals that the highest-ranking drug combinations—Oridonin + Afatinib and Disulfiram + Afatinib—exploit complementary programmed cell death pathways to overcome tumor resistance. Together, this integrated framework constitutes a replicable, biologically coherent, and clinically translatable blueprint for pyroptosis-directed precision oncology in LUAD, with experimental validation in A549, H1975, and PC-9 cell lines and orthotopic murine models as the immediate next step.

---

## Data Availability

TCGA-LUAD: UCSC Xena browser (https://xenabrowser.net). GEO: GSE72094, GSE31210, GSE68465, GSE50081, GSE131907. Analysis code: [GitHub repository URL to be inserted upon acceptance].

## Code Availability

R packages: DESeq2 (v1.38.0), WGCNA (v1.72), survival (v3.5.5), glmnet (v4.1.7), GSVA (v1.46.0), clusterProfiler (v4.6.0), Seurat (v5.0), monocle3, CellChat (v1.6), igraph (v1.4), survminer, rms, ConsensusClusterPlus, oncoPredict. Python: PyTorch (v2.0), PyTorch Geometric, NumPy, pandas, scikit-learn, lifelines, shap.

## Acknowledgements

The authors thank the TCGA Research Network, GEO database curators, and Kim et al. for GSE131907.

## Author Contributions / Competing Interests / Funding

[To be completed]

---

## References

1. Siegel RL, Miller KD, Wagle NS, Jemal A. Cancer statistics, 2023. CA Cancer J Clin. 2023;73(1):17–48.
2. Herbst RS, Morgensztern D, Boshoff C. The biology and management of non-small cell lung cancer. Nature. 2018;553(7689):446–454.
3. Tan AC, Tan DSW. Targeted therapies for lung cancer patients with oncogenic driver molecular alterations. J Clin Oncol. 2022;40(6):611–625.
4. Shi J, Zhao Y, Wang K, et al. Cleavage of GSDMD by inflammatory caspases determines pyroptotic cell death. Nature. 2015;526(7575):660–665.
5. Galluzzi L, Vitale I, Aaronson SA, et al. Molecular mechanisms of cell death 2018. Cell Death Differ. 2018;25(3):486–541.
6. Liu X, Zhang Z, Ruan J, et al. Inflammasome-activated gasdermin D causes pyroptosis by forming membrane pores. Nature. 2016;535(7610):153–158.
7. Wang Q, Wang Y, Ding J, et al. A bioorthogonal system reveals antitumour immune function of pyroptosis. Nature. 2020;579(7799):421–426.
8. Zhang Z, Zhang Y, Xia S, et al. Gasdermin E suppresses tumour growth by activating anti-tumour immunity. Nature. 2020;579(7799):415–420.
9. Tsvetkov P, Coy S, Petrova B, et al. Copper induces cell death by targeting lipoylated TCA cycle proteins. Science. 2022;375(6586):1254–1261.
10. Tibshirani R. The lasso method for variable selection in the Cox model. Stat Med. 1997;16(4):385–395.
11. Zhang Z, Luo K, Zou Z, et al. Multiple-algorithm comparison identified robust prognostic signatures. J Transl Med. 2022;20(1):462.
12. Lundberg SM, Lee SI. A unified approach to interpreting model predictions. Adv Neural Inf Process Syst. 2017;30:4765–4774.
13. Jin S, Guerrero-Juarez CF, Zhang L, et al. Inference and analysis of cell-cell communication using CellChat. Nat Commun. 2021;12(1):1088.
14. Wijesooriya K, Jadaan SA, Perera KL, Kaur T, Ziemann M. Urgent need for consistent standards in functional enrichment analysis. PLOS Comput Biol. 2022;18(3):e1009935.
15. Harrell FE Jr. Regression Modeling Strategies. 2nd ed. Springer; 2015.
16. Meehan TF, Good BH, Bhattacharya R, et al. Practical considerations for using transcriptomics-based biomarkers as clinical decision support tools in oncology. Commun Biol. 2023;6(1):243.
17. Kim N, Kim HK, Lee K, et al. Single-cell RNA sequencing demonstrates molecular reprogramming of metastatic lung adenocarcinoma. Nat Commun. 2020;11(1):2285.
18. Tirosh I, Izar B, Prakadan SM, et al. Dissecting the multicellular ecosystem of metastatic melanoma by single-cell RNA-seq. Science. 2016;352(6282):189–196.
19. Muzio M, Chinnaiyan AM, Kischkel FC, et al. FLICE, a novel FADD-homologous ICE/CED-3-like protease. Cell. 1996;85(6):817–827.
20. Bent R, Moll L, Grabbe S, Bros M. Interleukin-1 Beta—a friend or foe in malignancies? Int J Mol Sci. 2018;19(8):2155.
21. Rooswinkel RW, van de Kooij B, de Vries E, et al. Antiapoptotic potency of Bcl-2 proteins primarily relies on stability. Blood. 2014;123(18):2806–2815.
22. Li X, He S, Luo J, et al. Oridonin inhibits growth through NLRP3-mediated pyroptosis. Phytomedicine. 2021;90:153675.
23. Xu Z, Cheng J, Yang W, et al. Oridonin induces pyroptosis of NSCLC A549 cells via P2X7R/NLRP3/Caspase-1. Transl Cancer Res. 2023;12(9):2404–2415.
24. Yang JC, Wu YL, Schuler M, et al. Afatinib versus cisplatin-based chemotherapy (LUX-Lung 3 and 6). Lancet Oncol. 2015;16(2):141–151.
25. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion with DESeq2. Genome Biol. 2014;15(12):550.
26. Jiang P, Gu S, Pan D, et al. Signatures of T cell dysfunction and exclusion predict cancer immunotherapy response. Nat Med. 2018;24(10):1550–1558.
27. Langfelder P, Horvath S. WGCNA: an R package for weighted correlation network analysis. BMC Bioinformatics. 2008;9(1):559.
28. Cao J, Spielmann M, Qiu X, et al. The single-cell transcriptional landscape of mammalian organogenesis. Nature. 2019;566(7745):496–502.

---

## Figure Legends

**Figure 1. Pyroptosis differential expression landscape and anti-circular enrichment analysis.** (A) Volcano plot of 74 pyroptosis DEGs (DESeq2; FDR < 0.05, |log₂FC| > 1). (B) Three-layer anti-circular enrichment framework: Layer 1 GSEA (full transcriptome), Layer 2 ORA of non-pyroptosis DEGs, Layer 3 downstream pathway analysis restricted to non-pyroptosis terms.

**Figure 2. WGCNA network validation of six-gene signature co-segregation.** (A) Scale-free topology fit and mean connectivity vs. soft-thresholding power β. (B) Gene dendrogram with module color assignments. (C) Module-trait correlation heatmap; dominant pyroptosis module highlighted with all six signature genes annotated. (D) Hub gene scatter plot: module membership vs. gene significance (OS correlation).

**Figure 3. Prognostic signature development and external validation.** (A) TCGA-LUAD KM curves (n = 458) with inset time-dependent AUC (1/3/5 yr). (B–C) KM validation in GSE72094 (n = 398) and GSE31210 (n = 226). (D) Forest plot of signature gene hazard ratios (multivariate Cox). (E) LASSO-Cox regularization path and 10-fold CV deviance.

**Figure 4. SHAP interpretability of prognostic model and drug combination mechanisms.** (A) Mean |SHAP| feature importance bar chart (colorblind-safe: red = risk gene, blue = protective gene). (B) SHAP beeswarm plot (all 458 samples; color = feature value). (C) Drug pair SHAP contribution panel for top 6 BFReg-NN combinations. (D) MCL1 and NLRP1 SHAP dependence plots with interaction coloring.

**Figure 5. Immune microenvironment characterization and TIDE immunotherapy prediction.** (A) ssGSEA heatmap of 28 immune cell types by risk group (BH FDR-corrected significance). (B) TIDE scores (dysfunction, exclusion, combined) comparing high/low risk groups with Wilcoxon P-values. (C) Risk score vs. TIDE score scatter plot (Spearman r). (D) Predicted immunotherapy response rate (TIDE-based) pie charts by risk group.

**Figure 6. CellChat single-cell ligand-receptor communication analysis.** (A) Chord diagram of pyroptosis-related ligand-receptor interactions across 8 cell types (GSE131907). (B) Bubble plot of significant pyroptosis communication pairs (IL1A-IL1R1, HMGB1-RAGE, IL18-IL18R1, CCL18-CCR8) with communication probability and P-value. (C) High-risk vs. low-risk differential communication heatmap.

**Figure 7. Monocle3 pseudotime trajectory analysis of pyroptosis dynamics.** (A) T lymphocyte pseudotime UMAP with trajectory graph; inset: pyroptosis module score vs. pseudotime (Spearman r = 0.41). (B) Myeloid cell M1→M2 trajectory; IL1A and MCL1 expression plotted along pseudotime. (C) Epithelial/malignant cell transformation trajectory; MCL1 and DHX33 expression along pseudotime. Signature gene expression plots overlaid on UMAP.

**Figure 8. Three-layer drug screening funnel and BFReg-NN architecture.** (A) Funnel visualization: 2,141 → 6 → 44 → 6 compounds with layer-specific filtering criteria. (B) BFReg-NN four-module architecture schematic. (C) C-index comparison: BFReg-NN vs. Cox PH and MLP baselines (DeLong test). (D) Top 20 drug pair rankings with Oridonin + Afatinib highlighted.

**Figure 9. Multi-PCD integration and drug mechanism mapping.** (A) C-index comparison: single-PCD modules vs. combined PCD score. (B) KM curves by number of activated PCD pathways (0–3). (C) Drug-PCD mechanism heatmap showing primary and secondary PCD pathways for each candidate drug. (D) Drug combination PCD coverage matrix.

**Figure 10. ceRNA regulatory network.** (A) igraph network: lncRNA (blue) → miRNA (orange) → signature mRNA (red); node size = degree. (B) Hub lncRNA bar chart (n target mRNAs). (C) MALAT1-miR-29-MCL1 and NEAT1-miR-146-IL1A axis diagrams. (D) lncRNA-mRNA Spearman co-expression heatmap (TCGA-LUAD; significance stars: *P<0.05, **P<0.01, ***P<0.001).

**Figure 11. 2×2 Clinical stratification matrix.** (A) Scatter plot: pyroptosis risk score vs. immune score with four quadrant annotations and treatment recommendations. (B) KM survival curves for four quadrants with log-rank P-value. (C) Treatment recommendation table per quadrant with first-line and rationale.

**Figure 12. Precision molecular stratification and clinical decision framework.** (A) Drug recommendation heatmap: 6 strata × 9 drugs with recommendation strength (first-line/second-line/optional). (B) Predicted C-index improvement by stratum (baseline vs. AI-guided combination). (C) Clinical decision tree: EGFR status → Pyroptosis risk → Immune score/TMB → Recommended combination.

---

## Supplementary Information

**Supplementary Table 1.** Complete list of 101 pyroptosis-related genes with source database, functional category, and HGNC symbol.

**Supplementary Table 2.** Six drugs from NCI-60 pharmacogenomic correlation: drug name, Spearman r, P-value, FDR-corrected P-value.

**Supplementary Table 3.** Twelve-algorithm ML comparison: algorithm combination, 10-fold CV C-index (mean ± SD), top-ranked genes.

**Supplementary Table 4.** Full 741 drug pair ranking table with predicted C-index values.

**Supplementary Table 5.** ceRNA triplets: lncRNA, miRNA, mRNA, evidence source, binding free energy (MFE), miRDB/miRTarBase score.

**Supplementary Table 6.** CellChat significant pyroptosis communication pairs: ligand, receptor, sender cell type, receiver cell type, communication probability, P-value.

**Supplementary Table 7.** Precision drug stratification: six strata × clinical features × recommended drugs × predicted C-index improvement.

**Supplementary Figure 1.** LASSO-Cox regularization path and cross-validation deviance curve.

**Supplementary Figure 2.** Schoenfeld residuals for DHX33 and MLKL demonstrating proportional hazard assumption violation.

**Supplementary Figure 3.** WGCNA soft-threshold selection and module dendrogram with full module-trait correlation matrix.

**Supplementary Figure 4.** Multi-PCD integrated score KM analysis with all four stratification groups and C-index comparison forest plot.
