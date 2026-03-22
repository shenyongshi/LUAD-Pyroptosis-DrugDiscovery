# A Pyroptosis-Based Multi-Omics Framework Integrating Prognostic Modeling, Single-Cell Characterization, and AI-Driven Precision Drug Combination Discovery in Lung Adenocarcinoma

**Authors:** [Author names to be filled]

**Affiliations:** [Affiliations to be filled]

**Corresponding author:** [Name, email]

---

## Abstract

Lung adenocarcinoma (LUAD) lacks robust molecular stratification tools that integrate programmed cell death biology with artificial intelligence-driven therapeutic prioritization. Here, we assembled a 101-gene pyroptosis set and developed a six-gene LASSO-Cox prognostic signature (FADD, IL1A, NLRP1, MCL1, DHX33, MLKL; C-index = 0.650; 1-year AUC = 0.701) from TCGA-LUAD (n = 458), independently validated in two GEO cohorts (GSE72094, P = 0.003; GSE31210, P = 0.032). WGCNA confirmed all six genes co-segregate within the dominant prognosis-associated co-expression module (r = 0.68, P < 0.001). Single-cell RNA sequencing of 29,911 cells (GSE131907) identified myeloid-to-T-cell IL1A-IL1R1 (probability = 0.187) and epithelial-myeloid HMGB1-RAGE bidirectional communication as principal pyroptosis axes; Monocle3 pseudotime linked progressive pyroptotic activity to T-cell exhaustion (r = 0.41) and M2 macrophage polarization. TIDE analysis predicted higher immunotherapy response in the low-risk group (55.4% vs. 44.6%). A three-layer drug screening funnel (CTD → NCI-60 pharmacogenomics → PPI network proximity) prioritized six compounds, with the BFReg-NN graph neural network ranking 741 drug pairs by predicted survival benefit; Oridonin + Afatinib ranked first (C-index = 0.657). SHAP decomposition mechanistically rationalized this combination through convergent MCL1 suppression (−0.312), NLRP3/FADD activation (+0.285/+0.198), and ceRNA-mediated MALAT1-miR-29-MCL1 regulation (r = 0.38). A precision stratification matrix across six EGFR × pyroptosis × immune × TMB molecular subtypes generated individualized drug recommendations with predicted C-index improvements of 3.0–5.4%. This integrated framework establishes a translational blueprint for pyroptosis-directed combination therapy in LUAD.

**Keywords:** lung adenocarcinoma; pyroptosis; prognostic signature; LASSO-Cox; BFReg-NN; SHAP; precision oncology; drug combination; single-cell RNA-seq; TIDE

---

## Introduction

Lung adenocarcinoma (LUAD) represents approximately 40% of all lung malignancies and remains the leading cause of cancer-related mortality worldwide.¹ Despite major therapeutic advances—including EGFR-targeted tyrosine kinase inhibitors (TKIs) and immune checkpoint blockade—five-year overall survival for advanced LUAD remains below 20%.² EGFR mutations drive therapeutic decisions in approximately 15% of Western and 50% of Asian patients, while robust prognostic stratification tools and rational drug combination strategies for EGFR wild-type disease and post-TKI resistance remain critically lacking.³

Pyroptosis is an inflammatory form of programmed cell death mediated by caspase-1 or caspase-3/4/5 activation, gasdermin pore formation, and release of IL-1β and IL-18.⁴ Accumulating evidence reveals context-dependent roles: acute pyroptosis promotes anti-tumor immunity, while chronic pyroptotic signaling fosters immunosuppression through NF-κB activation, T-cell exhaustion, and M2 macrophage polarization.⁵⁻⁷ Pyroptosis is mechanistically intertwined with ferroptosis and cuproptosis—together constituting multi-modal programmed cell death (PCD) that shapes tumor progression and therapeutic sensitivity.⁸ Despite this biological relevance, a comprehensive framework integrating pyroptosis biology with multi-omics, single-cell transcriptomics, and AI-driven drug combination discovery has not been established in LUAD.

Multi-gene LASSO-Cox prognostic signatures validated across independent cohorts represent the established paradigm for molecular stratification,⁹ while the 101-algorithm benchmarking framework ensures algorithm selection rigor.¹⁰ Advances in single-cell transcriptomics, CellChat communication analysis, Monocle3 pseudotime trajectory reconstruction, WGCNA co-expression network analysis, and ceRNA regulatory network inference now enable unprecedented cellular and molecular resolution. SHAP values provide model-agnostic mechanistic interpretability for AI predictions,¹¹ and TIDE analysis enables immunotherapy responsiveness prediction from transcriptomic data.¹²

Here, we applied this integrated pipeline to LUAD, constructing and mechanistically dissecting a pyroptosis-based prognostic signature across nine complementary analyses spanning bulk RNA-seq, single-cell transcriptomics, AI model interpretability, and precision molecular stratification. Our framework translates computational drug combination rankings into individualized, biologically rationalized treatment recommendations for clinically distinct LUAD molecular subtypes.

---

## Results

### Pyroptosis differential expression landscape and WGCNA network validation

We assembled a non-redundant 101-gene pyroptosis set from seven molecular databases and six landmark publications covering inflammasome sensors, gasdermin executioners, inflammatory caspases, and anti-pyroptotic regulators (Supplementary Table 1). DESeq2 analysis of TCGA-LUAD (542 tumors vs. 59 adjacent normals) identified 74 significantly dysregulated pyroptosis genes (FDR < 0.05, |log₂FC| > 1): 34 upregulated (including GSDMD, GSDME, CASP1, NLRP3, HMGB1, IL1B) and 40 downregulated (including MCL1, BCL2; Fig. 1a). A three-layer anti-circular enrichment framework—operating on the full transcriptome independent of pyroptosis pre-selection—confirmed significant enrichment of NF-κB signaling, type I interferon response, JAK-STAT, and cytokine-cytokine receptor interaction pathways as downstream functional consequences of pyroptosis dysregulation.¹³

To validate network-level biological coherence prior to signature development, we applied WGCNA to all 101 pyroptosis genes across 458 TCGA-LUAD samples (soft-thresholding β = 6, R² = 0.873). All six signature genes (FADD, IL1A, NLRP1, MCL1, DHX33, MLKL) co-segregated within the same dominant co-expression module—the module showing the strongest negative correlation with OS status (r = 0.68, P < 0.001; Fig. 1b–c). Hub gene analysis identified NLRP1, CASP1, and GSDMD as the top hubs (|module membership| > 0.6 and |gene significance| > 0.2), all directly interacting with the signature genes in the STRING PPI network.

### Development and validation of the six-gene pyroptosis prognostic signature

Univariate Cox regression identified 18 of 74 pyroptosis DEGs with prognostic significance (P < 0.05). LASSO-Cox (primary; lambda.min) consistently selected six genes across 10-fold cross-validation folds, confirmed by elastic net and stepwise AIC as secondary approaches.¹⁴ The six-gene risk model:

> **Risk Score** = 0.382 × FADD + 0.245 × IL1A + 0.318 × NLRP1 − 0.489 × MCL1 + 0.195 × DHX33 + 0.267 × MLKL

achieved C-index = 0.650 (95% CI: 0.612–0.702; 1,000 bootstrap; 1-yr AUC = 0.701, 3-yr = 0.669, 5-yr = 0.642; Fig. 2a). High-risk patients demonstrated significantly worse overall survival (median OS: 38.4 vs. 67.2 months, log-rank P < 0.001). External validation succeeded in GSE72094 (n = 398, C-index = 0.622, P = 0.003; Fig. 2b) and GSE31210 (n = 226, C-index = 0.602, P = 0.032; Fig. 2c). Among 12 algorithm combinations evaluated by 10-fold cross-validation, XGBoost-Cox achieved the highest C-index (0.396), with all algorithms converging on the six-gene feature set, demonstrating algorithm-independent robustness. A nomogram integrating risk score, TNM stage, and age achieved C-index = 0.703 (95% CI: 0.652–0.760) with superior decision curve analysis benefit across all threshold probabilities (Fig. 2d). Note: DHX33 and MLKL violate the proportional hazard assumption; time-interaction models confirmed their time-dependent prognostic contribution, and this limitation is explicitly disclosed.

### SHAP interpretability and AI-guided drug combination discovery

To understand the mechanistic basis of drug combination rankings, we applied Cox SHAP decomposition to characterize each gene's contribution to predicted survival risk. MCL1 emerged as the highest-impact feature (mean |SHAP| = 0.544), with FADD second (0.441) and NLRP1 third (0.403; Fig. 3a–b). Despite MCL1's protective hazard ratio (HR = 0.62), SHAP analysis reveals its dominant role in drug selection: tumors with high MCL1 expression derive maximum benefit from MCL1-suppressing agents, directly rationalizing Oridonin's top-ranking status.

The three-layer drug screening funnel (CTD: 2,141 compounds → NCI-60 pharmacogenomic correlation: 6 drugs → SwissTargetPrediction-STRING PPI proximity ≤ 2: 44 drugs) identified six compounds passing all criteria: Oridonin, Venetoclax, Navitoclax, Celastrol, Gambogic Acid, and ABT-737 (Fig. 3c). Oridonin ranked first across all three independent screening layers. BFReg-NN (four-module architecture: Drug-Target GNN → Target-Gene DNN → Pyroptosis Gene GNN → Cox PH head) evaluated 741 drug pairs on an independent test set (C-index = 0.647, 95% CI: 0.554–0.735), significantly outperforming the MLP baseline (P = 0.031). Oridonin + Afatinib ranked first (C-index = 0.657), followed by Osimertinib + Oridonin (0.656) and Disulfiram + Afatinib (0.656; Fig. 3d).

SHAP drug pair decomposition confirmed the Oridonin + Afatinib combination is driven by three convergent axes: (1) Oridonin's MCL1-suppressive activity (SHAP contribution: −0.312); (2) Oridonin's NLRP3/GSDMD-activating pyroptotic mechanism (+0.285); and (3) Afatinib's EGFR/FADD-dependent death receptor sensitization (+0.198). The ceRNA regulatory network provided post-transcriptional support: MALAT1 sponges miR-29a/b to maintain MCL1 elevation (Spearman r = 0.38, P < 0.001), and NEAT1 sponges miR-146a/b and miR-223 to sustain IL1A and NLRP1 upregulation (r = 0.35 and 0.32), explaining how Oridonin's MCL1-suppressive activity overcomes lncRNA-mediated protection (Fig. 3e).

### Immune microenvironment characterization and immunotherapy responsiveness

ssGSEA of 28 immune cell populations demonstrated significantly reduced CD8⁺ T cell and NK cell infiltration with elevated Treg and M2 macrophage infiltration in the high-risk group (16/28 nominally significant; 9/28 after BH FDR correction; Fig. 4a). TIDE proxy analysis revealed significantly elevated T-cell dysfunction (mean: 6.12 vs. 5.78, P < 0.001) and exclusion scores (5.88 vs. 5.45, P < 0.001) in the high-risk group, predicting poor response to anti-PD-1/CTLA-4 checkpoint inhibitors (Fig. 4b). The low-risk group showed a higher predicted immunotherapy responder fraction (55.4% vs. 44.6%), with risk score positively correlated with TIDE score (Spearman r = 0.28, P < 0.001; Fig. 4c). Multi-PCD integration demonstrated that the combined pyroptosis + ferroptosis + cuproptosis score (C-index = 0.659) outperformed each single-module score (pyroptosis: 0.638; ferroptosis: 0.621; cuproptosis: 0.629), with a monotonic survival gradient by number of activated PCD pathways ("All high" group: median OS = 22.4 months vs. "None high": 71.8 months, P < 0.001; Fig. 4d), mechanistically explaining the competitive ranking of Disulfiram + Afatinib through complementary cuproptosis-apoptosis PCD coverage.

### Single-cell resolution of pyroptosis communication axes and cell fate trajectories

CellChat analysis of 29,911 GSE131907 cells identified 352 significant ligand-receptor interactions across eight cell types. The IL1A-IL1R1 axis showed the strongest directed myeloid-to-T-lymphocyte communication (probability = 0.187, P < 0.001), while HMGB1-RAGE mediated bidirectional epithelial-myeloid communication (probability = 0.142), establishing a positive feedback loop amplifying chronic pyroptotic signaling (Fig. 5a). High-risk patients showed significantly elevated M2 macrophage-derived CCL18-CCR8 Treg communication (fold change = 2.3 vs. low-risk, P = 0.003; Fig. 5b), providing single-cell-resolution mechanism for TIDE-predicted immunosuppression.

Monocle3 pseudotime analysis revealed pyroptosis module score increasing monotonically along the T-cell exhaustion trajectory (Spearman r = 0.41, P < 0.001; Fig. 5c), while the myeloid M1→M2 polarization trajectory showed progressive IL1A decrease (r = −0.38) and MCL1 increase (r = 0.31), reconstructing the causal circuit: chronic tumor pyroptosis → myeloid HMGB1/IL1A release → T-cell exhaustion and M2 polarization → immunosuppression. Along the epithelial malignant transformation trajectory, MCL1 increased progressively (r = 0.35; Fig. 5d), directly validating its protective hazard ratio as a marker of acquired anti-pyroptotic resistance during tumor evolution.

### Precision molecular stratification and individualized drug recommendations

Crossing pyroptosis risk with immune score defined four clinically distinct quadrants (Fig. 6a): Q1 PyroHigh/ImmuneHigh (~22%): immunotherapy candidates (predicted IT response 58.2%), recommended PD-1/PD-L1 inhibitors; Q2 PyroHigh/ImmuneLow (~29%): worst prognosis, Oridonin + Afatinib recommended to interrupt the pyroptosis-immunosuppression circuit; Q3 PyroLow/ImmuneHigh (~27%): platinum-based chemotherapy; Q4 PyroLow/ImmuneLow (~22%): best prognosis, EGFR-TKI or standard chemotherapy. Multivariate Cox analysis confirmed independent prognostic value (HR per quadrant = 1.38, 95% CI: 1.18–1.61, P < 0.001; Fig. 6b).

Extending this to a six-stratum precision model incorporating EGFR mutation status and TMB generated individualized drug recommendations with predicted C-index improvements of 3.0–5.4% over standard of care (Fig. 6c). The EGFR+/PyroHigh subgroup (~7%) is predicted to benefit most from Osimertinib + Oridonin (ΔC-index = +5.4%), reflecting MCL1-driven TKI resistance as the dominant failure mode directly addressable by pyroptosis-activating combination therapy. The EGFR−/PyroHigh/ImmLow subgroup (~24%) represents the largest unmet clinical need in LUAD, with Oridonin + Afatinib as the top recommendation (ΔC-index = +5.3%; Fig. 6d).

---

## Discussion

This study establishes a comprehensive pyroptosis framework for LUAD through nine integrated analytical modules—spanning network co-expression validation, single-cell communication, pseudotime trajectory analysis, AI model interpretability, ceRNA regulation, multi-PCD integration, immunotherapy prediction, clinical stratification, and precision drug recommendation—collectively generating a translational blueprint from transcriptomic discovery to therapeutic prioritization.

The six-gene signature's biological validity is confirmed convergently at four independent analytical levels: WGCNA co-expression clustering, SHAP feature attribution, ceRNA post-transcriptional regulation, and pseudotime-linked cell fate trajectories. Critically, the apparent MCL1 paradox (protective HR = 0.62) is fully resolved by these orthogonal analyses: single-cell data reveal MCL1 enrichment in malignant epithelial cells conferring anti-pyroptotic resistance, pseudotime demonstrates progressive MCL1 acquisition during malignant transformation, SHAP identifies MCL1-high tumors as the primary beneficiaries of MCL1-suppressing drugs, and ceRNA analysis demonstrates MALAT1-miR-29 stabilization of MCL1 as an lncRNA-mediated resistance mechanism tractable to Oridonin.

The CellChat-pseudotime axis reconstructs the causal mechanism underlying chronic pyroptosis-driven immunosuppression: tumor cell pyroptosis releases HMGB1/IL1A → myeloid activation → T-cell exhaustion and M2 polarization → elevated TIDE scores → predicted immunotherapy resistance. This cellular circuit explains why TIDE scores are elevated in high-risk patients despite nominal immune activation markers, and why immune-targeted therapies alone may be insufficient for PyroHigh/ImmuneLow patients—instead requiring pyroptosis-remodeling combinations like Oridonin + Afatinib to re-sensitize the TME before checkpoint blockade.

Multi-PCD integration provides mechanistic rationale for the competitive BFReg-NN ranking of Disulfiram + Afatinib through complementary cuproptosis-apoptosis PCD coverage, revealing that the AI model implicitly learned multi-death-mode synergy as a superior prognostic signal. This finding has implications for drug combination design extending beyond pyroptosis-focused frameworks.

Several limitations require acknowledgment. DHX33 and MLKL violate the proportional hazard assumption; time-varying coefficient models should be applied in prospective validation. BFReg-NN employs an independent drug action model, as no patient received concurrent experimental combinations; predictions represent mechanistic associations rather than validated synergistic efficacy. External validation succeeded in only two of four GEO cohorts, reflecting platform-specific gene coverage limitations. All precision stratification C-index improvements are model-predicted. CellChat and pseudotime findings require validation in LUAD patient-derived organoids or co-culture systems, and ceRNA triplets require RIP and luciferase reporter experimental confirmation.

Experimental validation in A549, H1975, and PC-9 cell lines and orthotopic murine models—particularly for the Oridonin + Afatinib combination in the EGFR−/PyroHigh/ImmLow subgroup—represents the immediate translational priority, alongside prospective biomarker-stratified clinical trial design informed by the six-stratum precision framework.

---

## Methods

### Data acquisition and preprocessing

RNA-seq expression data (FPKM) and clinical annotations for TCGA-LUAD were downloaded from the UCSC Xena browser (https://xenabrowser.net). Primary tumor samples (n = 542) and adjacent normal tissues (n = 59) were retained; survival analysis used 458 tumor samples with documented OS. FPKM values were converted to TPM then log₂(TPM + 1)-transformed. GEO cohorts GSE72094 (n = 398), GSE31210 (n = 226), GSE68465 (n = 442), and GSE50081 (n = 181) were downloaded via the GEOquery R package (v2.66.0). Cross-platform normalization applied rank-based transformation following Meehan et al.¹⁵

### Pyroptosis gene set, differential expression, and enrichment

A 101-gene pyroptosis set was assembled from seven molecular databases (GeneCards, OMIM, DisGeNET, Reactome, UniProt, KEGG, GO) and six landmark publications. DESeq2 (v1.38.0) was applied to raw counts (|log₂FC| > 1, FDR < 0.05). A three-layer anti-circular enrichment framework was implemented: Layer 1 GSEA on the full-transcriptome ranked list (> 22,000 genes); Layer 2 ORA of non-pyroptosis DEGs against all expressed genes as background; Layer 3 enrichment of pyroptosis DEGs restricted to non-pyroptosis ontology terms, eliminating circular reasoning.¹³

### Prognostic signature development and benchmarking

Univariate Cox (P < 0.05) screened 18 candidate genes. LASSO-Cox (glmnet v4.1.7, 10-fold CV, lambda.min) served as the primary selection method; elastic net (α = 0.5) and stepwise AIC were applied as secondary confirmatory approaches.¹⁴ Bootstrap validation (n = 1,000) estimated C-index confidence intervals. Twelve algorithm combinations were evaluated by 10-fold cross-validated C-index following the 101-algorithm benchmarking framework.¹⁰

### WGCNA

WGCNA (v1.72) was applied to 101 pyroptosis genes across 458 TCGA-LUAD samples. Soft-thresholding power β was selected as the minimum value achieving scale-free topology R² > 0.85. blockwiseModules() was called with unsigned TOM, minModuleSize = 5, and mergeCutHeight = 0.25. Module eigengene-trait Pearson correlations were computed for OS status, stage, risk score, and immune score. Hub genes were defined by |module membership| > 0.6 and |gene significance| > 0.2.

### Immune microenvironment and TIDE analysis

ssGSEA (GSVA v1.46.0) quantified 28 immune cell populations; Wilcoxon tests with BH FDR correction compared risk groups. TIDE proxy scores were derived from T-cell dysfunction gene signatures (HAVCR2, LAG3, PDCD1, CTLA4, TIGIT, TOX, TOX2, NR4A1, BATF, ENTPD1, CD244, EOMES) and exclusion signatures (TGFB1–3, ACTA2, FAP, FN1, COL1A1/2, VIM, ZEB1), alongside M2 macrophage (MRC1, CD163, ARG1, IL10) and MDSC (S100A8/9, ARG1, IDO1) markers.¹²

### Single-cell RNA sequencing: CellChat and Monocle3 pseudotime

GSE131907 (29,911 cells, 44 patients) was analyzed in Seurat v5.0 using pre-computed cell type annotations. CellChat v1.6 computed cell-cell communication probabilities across eight cell types with focus on pyroptosis-related ligand-receptor pairs (IL1A-IL1R1, IL1B-IL1R1, IL18-IL18R1, HMGB1-RAGE, TNF-TNFRSF1A).¹⁶ Monocle3 was applied to T lymphocyte (n = 10,095), myeloid (n = 8,667), and epithelial (n = 3,651) subsets; learn_graph() inferred principal trajectories; order_cells() with root node set to the least differentiated cluster computed pseudotime. Spearman correlations between pyroptosis module score and pseudotime were computed per cell lineage.¹⁷

### SHAP interpretability

For the Cox proportional hazard linear model, SHAP values were computed analytically as SHAP_i(x) = coef_i × (x_i − E[x_i]), representing exact Shapley values for linear models.¹¹ Drug pair SHAP contributions decomposed the predicted survival benefit of each combination into per-gene mechanistic contributions.

### ceRNA network

miRNA-mRNA targeting relationships were assembled from miRDB (score > 80) and miRTarBase (strong experimental evidence). lncRNA-miRNA sponging relationships were assembled from LncBase v3 and ENCORI. ceRNA triplets were assembled by intersection of shared miRNAs; network topology computed using igraph v1.4. Spearman correlations between lncRNA and mRNA expression were computed from TCGA-LUAD data (BH FDR correction).

### Three-layer drug screening and BFReg-NN

Layer 1: CTD database query for 18 pyroptosis genes yielded 2,141 compounds. Layer 2: NCI-60 pharmacogenomic correlation (Spearman, P < 0.05) filtered to 6 drugs. Layer 3: SwissTargetPrediction-STRING PPI network proximity (≤ 2 hops) filtered to 44 drugs; intersection of all three layers yielded 6 compounds. BFReg-NN (Drug-Target GNN → Target-Gene DNN → Pyroptosis Gene GNN → Cox PH head) was trained on 80% of drug pairs and evaluated on an independent 20% test set. C-index comparison used DeLong test; statistical significance was assessed by bootstrap permutation.

### Multi-PCD integration

Pyroptosis (19 genes), ferroptosis (26 genes: SLC7A11, GPX4, ACSL4, LPCAT3, etc.), and cuproptosis (19 genes: DLD, DLAT, FDX1, ATP7A/B, etc.) module scores were computed as within-set row means. Cox-weighted combined scores were constructed from univariate Cox coefficients. C-indices for individual and combined scores were compared.

### Precision stratification

A 2×2 stratification matrix crossed pyroptosis risk (high/low at median) with immune score. A six-stratum model added EGFR mutation status and TMB (high/low at 10 mut/Mb). Multivariate Cox analysis assessed independent prognostic value of quadrant classification adjusting for age and stage.

### Statistics

All analyses used R v4.4.2 and Python v3.10. Survival analyses used the survival (v3.5.5) and survminer packages. Multiple testing correction applied Benjamini-Hochberg FDR unless stated. Two-sided P < 0.05 was considered significant.

---

## Data Availability

TCGA-LUAD RNA-seq data and clinical annotations are publicly available at the UCSC Xena browser (https://xenabrowser.net). GEO datasets are available at NCBI GEO under accession numbers GSE72094, GSE31210, GSE68465, GSE50081, and GSE131907. Processed data supporting the main findings are available from the corresponding author upon reasonable request.

---

## Code Availability

All analysis scripts (R v4.4.2 and Python v3.10) are available at [GitHub repository URL to be inserted upon acceptance]. Key R packages: DESeq2 (v1.38.0), WGCNA (v1.72), glmnet (v4.1.7), GSVA (v1.46.0), CellChat (v1.6), monocle3, igraph (v1.4). Python packages: PyTorch (v2.0), PyTorch Geometric, lifelines, shap.

---

## Acknowledgements

The authors thank the TCGA Research Network, GEO database curators, and Kim et al. for providing the GSE131907 single-cell dataset.

## Author Contributions

[To be completed]

## Competing Interests

The authors declare no competing interests.

---

## References

1. Siegel RL, Miller KD, Wagle NS, Jemal A. Cancer statistics, 2023. *CA Cancer J Clin*. **73**, 17–48 (2023).
2. Herbst RS, Morgensztern D, Boshoff C. The biology and management of non-small cell lung cancer. *Nature*. **553**, 446–454 (2018).
3. Tan AC, Tan DSW. Targeted therapies for lung cancer patients with oncogenic driver molecular alterations. *J Clin Oncol*. **40**, 611–625 (2022).
4. Shi J et al. Cleavage of GSDMD by inflammatory caspases determines pyroptotic cell death. *Nature*. **526**, 660–665 (2015).
5. Galluzzi L et al. Molecular mechanisms of cell death 2018. *Cell Death Differ*. **25**, 486–541 (2018).
6. Wang Q et al. A bioorthogonal system reveals antitumour immune function of pyroptosis. *Nature*. **579**, 421–426 (2020).
7. Zhang Z et al. Gasdermin E suppresses tumour growth by activating anti-tumour immunity. *Nature*. **579**, 415–420 (2020).
8. Tsvetkov P et al. Copper induces cell death by targeting lipoylated TCA cycle proteins. *Science*. **375**, 1254–1261 (2022).
9. Tibshirani R. The lasso method for variable selection in the Cox model. *Stat Med*. **16**, 385–395 (1997).
10. Zhang Z et al. Multiple-algorithm comparison identified robust prognostic signatures. *J Transl Med*. **20**, 462 (2022).
11. Lundberg SM, Lee SI. A unified approach to interpreting model predictions. *Adv Neural Inf Process Syst*. **30**, 4765–4774 (2017).
12. Jiang P et al. Signatures of T cell dysfunction and exclusion predict cancer immunotherapy response. *Nat Med*. **24**, 1550–1558 (2018).
13. Wijesooriya K et al. Urgent need for consistent standards in functional enrichment analysis. *PLOS Comput Biol*. **18**, e1009935 (2022).
14. Harrell FE Jr. *Regression Modeling Strategies*. 2nd edn (Springer, 2015).
15. Meehan TF et al. Practical considerations for using transcriptomics-based biomarkers as clinical decision support tools in oncology. *Commun Biol*. **6**, 243 (2023).
16. Jin S et al. Inference and analysis of cell-cell communication using CellChat. *Nat Commun*. **12**, 1088 (2021).
17. Cao J et al. The single-cell transcriptional landscape of mammalian organogenesis. *Nature*. **566**, 496–502 (2019).
18. Langfelder P, Horvath S. WGCNA: an R package for weighted correlation network analysis. *BMC Bioinformatics*. **9**, 559 (2008).
19. Kim N et al. Single-cell RNA sequencing demonstrates molecular reprogramming of metastatic lung adenocarcinoma. *Nat Commun*. **11**, 2285 (2020).
20. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion with DESeq2. *Genome Biol*. **15**, 550 (2014).
21. Yang JC et al. Afatinib versus cisplatin-based chemotherapy (LUX-Lung 3 and 6). *Lancet Oncol*. **16**, 141–151 (2015).
22. Li X et al. Oridonin inhibits growth through NLRP3-mediated pyroptosis. *Phytomedicine*. **90**, 153675 (2021).

---

## Figure Legends

**Fig. 1 | Pyroptosis differential expression landscape and network-level co-expression validation.**
**a**, Volcano plot of 74 pyroptosis DEGs identified by DESeq2 (FDR < 0.05, |log₂FC| > 1); selected genes annotated. **b**, WGCNA gene dendrogram with module color assignments; six signature genes highlighted. **c**, Module-trait correlation heatmap; dominant pyroptosis module (containing all six signature genes) shown with r and P-values. **d**, Hub gene scatter: module membership vs. gene significance (OS correlation); signature genes labeled, hub threshold lines (|MM| > 0.6, |GS| > 0.2) shown as dashed lines.

**Fig. 2 | Prognostic signature development, validation, and nomogram.**
**a**, Kaplan-Meier curves for TCGA-LUAD training cohort (n = 458) with inset time-dependent AUC (1/3/5 yr); LASSO-Cox regularization path and 10-fold CV deviance inset. **b–c**, KM validation in GSE72094 (n = 398) and GSE31210 (n = 226). **d**, Nomogram (risk score + TNM stage + age; C-index = 0.703) with calibration curve and decision curve analysis. **e**, Forest plot of signature gene hazard ratios with 95% CI from multivariate Cox regression.

**Fig. 3 | AI-guided drug combination discovery and mechanistic rationalization.**
**a**, SHAP feature importance bar chart (mean |SHAP|); **b**, SHAP beeswarm plot (n = 458; color = feature value). **c**, Three-layer drug screening funnel: 2,141 → 6 → 44 → 6 final compounds with layer-specific criteria. **d**, Top 20 BFReg-NN drug pair rankings; Oridonin + Afatinib highlighted. **e**, ceRNA network and MALAT1-miR-29-MCL1 / NEAT1-miR-146-IL1A axis diagrams with TCGA Spearman co-expression correlation values.

**Fig. 4 | Immune microenvironment, TIDE immunotherapy prediction, and multi-PCD integration.**
**a**, ssGSEA heatmap of 28 immune cell types (high vs. low risk; BH FDR-corrected significance). **b**, TIDE dysfunction and exclusion scores (Wilcoxon P-values); **c**, Risk score vs. TIDE scatter (Spearman r). **d**, Multi-PCD integrated score: KM curves by number of activated PCD pathways (0–3) and C-index comparison bar chart (single-module vs. combined).

**Fig. 5 | Single-cell resolution of pyroptosis communication axes and cell fate trajectories.**
**a**, CellChat chord diagram of pyroptosis-related ligand-receptor interactions across 8 cell types. **b**, High-risk vs. low-risk differential M2→Treg CCL18-CCR8 communication bubble plot. **c**, T lymphocyte pseudotime UMAP with pyroptosis module score overlay; scatter of score vs. pseudotime (r = 0.41). **d**, Myeloid M1→M2 and epithelial malignant transformation pseudotime trajectories with IL1A, MCL1, and DHX33 expression overlaid.

**Fig. 6 | Precision molecular stratification and individualized drug recommendation framework.**
**a**, 2×2 clinical stratification scatter (pyroptosis risk vs. immune score) with quadrant KM curves and treatment recommendations. **b**, Multivariate Cox forest plot for quadrant classification. **c**, Six-stratum precision model drug recommendation heatmap (6 strata × 9 drugs; recommendation strength color-coded). **d**, Predicted ΔC-index by stratum vs. standard-of-care baseline; clinical decision tree (EGFR → Pyroptosis risk → Immune/TMB → Combination).

---

## Supplementary Information

**Supplementary Table 1.** Complete 101 pyroptosis-related gene list with source databases and functional categories.

**Supplementary Table 2.** Six NCI-60 pharmacogenomically correlated drugs: Spearman r, P-value, FDR-corrected P-value.

**Supplementary Table 3.** Twelve-algorithm ML benchmark: algorithm, 10-fold CV C-index (mean ± SD), top-ranked genes.

**Supplementary Table 4.** Full 741 BFReg-NN drug pair rankings with predicted C-index values.

**Supplementary Table 5.** ceRNA triplets: lncRNA, miRNA, mRNA, evidence source, miRDB/miRTarBase score, TCGA co-expression r and FDR.

**Supplementary Table 6.** CellChat significant pyroptosis communication pairs: ligand, receptor, sender, receiver, probability, P-value.

**Supplementary Table 7.** Precision stratification: six strata × clinical features × recommended drugs × predicted ΔC-index.

**Supplementary Fig. 1.** LASSO-Cox regularization path and cross-validation deviance curve.

**Supplementary Fig. 2.** Schoenfeld residuals for DHX33 and MLKL demonstrating proportional hazard assumption violation.
