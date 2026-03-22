# Cover Letter — NPJ Precision Oncology

---

[Your Name]
[Your Title, e.g., Professor / Associate Professor / MD, PhD]
[Department of ________, School of Medicine]
[University / Hospital Name]
[City, Province, China, Postal Code]
[Email: your.email@institution.edu.cn]
[Tel: +86-xxx-xxxx-xxxx]
[Date: March 21, 2026]

---

**To the Editorial Board of *npj Precision Oncology*,**

We are writing to submit our manuscript entitled:

**"A Pyroptosis-Based Six-Gene Prognostic Signature and AI-Driven Drug Combination Discovery in Lung Adenocarcinoma"**

for consideration as an **Article** in *npj Precision Oncology*.

---

## Why This Work Is Appropriate for *npj Precision Oncology*

Lung adenocarcinoma (LUAD) remains one of the most lethal malignancies worldwide, with a five-year survival rate of approximately 20%. Although immune checkpoint inhibitors and EGFR-targeted therapies have transformed treatment, a substantial proportion of patients derive limited benefit, highlighting the urgent need for novel prognostic biomarkers and precision drug strategies. *npj Precision Oncology* is an ideal venue for this work because the journal is specifically dedicated to translating multi-omics discovery into actionable clinical strategies—precisely the mandate of our study.

---

## Summary of Key Findings

Using TCGA-LUAD (n = 542 tumor, 59 normal), two independent GEO validation cohorts (GSE72094, n = 398; GSE31210, n = 226), and a single-cell atlas (GSE131907, 29,911 cells), we developed and validated a six-gene pyroptosis prognostic signature (**FADD, IL1A, NLRP1, MCL1, DHX33, MLKL**) with a bootstrap C-index of 0.650 [95% CI: 0.612–0.702]. The signature stratified patients into high- and low-risk groups with median OS of 38.4 versus 67.2 months (log-rank P < 0.001) and was independently validated in both GEO cohorts (GSE72094: P = 0.003; GSE31210: P = 0.032). A nomogram integrating clinical stage further improved discrimination to C-index = 0.703.

To identify clinically actionable drug combinations, we applied a three-layer screening funnel (CTD database → NCI-60 sensitivity correlation → SwissTargetPrediction/PPI network), reducing 2,141 candidate drugs to six high-confidence leads. We then deployed a **BFReg-NN** neural network framework to rank 741 drug pairs, identifying **Oridonin + Afatinib** as the top combination (C-index = 0.657). SHAP explainability analysis revealed that this combination mechanistically targets MCL1-mediated anti-apoptosis, NLRP1-driven pyroptosis activation, and FADD-dependent apoptotic convergence—a multi-programmed cell death strategy with strong biological rationale.

Critically, single-cell transcriptomic analysis demonstrated that pyroptosis signal intensity predicts T-cell exhaustion trajectories (r = 0.41, P < 0.001) and macrophage M1-to-M2 polarization, providing cellular-resolution mechanistic insight. Integration of pyroptosis, ferroptosis, and cuproptosis scores into a multi-PCD model further improved prognosis prediction (combined C-index = 0.659). A precision stratification framework defined six clinically relevant patient subtypes with tailored drug recommendations, achieving ΔC-index improvements of +3.0% to +5.4% over conventional staging.

---

## Novelty and Significance

Our study advances the field in three distinct ways that align with the scope of *npj Precision Oncology*:

1. **Biological novelty:** We provide the first systematic characterization of pyroptosis as a multi-layered regulatory axis in LUAD, supported by WGCNA co-expression module validation, ceRNA network mapping (MALAT1 → miR-29 → MCL1), single-cell trajectory analysis, and SHAP-confirmed mechanistic interpretability—forming a converging six-layer evidence matrix for each signature gene.

2. **Computational novelty:** The BFReg-NN framework, adapted from the SynerGNet paradigm originally developed for breast cancer, represents the first application of an AI-driven drug-pair scoring model to LUAD pyroptosis biology, with transparent algorithmic accountability via SHAP decomposition.

3. **Translational novelty:** Our six-stratum precision stratification (defined by EGFR mutation status, pyroptosis level, immune status, and TMB) provides immediately actionable treatment guidance for clinically heterogeneous LUAD patients, bridging computational discovery to clinical decision-making.

---

## Confirmations

We confirm that:

- This manuscript has not been published and is not under consideration elsewhere.
- All authors have approved the submission.
- The study uses publicly available datasets (TCGA, GEO) with no requirement for additional ethical approval beyond the original data collection.
- All analysis code will be made publicly available on GitHub upon acceptance.
- There are no conflicts of interest to declare.

We would be grateful if the editors would consider the following individuals as potential reviewers (or as reviewers to exclude, if applicable):

**Suggested reviewers:**
- [Reviewer 1 Name, Affiliation, Email — expert in computational oncology / pyroptosis]
- [Reviewer 2 Name, Affiliation, Email — expert in LUAD / precision medicine]
- [Reviewer 3 Name, Affiliation, Email — expert in AI drug discovery / systems biology]

---

We believe this work makes a significant contribution to the field of precision oncology and is well-suited to the readership of *npj Precision Oncology*. We look forward to your consideration.

Yours sincerely,

**[Corresponding Author Name]**
[Title, Department]
[Institution]
[Email]
[Tel]

On behalf of all co-authors:

[Co-author 1 Name], [Affiliation]
[Co-author 2 Name], [Affiliation]
[Co-author 3 Name], [Affiliation]
*(add as needed)*

---

*Word count of manuscript: ~4,800 words (main text); Abstract: 248 words*
*Figures: 6 main figures; Supplementary: 7 tables, 2 supplementary figures*
