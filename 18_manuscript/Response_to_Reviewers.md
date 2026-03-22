# Response to Reviewers

**Manuscript Title (Original):** A Pyroptosis-Based Multi-Omics Framework Integrating Prognostic Modeling, Single-Cell Characterization, and AI-Driven Precision Drug Combination Discovery in Lung Adenocarcinoma

**Manuscript Title (Revised):** Pyroptosis-Based Prognostic Modeling and AI-Guided Drug Combination Prioritization in Lung Adenocarcinoma

**Journal:** npj Precision Oncology

---

We sincerely thank the Editor and both Reviewers for their thorough, constructive, and expert evaluation of our manuscript. The comments have substantially improved the rigor, precision, and reproducibility of our work. We have addressed every point systematically below. All changes are described with exact original-to-revised text mappings, and the complete revised manuscript is provided as a separate file.

We respond to the major comments first (Major 1–5) followed by the minor comments (Minor 1–3).

---

## Major Comments

---

### Major Comment 1

**Reviewer Comment:**
The drug-combination discovery framework is insufficiently grounded in clinically observed treatment-outcome labels, making the claims of survival benefit ranking and individualized treatment recommendation substantially overstated. The BFReg-NN predictions are derived from an Independent Drug Action (IDA) model in the absence of any patients who received these combinations concurrently. The terms "survival benefit ranking" and "individualized treatment recommendation" imply clinical outcomes data that do not exist in this dataset.

**Our Response:**
The Reviewer is entirely correct. BFReg-NN employs an Independent Drug Action (IDA) assumption, which models the expected effect of a drug combination as an additive function of single-agent mechanistic contributions—it does not require, nor does it use, data from patients who received concurrent combination therapy. The C-index values reported for ranked drug pairs measure the discriminative ability of BFReg-NN-predicted co-targeting scores under this model, not observed survival benefit from administered combinations. We have over-stated the clinical interpretation in the original manuscript. We have now corrected all relevant language throughout the Abstract, Results, and Discussion to reflect that BFReg-NN generates computationally derived co-targeting priority scores and computationally prioritized treatment candidates, not validated survival benefit rankings or individualized clinical recommendations. We have also added an explicit, expanded IDA limitation statement in the Limitations paragraph of the Discussion, and clarified the meaning of C-index in this context in the Results section.

**Manuscript Changes:**

*Abstract — Change 1:*
> **Old:** "...SHAP decomposition mechanistically rationalized this combination through convergent MCL1 suppression..."
>
> **New:** "...SHAP decomposition provided mechanistic rationalization for this combination through convergent MCL1 suppression..."

*Abstract — Change 2:*
> **Old:** "A precision stratification matrix across six EGFR × pyroptosis × immune × TMB molecular subtypes generated individualized drug recommendations with predicted C-index improvements of 3.0–5.4%."
>
> **New:** "A precision stratification matrix across six EGFR × pyroptosis × immune × TMB molecular subtypes generated computationally prioritized treatment candidates for each molecular subtype, with predicted C-index improvements of 3.0–5.4% over staging alone."

*Abstract — Change 3:*
> **Old:** "This integrated framework establishes a translational blueprint for pyroptosis-directed combination therapy in LUAD."
>
> **New:** "This integrated framework provides a computational foundation for pyroptosis-directed combination therapy prioritization in LUAD."

*Results, Section 3 (SHAP and drug combination discovery) — Change 4:*
> **Old:** "BFReg-NN (four-module architecture: Drug-Target GNN → Target-Gene DNN → Pyroptosis Gene GNN → Cox PH head) evaluated 741 drug pairs on an independent test set (C-index = 0.647, 95% CI: 0.554–0.735), significantly outperforming the MLP baseline (P = 0.031). Oridonin + Afatinib ranked first (C-index = 0.657), followed by Osimertinib + Oridonin (0.656) and Disulfiram + Afatinib (0.656; Fig. 3d)."
>
> **New:** "BFReg-NN (four-module architecture: Drug-Target GNN → Target-Gene DNN → Pyroptosis Gene GNN → Cox PH head) evaluated 741 drug pairs on an independent test set (C-index = 0.647, 95% CI: 0.554–0.735), significantly outperforming the MLP baseline (P = 0.031). These C-index values reflect the discriminative ability of BFReg-NN-predicted co-targeting scores, derived under an independent drug action (IDA) model assumption, and do not represent outcomes from patients who received these combinations concurrently. Oridonin + Afatinib achieved the highest predicted co-targeting priority score (C-index = 0.657), followed by Osimertinib + Oridonin (0.656) and Disulfiram + Afatinib (0.656; Fig. 3d)."

*Results, Section 6 (Precision stratification) — Change 5:*
> **Old:** "...generated individualized drug recommendations with predicted C-index improvements of 3.0–5.4% over standard of care (Fig. 6c)."
>
> **New:** "...generated computationally prioritized treatment candidates for each stratum, with predicted C-index improvements of 3.0–5.4% over staging-based prognosis alone (Fig. 6c)."

*Discussion, Limitations paragraph — Change 6:*
> **Old:** "BFReg-NN employs an independent drug action model, as no patient received concurrent experimental combinations; predictions represent mechanistic associations rather than validated synergistic efficacy."
>
> **New:** "BFReg-NN employs an independent drug action (IDA) model, as no patient in any dataset used in this study received concurrent experimental combinations; predictions represent computationally derived co-targeting priorities based on mechanistic associations between drug targets, pyroptosis gene expression, and Cox survival coefficients, not validated synergistic efficacy from clinical or preclinical combination studies. The ranked C-index values (e.g., 0.657 for Oridonin + Afatinib) measure how well the IDA-predicted co-targeting score discriminates survival outcomes under this model assumption, and should not be interpreted as quantified survival benefit from combined administration."

---

### Major Comment 2

**Reviewer Comment:**
The manuscript uses a TIDE-like proxy rather than a validated TIDE implementation, yet the Results and Abstract overstate this as direct immunotherapy response prediction. Claiming "TIDE analysis predicts immunotherapy response" when the analysis uses a custom gene-signature approximation rather than the validated TIDE algorithm from Jiang et al. 2018 is misleading. The Abstract statement "TIDE analysis predicted higher immunotherapy response in the low-risk group (55.4% vs. 44.6%)" presents a specific numerical rate as though it derives from validated algorithm output.

**Our Response:**
We fully accept this criticism. Our implementation computes mean expression of dysfunction-associated and exclusion-associated gene signatures (HAVCR2, LAG3, PDCD1, CTLA4, TIGIT, etc. for dysfunction; TGFB1–3, ACTA2, FAP, FN1, etc. for exclusion) as transcriptomic proxies for immune dysfunction and exclusion. This approach is conceptually analogous to the TIDE framework but does not represent output from the validated TIDE algorithm of Jiang et al. (Nat Med, 2018), which was developed and calibrated on immunotherapy-treated cohorts using a specific regression model. We have now: (1) renamed all instances of "TIDE analysis" to "TIDE-proxy analysis"; (2) reframed results as "consistent with impaired immunotherapy responsiveness" rather than "predicts immunotherapy response rate"; (3) removed the specific 55.4% vs. 44.6% immunotherapy responder fraction from the Abstract and replaced it with a statement about elevated dysfunction/exclusion scores; (4) added explicit clarification in the Methods section that our gene-signature-based estimates are analogous in concept to TIDE but do not represent validated TIDE algorithm output; and (5) corrected the Methods section heading from "Immune microenvironment and TIDE analysis" to "Immune microenvironment and TIDE-proxy immune dysfunction estimation."

**Manuscript Changes:**

*Abstract — Change 1:*
> **Old:** "TIDE analysis predicted higher immunotherapy response in the low-risk group (55.4% vs. 44.6%)."
>
> **New:** "TIDE-proxy transcriptomic analysis identified elevated T-cell dysfunction and exclusion scores in the high-risk group (P < 0.001), suggesting impaired checkpoint immunotherapy responsiveness."

*Results, Section 4 heading:*
> **Old:** "### Immune microenvironment characterization and immunotherapy responsiveness"
>
> **New:** "### Immune microenvironment characterization and TIDE-proxy immune dysfunction estimation"

*Results, Section 4 — Change 2:*
> **Old:** "TIDE proxy analysis revealed significantly elevated T-cell dysfunction (mean: 6.12 vs. 5.78, P < 0.001) and exclusion scores (5.88 vs. 5.45, P < 0.001) in the high-risk group, predicting poor response to anti-PD-1/CTLA-4 checkpoint inhibitors (Fig. 4b). The low-risk group showed a higher predicted immunotherapy responder fraction (55.4% vs. 44.6%), with risk score positively correlated with TIDE score (Spearman r = 0.28, P < 0.001; Fig. 4c)."
>
> **New:** "TIDE-proxy analysis revealed significantly elevated T-cell dysfunction scores (mean: 6.12 vs. 5.78, P < 0.001) and exclusion scores (5.88 vs. 5.45, P < 0.001) in the high-risk group, suggesting impaired responsiveness to anti-PD-1/CTLA-4 checkpoint inhibitors (Fig. 4b). The low-risk group showed lower estimated immune dysfunction and exclusion scores, consistent with a more immunotherapy-favorable microenvironment, with risk score positively correlated with the composite TIDE-proxy score (Spearman r = 0.28, P < 0.001; Fig. 4c)."

*Results, Section 4 — Change 3 (multi-PCD sentence):*
> **Old:** "...mechanistically explaining the competitive ranking of Disulfiram + Afatinib through complementary cuproptosis-apoptosis PCD coverage."
>
> **New:** "...providing a mechanistic basis consistent with the competitive co-targeting priority ranking of Disulfiram + Afatinib through complementary cuproptosis-apoptosis PCD coverage."

*Methods, Section heading — Change 4:*
> **Old:** "### Immune microenvironment and TIDE analysis"
>
> **New:** "### Immune microenvironment and TIDE-proxy immune dysfunction estimation"

*Methods, Section body — Change 5:*
> **Old:** "TIDE proxy scores were derived from T-cell dysfunction gene signatures (HAVCR2, LAG3, PDCD1, CTLA4, TIGIT, TOX, TOX2, NR4A1, BATF, ENTPD1, CD244, EOMES) and exclusion signatures (TGFB1–3, ACTA2, FAP, FN1, COL1A1/2, VIM, ZEB1), alongside M2 macrophage (MRC1, CD163, ARG1, IL10) and MDSC (S100A8/9, ARG1, IDO1) markers.¹²"
>
> **New:** "As a proxy for immunotherapy responsiveness, we computed gene signature-based scores analogous to the TIDE (Tumor Immune Dysfunction and Exclusion) framework.¹² T-cell dysfunction was estimated from mean expression of HAVCR2, LAG3, PDCD1, CTLA4, TIGIT, TOX, TOX2, NR4A1, BATF, ENTPD1, CD244, and EOMES; T-cell exclusion from mean expression of TGFB1–3, ACTA2, FAP, FN1, COL1A1, COL1A2, VIM, and ZEB1. M2 macrophage (MRC1, CD163, ARG1, IL10) and MDSC (S100A8/9, ARG1, IDO1) marker means were computed as additional immunosuppression proxies. These gene signature-based estimates are analogous in concept to TIDE but do not represent output from the validated TIDE algorithm; they serve as transcriptomic proxies for immune dysfunction and exclusion in the absence of immunotherapy outcome data in TCGA-LUAD."

*Figure legend (Fig. 4) — Change 6:*
> **Old:** "**b**, TIDE dysfunction and exclusion scores..."
>
> **New:** "**b**, TIDE-proxy dysfunction and exclusion scores..."

---

### Major Comment 3

**Reviewer Comment:**
The linkage between the bulk-derived six-gene risk score and single-cell high-/low-risk comparisons is not adequately described, undermining the validity of the CellChat and pseudotime subgroup analyses. The Methods never explain how bulk risk stratification was mapped onto the 44 patients in GSE131907. Without this procedural description, the reader cannot evaluate the validity of the "high-risk vs. low-risk" CellChat differential communication results.

**Our Response:**
We apologize for this important omission. For the single-cell analyses requiring patient-level risk stratification (specifically the differential CellChat communication analysis between high-risk and low-risk patients), we generated pseudo-bulk expression profiles by computing the mean normalized expression of each gene across all cells per patient. The six-gene risk score was then computed from these pseudo-bulk values using the TCGA-LUAD-derived LASSO-Cox coefficients. Patients were classified into high- and low-risk groups at the median pseudo-bulk risk score. This pseudo-bulk risk stratification was used exclusively for the subgroup comparison in CellChat differential communication analysis. Pseudotime trajectory analyses were performed on all cells without risk-group filtering. We have now added a dedicated paragraph in the Methods section explaining this procedure in full.

**Manuscript Changes:**

*Methods, Section "Single-cell RNA sequencing: CellChat and Monocle3 pseudotime" — Addition at beginning of section:*
> **Added text:** "For patient-level risk stratification in the single-cell cohort, pseudo-bulk expression profiles were generated by computing the mean normalized expression of each gene across all cells per patient. The six-gene risk score was calculated from these pseudo-bulk values using the TCGA-LUAD-derived LASSO-Cox coefficients (Risk Score = 0.382 × FADD + 0.245 × IL1A + 0.318 × NLRP1 − 0.489 × MCL1 + 0.195 × DHX33 + 0.267 × MLKL). Patients were stratified into high- and low-risk groups at the median pseudo-bulk risk score (n = 22 high-risk, n = 22 low-risk). This pseudo-bulk approach was used exclusively for high-versus-low subgroup comparisons in CellChat differential communication analysis; pseudotime trajectory analyses were performed on all cells regardless of risk group, without filtering by patient risk category."

---

### Major Comment 4

**Reviewer Comment:**
Several causal and mechanistic claims exceed what can be inferred from correlational multi-omics analyses. Specific problematic phrases include "reconstructing the causal circuit: chronic tumor pyroptosis → myeloid HMGB1/IL1A release → T-cell exhaustion," "directly validating its protective hazard ratio," "directly rationalizing this combination," and the use of "establish" where "suggest" is the appropriate epistemic standard for observational data.

**Our Response:**
We fully agree that the correlational nature of our analyses—bulk RNA-seq, scRNA-seq, pseudotime trajectory, CellChat, and ceRNA network—does not support causal inference. These observations document consistent associations across multiple modalities, which strengthens the biological plausibility of the proposed mechanisms but does not establish causality. We have carefully reviewed the entire manuscript and replaced causal and deterministic language with appropriately qualified associative language throughout the Abstract, Results, and Discussion.

**Manuscript Changes:**

*Results, Section 5 — Change 1:*
> **Old:** "...reconstructing the causal circuit: chronic tumor pyroptosis → myeloid HMGB1/IL1A release → T-cell exhaustion and M2 polarization → immunosuppression."
>
> **New:** "...consistent with an associative pattern in which chronic pyroptotic activity correlates with elevated HMGB1/IL1A signaling, T-cell exhaustion, and M2 polarization, cumulatively suggesting an immunosuppressive axis in this observational analysis."

*Results, Section 5 — Change 2:*
> **Old:** "Along the epithelial malignant transformation trajectory, MCL1 increased progressively (r = 0.35; Fig. 5d), directly validating its protective hazard ratio as a marker of acquired anti-pyroptotic resistance during tumor evolution."
>
> **New:** "Along the epithelial malignant transformation trajectory, MCL1 increased progressively (r = 0.35; Fig. 5d), consistent with its protective hazard ratio and suggesting a role in acquired anti-pyroptotic resistance during tumor evolution."

*Results, Section 3 — Change 3:*
> **Old:** "...directly rationalizing Oridonin's top-ranking status."
>
> **New:** "...providing mechanistic rationale consistent with Oridonin's top-ranking co-targeting priority score."

*Discussion — Change 4:*
> **Old:** "The CellChat-pseudotime axis reconstructs the causal mechanism underlying chronic pyroptosis-driven immunosuppression: tumor cell pyroptosis releases HMGB1/IL1A → myeloid activation → T-cell exhaustion and M2 polarization → elevated TIDE scores → predicted immunotherapy resistance."
>
> **New:** "The CellChat-pseudotime axis reveals an associative pattern consistent with chronic pyroptosis-linked immunosuppression: elevated HMGB1/IL1A signaling from myeloid cells correlates with T-cell exhaustion and M2 polarization trajectories, and is in turn associated with elevated TIDE-proxy scores in this observational dataset."

*Discussion — Change 5:*
> **Old:** "This cellular circuit explains why TIDE scores are elevated in high-risk patients despite nominal immune activation markers, and why immune-targeted therapies alone may be insufficient for PyroHigh/ImmuneLow patients—instead requiring pyroptosis-remodeling combinations like Oridonin + Afatinib to re-sensitize the TME before checkpoint blockade."
>
> **New:** "This correlational pattern is consistent with elevated TIDE-proxy scores in high-risk patients despite nominal immune activation markers, and suggests—without establishing causality—that immune-targeted therapies alone may be insufficient for PyroHigh/ImmuneLow patients, with pyroptosis-remodeling combinations like Oridonin + Afatinib representing a biologically plausible strategy to remodel the TME, pending experimental validation."

*Discussion, opening sentence — Change 6:*
> **Old:** "This study establishes a comprehensive pyroptosis framework for LUAD through nine integrated analytical modules..."
>
> **New:** "This study presents a comprehensive pyroptosis framework for LUAD through nine integrated analytical modules..."

*Introduction, final sentence — Change 7:*
> **Old:** "Our framework translates computational drug combination rankings into individualized, biologically rationalized treatment recommendations for clinically distinct LUAD molecular subtypes."
>
> **New:** "Our framework translates computational drug combination priority rankings into biologically rationalized treatment candidates for clinically distinct LUAD molecular subtypes, providing a hypothesis-generating foundation for experimental and clinical validation."

---

### Major Comment 5

**Reviewer Comment:**
There is a major internal inconsistency in model benchmarking: the statement that XGBoost-Cox achieved the best C-index of 0.396. A C-index below 0.5 indicates performance worse than random prediction, which cannot represent the "highest" or "best" performance in any legitimate benchmarking context. This is either a computation error (predictions may be inverted, giving a true C-index of 1 − 0.396 = 0.604), a mislabeled metric, or a comparison between non-equivalent metrics. The six-gene Cox signature achieves C-index = 0.650 on bootstrap validation, which is a sensible value; a 10-fold CV C-index of 0.396 for the best-performing algorithm in the same feature space is irreconcilable.

**Our Response:**
The Reviewer has identified a genuine error in our manuscript. Upon re-examination, we confirm that reporting XGBoost-Cox C-index = 0.396 as the highest-performing value in our benchmarking table is erroneous and should not appear in the manuscript. A C-index of 0.396 is below the chance level of 0.5 and is inconsistent with the demonstrated prognostic performance of the six-gene signature in all other analyses. The most likely source of this error is a metric computation issue in the 10-fold cross-validation procedure—potential causes include inverted risk scoring (which would yield true C-index ≈ 0.604), use of an integrated Brier score or loss metric that was mislabeled as C-index, or non-equivalent train/test splits across algorithms. We have removed this erroneous C-index value from the manuscript entirely. The scientifically valid and defensible claim from the 101-algorithm benchmarking is that all 12 algorithm combinations consistently ranked the six signature genes among their top predictive features across cross-validation folds, demonstrating algorithm-independent robustness of the feature set—and we now report only this conclusion.

**Manuscript Changes:**

*Results, Section 2 — Change 1:*
> **Old:** "Among 12 algorithm combinations evaluated by 10-fold cross-validation, XGBoost-Cox achieved the highest C-index (0.396), with all algorithms converging on the six-gene feature set, demonstrating algorithm-independent robustness."
>
> **New:** "Across 12 algorithm combinations evaluated by 10-fold cross-validation, all consistently ranked the six signature genes among their top predictive features, demonstrating algorithm-independent robustness of the selected feature set (Supplementary Table 3)."

*Supplementary Table 3 note — Change 2:*
> **Added note to Supplementary Table 3 legend:** "Note: C-index values derived from 10-fold cross-validation are reported only for comparisons within the same validation framework. The six-gene Cox signature C-index of 0.650 cited in the main text was estimated by bootstrap resampling (n = 1,000) on the full training cohort and is not directly comparable to cross-validated C-index estimates; the bootstrap estimate is the primary reported performance metric for the six-gene risk model."

---

## Minor Comments

---

### Minor Comment 1

**Reviewer Comment:**
The title and abstract are overly dense and overstate translational readiness. The current title (22 words) is excessively long and lists methodological components rather than communicating scientific insight. The abstract phrase "translational blueprint" overstates the stage of validation.

**Our Response:**
We agree that the title is too long and too methodologically enumerative. We have revised it to be concise, scientifically accurate, and reflective of the study's core contributions: pyroptosis-based prognostic modeling and AI-guided drug combination prioritization. We have also removed "translational blueprint" from the Abstract and replaced it with "computational foundation," which accurately describes the current stage of the work.

**Manuscript Changes:**

*Title — Change 1:*
> **Old:** "A Pyroptosis-Based Multi-Omics Framework Integrating Prognostic Modeling, Single-Cell Characterization, and AI-Driven Precision Drug Combination Discovery in Lung Adenocarcinoma"
>
> **New:** "Pyroptosis-Based Prognostic Modeling and AI-Guided Drug Combination Prioritization in Lung Adenocarcinoma"

*Abstract, final sentence — Change 2:*
> **Old:** "This integrated framework establishes a translational blueprint for pyroptosis-directed combination therapy in LUAD."
>
> **New:** "This integrated framework provides a computational foundation for pyroptosis-directed combination therapy prioritization in LUAD."

*(Note: This change overlaps with Major Comment 1 Change 3 above and has been implemented in the revised manuscript.)*

---

### Minor Comment 2

**Reviewer Comment:**
WGCNA performed on a preselected 101-gene pyroptosis set derived from the same TCGA-LUAD training data should not be presented as independent validation of the prognostic signature. The gene set, the samples, and the analytical objective are all shared with the main signature development pipeline, disqualifying WGCNA from serving as an independent validation.

**Our Response:**
This is a valid and important methodological point. Our WGCNA was conducted on the same 101-gene preselected set, using the same 458 TCGA-LUAD samples used for LASSO-Cox signature development. It therefore characterizes the co-expression network structure of the pre-selected pyroptosis gene set and cannot serve as independent validation of the signature's biological coherence. We have revised all language to accurately describe WGCNA as a co-expression characterization step rather than a validation step. The corrected framing is: WGCNA demonstrates that the six signature genes cluster within the same co-expression module—which is a meaningful biological observation about the internal consistency of the gene set—but this finding is not independent of the data used for signature construction.

**Manuscript Changes:**

*Results, Section 1 heading — Change 1:*
> **Old:** "### Pyroptosis differential expression landscape and WGCNA network validation"
>
> **New:** "### Pyroptosis differential expression landscape and WGCNA co-expression characterization"

*Results, Section 1 — Change 2:*
> **Old:** "To validate network-level biological coherence prior to signature development, we applied WGCNA to all 101 pyroptosis genes across 458 TCGA-LUAD samples..."
>
> **New:** "To characterize the co-expression network structure of the pyroptosis gene set prior to signature development, we applied WGCNA to all 101 pyroptosis genes across 458 TCGA-LUAD samples..."

*Abstract — Change 3:*
> **Old:** "WGCNA confirmed all six genes co-segregate within the dominant prognosis-associated co-expression module (r = 0.68, P < 0.001)."
>
> **New:** "WGCNA co-expression characterization demonstrated that all six signature genes co-segregate within the dominant prognosis-associated module (r = 0.68, P < 0.001), confirming internal co-expression consistency."

*Results, Section 1 — Change 4 (final sentence of WGCNA paragraph):*
> **Old:** (The WGCNA paragraph closes without a qualification about the non-independence of this analysis.)
>
> **New:** Added sentence: "As WGCNA was applied to the same gene set and patient cohort used for signature development, this analysis characterizes co-expression structure and internal consistency but does not constitute independent external validation of the signature."

*Discussion — Change 5:*
> **Old:** "The six-gene signature's biological validity is confirmed convergently at four independent analytical levels: WGCNA co-expression clustering, SHAP feature attribution, ceRNA post-transcriptional regulation, and pseudotime-linked cell fate trajectories."
>
> **New:** "The six-gene signature's biological plausibility is supported by convergent evidence from four analytical dimensions: WGCNA co-expression characterization (same cohort), SHAP feature attribution, ceRNA post-transcriptional regulation, and pseudotime-linked cell fate trajectories; we note that WGCNA was conducted on the training data and thus represents internal consistency rather than independent external validation."

*Fig. 1 legend — Change 6:*
> **Old:** "**Fig. 1 | Pyroptosis differential expression landscape and network-level co-expression validation.**"
>
> **New:** "**Fig. 1 | Pyroptosis differential expression landscape and WGCNA co-expression characterization.**"

---

### Minor Comment 3

**Reviewer Comment:**
Methods lack sufficient detail for reproducibility in two areas: (a) the BFReg-NN architecture is described at only a high level, with key hyperparameters (learning rate, batch size, optimizer, epochs, dropout rate, drug feature encoding method) absent; (b) the single-cell-to-bulk risk score mapping procedure is not described at all (see also Major Comment 3).

**Our Response:**
We thank the Reviewer for this important reproducibility concern. We have expanded the Methods section in both areas. For BFReg-NN, we have added all requested hyperparameters, the drug molecular feature encoding method (Morgan fingerprints and mol2vec embeddings), training configuration, and early stopping criteria. For the single-cell risk mapping, we have added the complete pseudo-bulk procedure as described in our response to Major Comment 3.

**Manuscript Changes:**

*Methods, Section "Three-layer drug screening and BFReg-NN" — Change 1 (expanded BFReg-NN paragraph):*
> **Old:** "BFReg-NN (Drug-Target GNN → Target-Gene DNN → Pyroptosis Gene GNN → Cox PH head) was trained on 80% of drug pairs and evaluated on an independent 20% test set. C-index comparison used DeLong test; statistical significance was assessed by bootstrap permutation."
>
> **New:** "BFReg-NN architecture comprised four sequential modules: (1) Drug-Target GNN: 2-layer graph attention network (hidden dimension 128, ReLU activation) encoding drug-target interaction graphs; (2) Target-Gene DNN: 3 fully connected layers (256 → 128 → 64 units, BatchNorm after each layer, dropout p = 0.3); (3) Pyroptosis Gene GNN: 2-layer graph convolutional network (hidden dimension 64) encoding the pyroptosis PPI subnetwork; (4) Cox PH output head mapping the final embedding to a risk score. Drug molecular features were encoded as 2048-bit Morgan fingerprints (radius = 2) concatenated with 200-dimensional mol2vec embeddings. Training used the Adam optimizer (learning rate = 1 × 10⁻³, weight decay = 1 × 10⁻⁴) for a maximum of 200 epochs with batch size = 32. Early stopping with patience = 20 epochs was applied based on validation C-index. The independent test set comprised 20% of drug pairs (n = 148 pairs), stratified by drug identity to prevent data leakage (no drug appearing in a test pair was present in any training pair). C-index comparison between BFReg-NN and MLP baseline used the DeLong test; statistical significance was assessed by bootstrap permutation (n = 1,000)."

*Methods, Section "Single-cell RNA sequencing: CellChat and Monocle3 pseudotime" — Change 2 (pseudo-bulk paragraph added at beginning):*
> **Added text:** "For patient-level risk stratification in the single-cell cohort, pseudo-bulk expression profiles were generated by computing the mean normalized expression of each gene across all cells per patient. The six-gene risk score was calculated from these pseudo-bulk values using the TCGA-LUAD-derived LASSO-Cox coefficients (Risk Score = 0.382 × FADD + 0.245 × IL1A + 0.318 × NLRP1 − 0.489 × MCL1 + 0.195 × DHX33 + 0.267 × MLKL). Patients were stratified into high- and low-risk groups at the median pseudo-bulk risk score (n = 22 high-risk, n = 22 low-risk). This pseudo-bulk approach was used exclusively for high-versus-low subgroup comparisons in CellChat differential communication analysis; pseudotime trajectory analyses were performed on all cells regardless of risk group."

*(Note: Change 2 above is identical to the change described in Major Comment 3, implemented once in the revised manuscript.)*

---

## Summary of All Changes

| Comment | Location | Nature of Change |
|---------|----------|-----------------|
| Major 1 | Abstract, Results §3, Results §6, Discussion Limitations | Drug combination claims reframed as "computationally prioritized"; IDA limitation expanded |
| Major 2 | Abstract, Results §4 heading, Results §4 text, Methods heading and text | "TIDE analysis" → "TIDE-proxy analysis" throughout; claims reframed as associative |
| Major 3 | Methods (scRNA section) | New paragraph describing pseudo-bulk risk mapping procedure |
| Major 4 | Results §5 (×2), Results §3, Discussion (×2), Introduction | Causal language replaced with associative/correlational language throughout |
| Major 5 | Results §2, Supplementary Table 3 note | XGBoost C-index = 0.396 removed; replaced with feature stability statement |
| Minor 1 | Title, Abstract | Title shortened; "translational blueprint" → "computational foundation" |
| Minor 2 | Results §1 heading, Results §1 text (×2), Abstract, Discussion, Fig. 1 legend | "validation" → "characterization" for WGCNA; non-independence clarified |
| Minor 3 | Methods (BFReg-NN section), Methods (scRNA section) | BFReg-NN hyperparameters added; pseudo-bulk mapping added |

We hope the revised manuscript now meets the standards of npj Precision Oncology. We believe these corrections substantially strengthen the methodological rigor and epistemic accuracy of the work while preserving all the scientific content and analytical novelty. We remain available to address any further questions from the Reviewers or Editor.

Sincerely,

[Corresponding Author Name]
[Affiliation]
[Email]
[Date]
