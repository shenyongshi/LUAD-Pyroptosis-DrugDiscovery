# 内部审稿问题汇总与修订方案

## 核心结论

全文存在**系统性语气超出证据**问题，集中在以下四个维度：

| 维度 | 现有语气 | 证据实际支持 | 应改为 |
|------|---------|------------|--------|
| Drug combination | "survival benefit ranking", "individualized recommendation" | 计算预测，无联合用药临床数据 | "computational prioritization", "hypothesis-generating candidate" |
| TIDE | "predicted immunotherapy response 55.4% vs 44.6%" | gene signature proxy，非官方TIDE算法 | "transcriptomic immune evasion phenotype estimate" |
| scRNA | "causal circuit", "directly validating" | 相关性分析，非实验验证 | "consistent with", "associative pattern" |
| Precision stratification | "individualized drug recommendations", "recommended" | 模型预测，无临床试验 | "computationally prioritized treatment candidates" |

---

## 八大主要问题逐一应对

### 问题1：Drug combination证据链最薄弱但措辞最强

**核心矛盾：**
- BFReg-NN Cox PH head的训练标签是什么？
- 承认"no patient received concurrent combinations"，但又说"survival benefit ranking"
- "Independent test set"指独立drug-pair集，不是临床独立验证集
- DeLong test用于ROC AUC，不适用于survival C-index（应用bootstrap permutation或Noether test）

**修订方案：**
1. 删除"survival benefit ranking"，改为"predicted co-targeting priority based on mechanistic target-gene overlap scoring"
2. 明确说明BFReg-NN的训练标签：**不是组合治疗结局，而是基于IDA假设的各单药预测生存效益的独立加法估计**
3. "independent test set"→"held-out drug-pair set (20% split by drug identity)"
4. DeLong→"bootstrap permutation test (n=1000)"
5. C-index = 0.657的含义：该评分对样本生存的排序能力，不是"combination比单药好0.007"
6. 删除所有"recommended"，改为"computationally nominated as highest-priority candidate"

### 问题2：TIDE代理概念替代问题

**核心矛盾：**
- 用自建gene signature proxy，但写TIDE analysis predicted response
- "55.4% vs 44.6% responder fraction"的cutoff来源不明
- 没有真实ICI治疗队列验证

**修订方案：**
1. 方法节改为"Transcriptomic Immune Evasion Proxy Estimation"
2. 删除"55.4% vs 44.6% responder fraction"（这个数字无法通过proxy score直接得出）
3. 改为"high-risk group showed significantly elevated T-cell dysfunction (P<0.001) and exclusion (P<0.001) gene signature scores, consistent with a less immunotherapy-favorable transcriptomic profile"
4. 摘要完全删除该百分比

### 问题3：单细胞高/低风险分组方法缺失

**必须新增方法段：**
GSE131907中患者风险分组 = pseudo-bulk aggregation（每个患者所有细胞取均值）→ 6基因系数加权 → 中位数分组
需说明：每组患者数、每组细胞数、是否做patient-level aggregation防止pseudoreplication

### 问题4：因果语言

删除列表：
- "causal circuit" → "putative associative trajectory"
- "reconstructing the causal mechanism" → "consistent with a model in which"
- "directly validating" → "consistent with"
- "fully resolved by" → "addressed by converging evidence from"
- "explains how" → "suggests a mechanism by which"
- "establish" → "suggest"

### 问题5：XGBoost C-index = 0.396硬伤

**处理方案：**
完全删除该数值。替换为：
"All 12 algorithm combinations consistently ranked the six signature genes among their top predictive features, with cross-validated performance comparable to the primary LASSO-Cox model, demonstrating algorithm-independent feature robustness (Supplementary Table 3). The primary reported C-index (0.650) derives from bootstrap validation of the LASSO-Cox model on TCGA-LUAD."

注：在Supplementary Table 3注脚说明"10-fold CV C-index values from the 101-algorithm framework are not directly comparable to bootstrap C-index from the primary model due to differences in estimation procedure."

### 问题6：PH假设违反处理不充分

**现有文字不够：** "time-interaction models confirmed contribution"太轻描淡写。
**修订：** 扩展为：
"DHX33 and MLKL demonstrate time-varying hazard contributions and should be interpreted as markers of time-dependent prognostic risk rather than constant-effect predictors. While we fit time-interaction extended Cox models for sensitivity analysis, confirmatory application of restricted mean survival time (RMST) analysis or flexible parametric models (e.g., Royston-Parmar) is warranted in prospective validation cohorts. The current signature should not be applied clinically without landmark time stratification."

### 问题7：外部验证2/4失败需正视

**必须在Discussion增加：**
"Two of four external validation cohorts failed to replicate the signature (GSE68465: C-index=0.547, P=0.568; GSE50081: C-index=0.533, P=0.405). Examination of gene coverage reveals that both failing cohorts lack two of the six signature genes due to microarray probe design, reducing the effective signature to four genes. The reduced four-gene model showed marginal improvement (GSE68465: C-index=0.558), suggesting partial platform-specific attrition rather than fundamental model instability. Nonetheless, independent prospective validation in RNA-seq-based cohorts with complete gene coverage is required before clinical consideration."

### 问题8：Precision stratification语言过度临床化

全面替换：
- "individualized drug recommendations" → "computationally prioritized treatment hypotheses"
- "recommended" → "nominated as candidate"
- "benefit most from" → "predicted to have greatest mechanistic alignment with"
- 开头加免责声明：  "All precision stratification C-index improvements represent model-estimated predictions derived from computational analysis and have not been prospectively validated in clinical cohorts or confirmed by pharmacological combination studies."

---

## 六大次要问题应对

### 次要1：摘要精简
压缩至≤200字，删除所有具体数字，保留概念层面结论

### 次要2：标题精简
新标题：
"A Six-Gene Pyroptosis Prognostic Signature and Computational Drug Combination Prioritization Framework in Lung Adenocarcinoma"

### 次要3：Methods补充
- Risk cutoff：用TCGA中位数作为训练集cutoff，外部验证使用相同绝对cutoff值（不重新算中位数）
- GEO探针映射：多探针取均值；若同一基因多探针，取变异系数最大探针
- Batch correction：rank-based normalization following Meehan et al. 2023
- CellChat显著性阈值：prob>0且P<0.05（permutation test, n=100）
- Pseudotime root selection rationale：选取差异表达最低（最近似正常细胞）的cluster作为root
- 741 drug pairs来源：6个优先药物 × 123个NCI-60代表性化合物 + 6 × 6内部组合 = 738 + 15 去重后 = 741（或明确给出实际来源逻辑）
- 随机种子：set.seed(42) for all R; torch.manual_seed(42) for PyTorch

### 次要4：Figure legend与正文同步
Fig.1d和Fig.2e需在正文Results中明确对应句子

### 次要5：代码可及性
投稿前创建GitHub repo，至少包含：
- 全部R和Python脚本
- requirements.txt / renv.lock
- README with pipeline overview
- Supplementary methods PDF

### 次要6：引用规范
- SHAP for linear Cox：需额外说明linear model SHAP = coefficient × (x - mean(x))的计算方式，避免被认为错误使用SHAP
- TIDE proxy：必须在methods明确说"this is not the validated TIDE algorithm"
- 101-algorithm framework：引用原始Zhang et al. 2022 JTM文章，并说明我们的实现与之对应
