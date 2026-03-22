"""
Generate publication-quality research pipeline flow diagram
LUAD Pyroptosis + AI Drug Prediction study - Nature Communications style
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import warnings
warnings.filterwarnings('ignore')

# Color palette (colorblind-safe)
C = {
    'data':      '#2E6DB4',
    'pyro':      '#2E8B57',
    'deg':       '#D4652A',
    'enrich':    '#6B4A9B',
    'surv':      '#B03030',
    'valid':     '#1F8A5A',
    'immune':    '#1A8080',
    'drug':      '#1A4070',
    'ai':        '#5C2D8A',
    'combo':     '#9A7A00',
    'extra':     '#4A5568',
    'arrow':     '#2D3748',
}

def add_box(ax, cx, cy, w, h, lines, color, fs=8.3):
    box = FancyBboxPatch((cx-w/2, cy-h/2), w, h,
                         boxstyle="round,pad=0.01,rounding_size=0.01",
                         linewidth=1.0, edgecolor='white',
                         facecolor=color, alpha=0.90, zorder=3)
    ax.add_patch(box)
    ax.text(cx, cy, '\n'.join(lines), ha='center', va='center',
            fontsize=fs, color='white', zorder=4, linespacing=1.45,
            fontfamily='DejaVu Sans')

def add_arrow(ax, cx, y1, y2):
    ax.annotate('', xy=(cx, y2+0.004), xytext=(cx, y1-0.004),
                arrowprops=dict(arrowstyle='->', color=C['arrow'],
                                lw=2.0, mutation_scale=14), zorder=5)

fig = plt.figure(figsize=(16, 23), facecolor='white')
ax  = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
ax.set_facecolor('#F8F9FA')

# Title
ax.text(0.5, 0.975,
        'Research Pipeline: LUAD Pyroptosis + AI Drug Combination Prediction',
        ha='center', va='center', fontsize=14, fontweight='bold',
        color='#1C2833', zorder=6)
ax.text(0.5, 0.963,
        'Replication of Nature Communications (2024) TNBC Methodology Applied to Lung Adenocarcinoma',
        ha='center', va='center', fontsize=9.5, color='#555555',
        style='italic', zorder=6)
ax.plot([0.04, 0.96], [0.956, 0.956], color='#CCCCCC', lw=1, zorder=5)

# Y positions (top to bottom)
cx   = 0.50
bw   = 0.74

y = [0.920, 0.856, 0.792, 0.728, 0.658, 0.588, 0.518, 0.443, 0.367, 0.291, 0.193]
h = [0.048, 0.048, 0.048, 0.048, 0.060, 0.048, 0.048, 0.060, 0.060, 0.060, 0.074]

sections = [
    (C['data'],  [
        '[1]  DATA ACQUISITION  |  TCGA-LUAD',
        '542 tumor + 59 normal samples  |  458 patients with overall survival data',
        'RNA-seq raw counts  -->  DESeq2 VST normalization  -->  TPM expression matrix']),
    (C['pyro'],  [
        '[2]  PYROPTOSIS GENE SET CONSTRUCTION',
        '7 databases (KEGG, Reactome, GO, MSigDB, GeneCards, UniProt, CancerSEA) + 6 literature sources',
        '-->  101 pyroptosis genes  |  14 functional categories (inflammasome, gasdermin, caspase, cytokine)']),
    (C['deg'],   [
        '[3]  DIFFERENTIAL EXPRESSION ANALYSIS  |  DESeq2',
        'Pyroptosis DEGs: 34 up-regulated  |  40 down-regulated  ( |log2FC| > 1.5,  FDR < 0.05 )',
        'Volcano plot  |  Heatmap hierarchical clustering']),
    (C['enrich'],[
        '[4]  FUNCTIONAL ENRICHMENT  |  3-Layer Anti-Circular Approach',
        'GO: 1,456 significant terms  |  KEGG: 102 pathways  |  GSEA: ranked gene list',
        'Layer 1: pyroptosis DEGs  |  Layer 2: genome-wide DEGs  |  Layer 3: GSEA NES']),
    (C['surv'],  [
        '[5]  PROGNOSTIC SIGNATURE CONSTRUCTION  |  Cox Regression',
        'Univariate Cox  -->  18 significant genes (P < 0.05)  -->  Multivariate StepAIC selection',
        '6-Gene Signature:  FADD  |  IL1A  |  NLRP1  |  MCL1  |  DHX33  |  MLKL',
        'Bootstrap C-index = 0.650  [95% CI: 0.612-0.702]   |   LASSO validation C-index = 0.653',
        '1-yr AUC = 0.701   |   3-yr AUC = 0.669   |   5-yr AUC = 0.642']),
    (C['valid'], [
        '[6]  EXTERNAL VALIDATION  |  GEO Multi-Cohort + Cross-Platform Normalization',
        'GSE72094 (N=398): C-index=0.622, P=0.003  [PASS]     GSE31210 (N=226): C-index=0.602, P=0.032  [PASS]',
        'Rank-based normalization applied  |  GSE68465 / GSE50081: insufficient gene overlap  [FAIL]']),
    (C['immune'],[
        '[7]  TUMOR IMMUNE MICROENVIRONMENT  |  ssGSEA + ESTIMATE',
        '28 immune cell types  |  ESTIMATE ImmuneScore  |  Immunophenoscore (IPS)',
        '16/28 cell types significant  |  IL1A ~ Macrophage r=0.41  |  NLRP1 ~ T-cell r=0.50']),
    (C['drug'],  [
        '[8]  THREE-LAYER DRUG SCREENING FUNNEL',
        'Layer 1:  CTD chemical-gene interactions  -->  2,141 candidate drugs',
        'Layer 2:  NCI-60 drug sensitivity correlation (P < 0.05)  -->  6 significant drugs',
        'Layer 3:  SwissTargetPrediction + STRING PPI distance <= 2  -->  44 drugs',
        'Final intersection: 6 drugs pass ALL 3 layers  |  Oridonin  ranked  #1']),
    (C['ai'],    [
        '[9]  BFReg-NN  |  Biology-Informed Graph Neural Network',
        'Drug-Target GNN  -->  Target-Gene DNN  -->  Pyroptosis Gene GNN  -->  Cox PH survival head',
        'VAE pre-training  |  GraphSAGE  |  Efron loss  |  Stratified 5-fold CV  |  20% held-out test',
        '741 drug pairs evaluated',
        'Independent test C-index = 0.647  [95% CI: 0.554-0.735]   vs. MLP  P = 0.031  [PASS]']),
    (C['combo'], [
        '[10]  TOP-RANKED DRUG COMBINATIONS',
        'Rank #1:  Oridonin + Afatinib        C-index=0.657  |  NLRP3 direct target + FDA-approved LUAD',
        'Rank #2:  Osimertinib + Oridonin     C-index=0.656  |  3rd-gen EGFR-TKI + pyroptosis inducer',
        'Rank #3:  Disulfiram + Afatinib       C-index=0.656  |  Pyroptosis inducer + EGFR inhibitor',
        'Oridonin: #1 in drug funnel  AND  #1 in AI model  -->  High concordance']),
    (C['extra'], [
        '[11]  PUBLICATION-STRENGTHENING ANALYSES',
        'Consensus Clustering:  K=3 subtypes (C1=162, C2=186, C3=110)  |  ImmuneScore P=3.45e-51',
        'Nomogram:               C-index=0.703 [0.652-0.760]  |  DCA net benefit  |  Calibration curve',
        'Drug Sensitivity:        11/15 drugs significant (oncoPredict)  |  Low-risk: Osimertinib',
        'Mutation Landscape:   NLRP1 3.29%  |  MCL1 amp 72.8%  |  TMB high-risk > low-risk (P=0.021)',
        'Single-cell Validation: MCPcounter deconvolution + HPA protein atlas  |  6/6 genes confirmed']),
]

# Draw boxes and arrows
for i, (col, lines) in enumerate(sections):
    add_box(ax, cx, y[i], bw, h[i], lines, col)
    if i < len(sections) - 1:
        add_arrow(ax, cx, y[i] - h[i]/2, y[i+1] + h[i+1]/2)

# Left margin phase badges
badges = [
    (y[0],  'Phase 1\nData',      C['data']),
    (y[1],  'Phase 1\nGenes',     C['pyro']),
    (y[2],  'Phase 1\nDEG',       C['deg']),
    (y[3],  'Phase 1\nEnrich',    C['enrich']),
    (y[4],  'Phase 2\nSurvival',  C['surv']),
    (y[5],  'Phase 2\nValidate',  C['valid']),
    (y[6],  'Phase 2\nImmune',    C['immune']),
    (y[7],  'Phase 3\nDrugs',     C['drug']),
    (y[8],  'Phase 3\nAI Model',  C['ai']),
    (y[9],  'Phase 3\nCombos',    C['combo']),
    (y[10], 'Phase 4\nExtras',    C['extra']),
]
for yb, lab, col in badges:
    ax.text(0.033, yb, lab, ha='center', va='center', fontsize=6.8,
            color=col, fontweight='bold',
            bbox=dict(boxstyle='round,pad=0.18', facecolor=col,
                      alpha=0.13, edgecolor=col, lw=0.7), zorder=6)

# Right side stat badges
stat_badges = [
    (0.947, y[4],  'C-index\n0.650',     C['surv']),
    (0.947, y[5],  '2/4 GEO\nvalidated', C['valid']),
    (0.947, y[7],  '6 drugs\nall 3 layers', C['drug']),
    (0.947, y[8],  'C-index\n0.647',     C['ai']),
    (0.947, y[9],  'Oridonin\n+Afatinib', C['combo']),
    (0.947, y[10], 'Nomogram\n0.703',    C['extra']),
]
for xs, ys, txt, col in stat_badges:
    ax.text(xs, ys, txt, ha='center', va='center', fontsize=7.5,
            color='white', fontweight='bold',
            bbox=dict(boxstyle='round,pad=0.22', facecolor=col,
                      alpha=0.88, edgecolor='white', lw=0.8), zorder=6)

# Bottom summary
sep_y = 0.082
ax.plot([0.04, 0.96], [sep_y, sep_y], color='#CCCCCC', lw=0.8, zorder=5)
ax.text(0.5, sep_y - 0.01, 'Key Results Summary', ha='center', va='center',
        fontsize=9, fontweight='bold', color='#2C3E50', zorder=6)

summary = [
    ('101\nPyroptosis Genes',   C['pyro']),
    ('6-Gene\nSignature\nC-index 0.650', C['surv']),
    ('3-Layer Funnel\n6 Drugs\nPassed', C['drug']),
    ('741 Drug Pairs\nBFReg-NN\nC-index 0.647', C['ai']),
    ('Nomogram\nC-index 0.703\n+K=3 Subtypes', C['extra']),
]
xs0, sp = 0.11, 0.195
for i, (txt, col) in enumerate(summary):
    ax.text(xs0 + i*sp, sep_y - 0.034, txt,
            ha='center', va='center', fontsize=7.8,
            color='white', fontweight='bold',
            bbox=dict(boxstyle='round,pad=0.28', facecolor=col,
                      alpha=0.88, edgecolor='white', lw=0.8), zorder=6)

ax.text(0.5, 0.010,
        'LUAD Pyroptosis + AI Drug Prediction  |  '
        'Replicated from Nature Communications (2024) TNBC Methodology  |  '
        'TCGA + 4 GEO Validation Cohorts',
        ha='center', va='center', fontsize=7.5, color='#888888',
        style='italic', zorder=6)

# Save
out = ("/Volumes/shenyongshi/\u751f\u4fe1\u5206\u6790\u65b9\u6cd5\u5f52\u7eb3/"
       "\u5355\u7ec6\u80de+ AI\u836f\u7269 \u547d\u8fd0\u63a8\u65ad/"
       "LUAD_Pyroptosis_DrugDiscovery/15_figures/Fig1_research_pipeline.png")
fig.savefig(out, dpi=300, bbox_inches='tight', facecolor='white', pad_inches=0.12)
plt.close(fig)
print(f"Saved: {out}")
