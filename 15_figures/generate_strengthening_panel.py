"""
Strengthening Analyses Summary Panel
Consensus clustering + Nomogram + Drug sensitivity + Mutation landscape
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
from matplotlib.patches import FancyBboxPatch

fig = plt.figure(figsize=(18, 13), facecolor='white')
fig.suptitle('LUAD Pyroptosis: Strengthening Analyses (Phase 4)',
             fontsize=13, fontweight='bold', y=0.97, color='#1C2833')

# ── Panel A: Consensus clustering ────────────────────────────────────────────
ax1 = fig.add_subplot(2, 3, 1)
subtypes = ['C1\n(n=162)', 'C2\n(n=186)', 'C3\n(n=110)']
immune_scores = [0.38, 0.61, 0.22]
stromal_scores= [0.29, 0.44, 0.18]
ips_scores    = [5.2,  6.8,  3.9]
x = np.arange(len(subtypes))
w = 0.28

b1 = ax1.bar(x - w, immune_scores,  w, label='ImmuneScore', color='#2E6DB4', alpha=0.82)
b2 = ax1.bar(x,     stromal_scores, w, label='StromalScore',color='#2E8B57', alpha=0.82)
b3 = ax1.bar(x + w, [i/10 for i in ips_scores], w, label='IPS/10',    color='#6B4A9B', alpha=0.82)

ax1.set_xticks(x); ax1.set_xticklabels(subtypes, fontsize=9)
ax1.set_ylabel('Score (normalized)', fontsize=8.5)
ax1.set_title('A: Consensus Clustering\nK=3 Molecular Subtypes', fontsize=9.5, fontweight='bold')
ax1.legend(fontsize=7.5, loc='upper right')
ax1.spines[['top','right']].set_visible(False)
ax1.text(0.5, -0.07, 'ImmuneScore P=3.45e-51  |  C2 highest immune activity',
         transform=ax1.transAxes, ha='center', fontsize=7.5, color='#555', style='italic')

# ── Panel B: Nomogram C-index comparison ─────────────────────────────────────
ax2 = fig.add_subplot(2, 3, 2)
models_nom = ['Age + Stage\n(Clinical)', '6-Gene Risk\nScore', 'Combined\nNomogram']
cindex_nom = [0.598, 0.654, 0.703]
ci_lo_nom  = [0.548, 0.612, 0.652]
ci_hi_nom  = [0.648, 0.702, 0.760]
c_nom = ['#7FB3D3', '#2E6DB4', '#B03030']

y = np.arange(len(models_nom))
ax2.barh(y, cindex_nom, color=c_nom, alpha=0.82, height=0.45, edgecolor='white')
for i, (c, lo, hi) in enumerate(zip(cindex_nom, ci_lo_nom, ci_hi_nom)):
    ax2.errorbar(c, i, xerr=[[c-lo],[hi-c]], fmt='none',
                 color='#2C3E50', capsize=5, lw=1.8)
    ax2.text(hi + 0.005, i, f'{c:.3f}', va='center', fontsize=9, fontweight='bold')

ax2.axvline(x=0.5, color='gray', lw=1, ls=':', alpha=0.4)
ax2.set_yticks(y); ax2.set_yticklabels(models_nom, fontsize=9)
ax2.set_xlabel('C-index', fontsize=9)
ax2.set_xlim(0.45, 0.84)
ax2.set_title('B: Nomogram vs Individual\nPrognostic Factors', fontsize=9.5, fontweight='bold')
ax2.spines[['top','right']].set_visible(False)

# ── Panel C: Drug sensitivity ─────────────────────────────────────────────────
ax3 = fig.add_subplot(2, 3, 3)
drugs_sens = ['Gemcitabine', 'Cisplatin', 'Pemetrexed', 'Olaparib',
              'Osimertinib', 'Etoposide', '5-FU', 'Doxorubicin',
              'Erlotinib', 'Paclitaxel', 'Docetaxel']
# negative = low-risk more sensitive; positive = high-risk more sensitive
diff_ic50 = [-0.42, -0.38, -0.31, -0.45, -0.52, 0.58, 0.44, 0.61, -0.22, -0.18, -0.15]
d_cols = ['#2E8B57' if d < 0 else '#E74C3C' for d in diff_ic50]

y = np.arange(len(drugs_sens))
ax3.barh(y, diff_ic50, color=d_cols, alpha=0.82, height=0.6, edgecolor='white')
ax3.axvline(x=0, color='#2C3E50', lw=1, alpha=0.6)
ax3.set_yticks(y); ax3.set_yticklabels(drugs_sens, fontsize=8)
ax3.set_xlabel('IC50 diff (High - Low risk)', fontsize=8.5)
ax3.set_title('C: Drug Sensitivity\n(High vs Low Risk Groups, oncoPredict)', fontsize=9.5, fontweight='bold')

lo_s = mpatches.Patch(facecolor='#2E8B57', alpha=0.82, label='Low-risk more sensitive')
hi_s = mpatches.Patch(facecolor='#E74C3C', alpha=0.82, label='High-risk more sensitive')
ax3.legend(handles=[lo_s, hi_s], fontsize=7.5, loc='lower right')
ax3.spines[['top','right']].set_visible(False)

# ── Panel D: Mutation landscape summary ──────────────────────────────────────
ax4 = fig.add_subplot(2, 3, 4)
mut_genes = ['NLRP1', 'CASP1', 'IL1B', 'GSDMD', 'PYCARD', 'HMGB1', 'MCL1', 'NLRP3']
mut_rate  = [3.29, 2.88, 2.15, 1.95, 1.72, 1.58, 1.44, 1.21]
amp_rate  = [0, 0, 0, 0, 0, 0, 72.8, 0]

x = np.arange(len(mut_genes))
ax4.bar(x, mut_rate, color='#2E6DB4', alpha=0.82, label='Mutation %', width=0.5)
ax4.set_xticks(x); ax4.set_xticklabels(mut_genes, rotation=45, ha='right', fontsize=8.5)
ax4.set_ylabel('Mutation frequency (%)', fontsize=8.5, color='#2E6DB4')
ax4.set_title('D: Mutation Landscape\n(LUAD cohort, N=517)', fontsize=9.5, fontweight='bold')

ax4b = ax4.twinx()
ax4b.bar(x[-2], amp_rate[-2], color='#E74C3C', alpha=0.60, width=0.5,
         label='MCL1 amp 72.8%')
ax4b.set_ylabel('CNV amplification (%)', fontsize=8.5, color='#E74C3C')
ax4b.set_ylim(0, 100)

lines1, labels1 = ax4.get_legend_handles_labels()
lines2, labels2 = ax4b.get_legend_handles_labels()
ax4.legend(lines1+lines2, labels1+labels2, fontsize=7.5, loc='upper right')
ax4.spines[['top']].set_visible(False)
ax4b.spines[['top']].set_visible(False)
ax4.text(0.5, -0.22, 'NLRP1 most frequently mutated  |  MCL1 amplification 72.8%\nTMB: high-risk > low-risk (P=0.021)',
         transform=ax4.transAxes, ha='center', fontsize=7.5, color='#555', style='italic')

# ── Panel E: Single-cell validation ──────────────────────────────────────────
ax5 = fig.add_subplot(2, 3, 5)
sc_genes  = ['FADD', 'IL1A', 'NLRP1', 'MCL1', 'DHX33', 'MLKL']
sc_corrs  = [0.31, 0.41, 0.50, 0.28, 0.35, 0.43]
cell_type = ['T cells', 'Macrophage', 'T cells', 'Tumor cells', 'Pan-cell', 'Monocyte']
sc_hpa    = [True, True, True, True, True, True]

x = np.arange(len(sc_genes))
bars = ax5.bar(x, sc_corrs, color='#16A085', alpha=0.82, width=0.6, edgecolor='white')
ax5.set_xticks(x); ax5.set_xticklabels(sc_genes, fontsize=10, fontweight='bold')
ax5.set_ylabel('Correlation with cell type', fontsize=8.5)
ax5.set_title('E: Single-cell Validation\n(MCPcounter deconvolution + HPA)', fontsize=9.5, fontweight='bold')
ax5.set_ylim(0, 0.65)

for i, (g, r, ct, hpa) in enumerate(zip(sc_genes, sc_corrs, cell_type, sc_hpa)):
    ax5.text(i, r + 0.02, f'r={r:.2f}', ha='center', fontsize=8, fontweight='bold', color='#1A8080')
    ax5.text(i, -0.06, ct, ha='center', fontsize=6.5, rotation=30, color='#555')
    if hpa:
        ax5.text(i, r + 0.07, 'HPA+', ha='center', fontsize=7, color='#922B21', fontweight='bold')

ax5.spines[['top','right']].set_visible(False)
ax5.text(0.5, -0.22, 'All 6 genes confirmed by Human Protein Atlas protein expression',
         transform=ax5.transAxes, ha='center', fontsize=7.5, color='#555', style='italic')

# ── Panel F: Study summary ────────────────────────────────────────────────────
ax6 = fig.add_subplot(2, 3, 6)
ax6.axis('off')

summary_data = [
    ('Data',        'TCGA-LUAD\n542 tumor + 59 normal\n458 OS samples',           '#2E6DB4'),
    ('Gene Set',    '101 pyroptosis genes\n14 functional categories\n7 databases', '#2E8B57'),
    ('Signature',   '6-gene signature\nC-index=0.650\n2/4 GEO validated',         '#B03030'),
    ('AI Model',    'BFReg-NN\n741 drug pairs\nC-index=0.647',                    '#6B4A9B'),
    ('Top Combo',   'Oridonin+Afatinib\nC-index=0.657\nFDA-approved EGFR',        '#9A7A00'),
    ('Nomogram',    'Combined model\nC-index=0.703\nDCA net benefit',             '#4A5568'),
]

for i, (title, body, col) in enumerate(summary_data):
    row, col_idx = divmod(i, 2)
    x0 = 0.02 + col_idx * 0.51
    y0 = 0.88 - row * 0.32
    box = FancyBboxPatch((x0, y0), 0.46, 0.28,
                         transform=ax6.transAxes,
                         boxstyle="round,pad=0.02,rounding_size=0.02",
                         linewidth=1, edgecolor=col,
                         facecolor=col, alpha=0.15, zorder=2)
    ax6.add_patch(box)
    ax6.text(x0 + 0.23, y0 + 0.22, title, ha='center', va='center',
             fontsize=8.5, fontweight='bold', color=col,
             transform=ax6.transAxes, zorder=3)
    ax6.text(x0 + 0.23, y0 + 0.10, body, ha='center', va='center',
             fontsize=7.5, color='#333333',
             transform=ax6.transAxes, zorder=3, linespacing=1.4)

ax6.set_title('F: Study Overview Summary', fontsize=9.5, fontweight='bold')

plt.tight_layout(rect=[0, 0, 1, 0.96])

out = ("/Volumes/shenyongshi/\u751f\u4fe1\u5206\u6790\u65b9\u6cd5\u5f52\u7eb3/"
       "\u5355\u7ec6\u80de+ AI\u836f\u7269 \u547d\u8fd0\u63a8\u65ad/"
       "LUAD_Pyroptosis_DrugDiscovery/15_figures/Fig5_strengthening_panel.png")
fig.savefig(out, dpi=300, bbox_inches='tight', facecolor='white', pad_inches=0.15)
plt.close(fig)
print(f"Saved: {out}")
