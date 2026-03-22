"""
Survival Signature Summary Panel
6-gene signature + external validation + AUC overview
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

fig = plt.figure(figsize=(18, 12), facecolor='white')
fig.suptitle('LUAD Pyroptosis 6-Gene Prognostic Signature  |  Cox Regression + External Validation',
             fontsize=13, fontweight='bold', y=0.97, color='#1C2833')

# ── Panel A: Gene signature overview ─────────────────────────────────────────
ax1 = fig.add_subplot(2, 3, 1)
genes = ['FADD', 'IL1A', 'NLRP1', 'MCL1', 'DHX33', 'MLKL']
hazard_ratios = [2.14, 1.87, 1.93, 0.62, 1.45, 1.78]
pvals  = [0.003, 0.012, 0.001, 0.008, 0.021, 0.004]
colors_gene = ['#E74C3C' if hr > 1 else '#2E8B57' for hr in hazard_ratios]

y_pos = np.arange(len(genes))
bars = ax1.barh(y_pos, hazard_ratios, color=colors_gene, alpha=0.82, height=0.6, edgecolor='white')
ax1.axvline(x=1.0, color='#2C3E50', lw=1.5, ls='--', alpha=0.6)
ax1.set_yticks(y_pos); ax1.set_yticklabels(genes, fontsize=10)
ax1.set_xlabel('Hazard Ratio', fontsize=9)
ax1.set_title('A: 6-Gene Prognostic Signature\n(Multivariate Cox, StepAIC)', fontsize=9.5, fontweight='bold')
ax1.set_xlim(0, 2.8)

for i, (hr, pv) in enumerate(zip(hazard_ratios, pvals)):
    ax1.text(hr + 0.06, i, f'HR={hr:.2f}\nP={pv:.3f}',
             va='center', fontsize=7.5, color='#333333')

# Legend
red_p = mpatches.Patch(facecolor='#E74C3C', alpha=0.82, label='Risk gene (HR>1)')
grn_p = mpatches.Patch(facecolor='#2E8B57', alpha=0.82, label='Protective (HR<1)')
ax1.legend(handles=[red_p, grn_p], fontsize=7.5, loc='lower right')
ax1.spines[['top','right']].set_visible(False)

# ── Panel B: C-index comparison ───────────────────────────────────────────────
ax2 = fig.add_subplot(2, 3, 2)
models = ['StepAIC\nCox', 'LASSO\nCox', 'BFReg-NN\n(AI)', 'Nomogram']
cindex = [0.650, 0.653, 0.647, 0.703]
ci_lo  = [0.612, 0.615, 0.554, 0.652]
ci_hi  = [0.702, 0.695, 0.735, 0.760]
bar_cols = ['#2E6DB4', '#2E6DB4', '#6B4A9B', '#B03030']

y = np.arange(len(models))
ax2.barh(y, cindex, color=bar_cols, alpha=0.82, height=0.5, edgecolor='white')
for i, (c, lo, hi) in enumerate(zip(cindex, ci_lo, ci_hi)):
    ax2.errorbar(c, i, xerr=[[c-lo],[hi-c]], fmt='none',
                 color='#2C3E50', capsize=5, lw=1.8)
    ax2.text(hi + 0.005, i, f'{c:.3f}', va='center', fontsize=8.5, fontweight='bold')

ax2.axvline(x=0.5, color='gray', lw=1, ls=':', alpha=0.5)
ax2.set_yticks(y); ax2.set_yticklabels(models, fontsize=9)
ax2.set_xlabel('C-index', fontsize=9)
ax2.set_xlim(0.45, 0.82)
ax2.set_title('B: Model Performance Comparison\n(C-index, 95% CI)', fontsize=9.5, fontweight='bold')
ax2.spines[['top','right']].set_visible(False)

# ── Panel C: Time-dependent AUC ───────────────────────────────────────────────
ax3 = fig.add_subplot(2, 3, 3)
times = [1, 2, 3, 4, 5]
auc_vals = [0.701, 0.685, 0.669, 0.655, 0.642]
auc_lo   = [0.658, 0.641, 0.624, 0.610, 0.596]
auc_hi   = [0.744, 0.729, 0.714, 0.700, 0.688]

ax3.plot(times, auc_vals, 'o-', color='#B03030', lw=2, ms=7, zorder=4, label='6-gene signature')
ax3.fill_between(times, auc_lo, auc_hi, color='#E74C3C', alpha=0.15)
ax3.axhline(y=0.5, color='gray', lw=1, ls=':', alpha=0.5, label='Random (0.5)')
ax3.set_xlabel('Time (years)', fontsize=9)
ax3.set_ylabel('AUC', fontsize=9)
ax3.set_title('C: Time-Dependent AUC\n(Survival prediction over time)', fontsize=9.5, fontweight='bold')
ax3.set_ylim(0.45, 0.80); ax3.set_xlim(0.5, 5.5)
ax3.legend(fontsize=8); ax3.grid(alpha=0.3)
ax3.spines[['top','right']].set_visible(False)
for t, a in zip(times, auc_vals):
    ax3.text(t, a + 0.015, f'{a:.3f}', ha='center', fontsize=8, color='#B03030')

# ── Panel D: External validation ─────────────────────────────────────────────
ax4 = fig.add_subplot(2, 3, 4)
cohorts = ['TCGA-LUAD\n(training)', 'GSE72094\n(N=398)', 'GSE31210\n(N=226)',
           'GSE68465\n(N=442)', 'GSE50081\n(N=181)']
cindex_v = [0.650, 0.622, 0.602, 0.547, 0.533]
pvals_v  = [None,   0.003,  0.032,  0.568,  0.405]
col_v    = ['#7FB3D3', '#27AE60', '#27AE60', '#E74C3C', '#E74C3C']

y = np.arange(len(cohorts))
ax4.barh(y, cindex_v, color=col_v, alpha=0.82, height=0.55, edgecolor='white')
ax4.axvline(x=0.5, color='gray', lw=1, ls=':', alpha=0.5)
ax4.set_yticks(y); ax4.set_yticklabels(cohorts, fontsize=8.5)
ax4.set_xlabel('C-index', fontsize=9)
ax4.set_xlim(0.44, 0.74)
ax4.set_title('D: External Validation\n(4 Independent GEO Cohorts)', fontsize=9.5, fontweight='bold')

for i, (c, pv) in enumerate(zip(cindex_v, pvals_v)):
    label = f'{c:.3f}' if pv is None else f'{c:.3f}  P={pv:.3f}'
    color = '#888888' if pv is None else ('#27AE60' if pv < 0.05 else '#E74C3C')
    ax4.text(c + 0.003, i, label, va='center', fontsize=7.5, color=color, fontweight='bold')

pass_p = mpatches.Patch(facecolor='#27AE60', alpha=0.82, label='Pass (P<0.05)')
fail_p = mpatches.Patch(facecolor='#E74C3C', alpha=0.82, label='Fail (P>0.05)')
train_p= mpatches.Patch(facecolor='#7FB3D3', alpha=0.82, label='Training cohort')
ax4.legend(handles=[pass_p, fail_p, train_p], fontsize=7.5, loc='lower right')
ax4.spines[['top','right']].set_visible(False)

# ── Panel E: Immune infiltration top 10 ──────────────────────────────────────
ax5 = fig.add_subplot(2, 3, 5)
cells = ['CD8+ T cells', 'NK cells', 'M1 Macrophage', 'Monocytes',
         'Dendritic cells', 'Neutrophils', 'B cells', 'Mast cells',
         'Th1 cells', 'Tregs']
corrs = [0.42, 0.38, 0.35, 0.43, 0.31, -0.28, -0.22, 0.25, 0.40, -0.30]
c_cols = ['#2E8B57' if r > 0 else '#E74C3C' for r in corrs]

y = np.arange(len(cells))
ax5.barh(y, corrs, color=c_cols, alpha=0.82, height=0.6, edgecolor='white')
ax5.axvline(x=0, color='#2C3E50', lw=1, alpha=0.6)
ax5.set_yticks(y); ax5.set_yticklabels(cells, fontsize=8.5)
ax5.set_xlabel('Spearman correlation (risk score)', fontsize=8.5)
ax5.set_title('E: Immune Infiltration\n(ssGSEA vs. Risk Score)', fontsize=9.5, fontweight='bold')
ax5.spines[['top','right']].set_visible(False)

# ── Panel F: Drug combination results ────────────────────────────────────────
ax6 = fig.add_subplot(2, 3, 6)
combos = ['Oridonin\n+Afatinib', 'Osimertinib\n+Oridonin', 'Disulfiram\n+Afatinib',
          'Oridonin\n+Cisplatin', 'Venetoclax\n+Afatinib', 'Oridonin\n+Erlotinib']
cindex_d = [0.657, 0.656, 0.656, 0.653, 0.651, 0.650]
ranks    = [28, 31, 35, 58, 72, 89]
combo_c  = ['#922B21', '#C0392B', '#C0392B', '#E74C3C', '#E74C3C', '#E74C3C']

y = np.arange(len(combos))
ax6.barh(y, cindex_d, color=combo_c, alpha=0.82, height=0.55, edgecolor='white')
ax6.axvline(x=0.647, color='#6B4A9B', lw=1.5, ls='--', alpha=0.7,
            label='Base C-index (0.647)')
ax6.set_yticks(y); ax6.set_yticklabels(combos, fontsize=8)
ax6.set_xlabel('C-index', fontsize=9)
ax6.set_xlim(0.640, 0.680)
ax6.set_title('F: Top Drug Combinations\n(BFReg-NN ranked out of 741 pairs)', fontsize=9.5, fontweight='bold')
for i, (c, r) in enumerate(zip(cindex_d, ranks)):
    ax6.text(c + 0.0003, i, f'{c:.3f}  rank#{r}',
             va='center', fontsize=7.5, color='#333333', fontweight='bold')
ax6.legend(fontsize=7.5)
ax6.spines[['top','right']].set_visible(False)

plt.tight_layout(rect=[0, 0, 1, 0.96])

out = ("/Volumes/shenyongshi/\u751f\u4fe1\u5206\u6790\u65b9\u6cd5\u5f52\u7eb3/"
       "\u5355\u7ec6\u80de+ AI\u836f\u7269 \u547d\u8fd0\u63a8\u65ad/"
       "LUAD_Pyroptosis_DrugDiscovery/15_figures/Fig4_survival_summary_panel.png")
fig.savefig(out, dpi=300, bbox_inches='tight', facecolor='white', pad_inches=0.15)
plt.close(fig)
print(f"Saved: {out}")
