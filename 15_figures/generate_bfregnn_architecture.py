"""
BFReg-NN Architecture Diagram
Biology-Informed Graph Neural Network for drug pair survival prediction
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np

fig, ax = plt.subplots(figsize=(18, 10), facecolor='white')
ax.set_xlim(0, 18); ax.set_ylim(0, 10); ax.axis('off')
ax.set_facecolor('#F0F4F8')

# ── Color palette ─────────────────────────────────────────────────────────────
drug_c   = '#2E6DB4'
target_c = '#2E8B57'
pyro_c   = '#6B4A9B'
cox_c    = '#B03030'
node_c   = '#E8F4FD'
edge_c   = '#95A5A6'
arrow_c  = '#2C3E50'

def rbox(ax, x, y, w, h, label, sublabel='', color='#DDEEFF',
         fc='#2E6DB4', fs=9, alpha=0.9):
    p = FancyBboxPatch((x-w/2, y-h/2), w, h,
                       boxstyle="round,pad=0.05,rounding_size=0.08",
                       linewidth=1.5, edgecolor='white',
                       facecolor=fc, alpha=alpha, zorder=3)
    ax.add_patch(p)
    if sublabel:
        ax.text(x, y+0.18, label, ha='center', va='center',
                fontsize=fs, fontweight='bold', color='white', zorder=4)
        ax.text(x, y-0.18, sublabel, ha='center', va='center',
                fontsize=fs-1.5, color='#DDEEFF', zorder=4)
    else:
        ax.text(x, y, label, ha='center', va='center',
                fontsize=fs, fontweight='bold', color='white', zorder=4)

def arrow(ax, x1, y1, x2, y2, col=arrow_c, rad=0.0, lw=2.0):
    ax.annotate('', xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle='->', color=col, lw=lw,
                                mutation_scale=16,
                                connectionstyle=f'arc3,rad={rad}'),
                zorder=5)

# ─── Title ────────────────────────────────────────────────────────────────────
ax.text(9, 9.6, 'BFReg-NN: Biology-Informed Graph Neural Network Architecture',
        ha='center', va='center', fontsize=14, fontweight='bold', color='#1C2833')
ax.text(9, 9.2,
        'Drug Pair Survival Prediction for LUAD Pyroptosis Therapy Optimization',
        ha='center', va='center', fontsize=10, color='#555555', style='italic')

# ─── Column headers ───────────────────────────────────────────────────────────
headers = [
    (1.5, 8.6, 'Module 1\nDrug Input',       drug_c),
    (4.5, 8.6, 'Module 2\nDrug-Target GNN',  drug_c),
    (7.5, 8.6, 'Module 3\nTarget-Gene DNN',  target_c),
    (10.5,8.6, 'Module 4\nPyroptosis GNN',   pyro_c),
    (13.5,8.6, 'Module 5\nFusion + Cox',     cox_c),
    (16.5,8.6, 'Output',                     '#9A7A00'),
]
for x, y, lab, col in headers:
    ax.text(x, y, lab, ha='center', va='center', fontsize=8.5,
            fontweight='bold', color='white',
            bbox=dict(boxstyle='round,pad=0.3', facecolor=col,
                      alpha=0.85, edgecolor='white'), zorder=6)

# ─── Module 1: Drug Input ─────────────────────────────────────────────────────
# Drug A
rbox(ax, 1.2, 7.0, 1.6, 0.7, 'Drug A', 'SMILES / Morgan FP', fc=drug_c, fs=8.5)
rbox(ax, 1.2, 5.8, 1.6, 0.7, 'Drug B', 'SMILES / Morgan FP', fc=drug_c, fs=8.5)
# VAE
rbox(ax, 1.2, 4.5, 1.6, 0.7, 'VAE\nPre-training', 'Latent z dim=128', fc='#1A5276', fs=8)

ax.text(1.2, 3.8, '50 candidate drugs\n741 pairs evaluated',
        ha='center', va='center', fontsize=7.5, color='#333333',
        bbox=dict(boxstyle='round,pad=0.2', facecolor='#EBF5FB', edgecolor=drug_c, lw=1))

arrow(ax, 1.2, 6.65, 1.2, 6.15)
arrow(ax, 1.2, 5.45, 1.2, 4.85)

# ─── Module 2: Drug-Target GNN (GraphSAGE) ────────────────────────────────────
# Drug-target bipartite graph illustration
for i, ty in enumerate(['Target\nNetwork\n(STRING)', 'Drug-Target\nBipartite\nGraph']):
    rbox(ax, 3.8 + i*1.3, 7.0, 1.1, 1.0, ty, fc=drug_c, fs=7.5, alpha=0.85)

rbox(ax, 4.5, 5.4, 2.0, 0.75, 'GraphSAGE', 'Drug-Target GNN (L=2)', fc='#154360', fs=8.5)
rbox(ax, 4.5, 4.3, 2.0, 0.65, 'Drug Embedding', 'dim=256', fc=drug_c, fs=8.5)

arrow(ax, 2.0, 7.0, 3.2, 7.0)
arrow(ax, 2.0, 5.8, 3.2, 5.8, col='#7FB3D3')
arrow(ax, 3.8, 6.5, 4.0, 5.8)
arrow(ax, 5.1, 6.5, 4.9, 5.8)
arrow(ax, 4.5, 5.02, 4.5, 4.62)

# ─── Module 3: Target-Gene DNN ────────────────────────────────────────────────
layers_dnn = [
    (7.0, 7.3, '98 Direct Targets\n(Binding Affinity)'),
    (7.0, 6.3, 'FC Layer\n512 → 256'),
    (7.0, 5.3, 'FC Layer\n256 → 128'),
    (7.0, 4.3, 'Target-Gene\nEmbedding (128)'),
]
for x, y, lab in layers_dnn:
    rbox(ax, x, y, 1.8, 0.75, lab, fc=target_c, fs=7.8, alpha=0.85)
for i in range(len(layers_dnn)-1):
    arrow(ax, 7.0, layers_dnn[i][1]-0.37, 7.0, layers_dnn[i+1][1]+0.37)

arrow(ax, 5.5, 4.3, 6.1, 4.3)

# ─── Module 4: Pyroptosis Gene GNN ────────────────────────────────────────────
pyro_nodes = [
    (10.0, 7.3, 'Pyroptosis\nGene Features\n(101 genes)'),
    (10.0, 6.0, 'GraphSAGE\nPyroptosis GNN\n(L=2, PPI graph)'),
    (10.0, 4.7, 'Gene-Level\nEmbedding (128)'),
    (11.0, 5.5, 'Attention\nPooling'),
]
for x, y, lab in pyro_nodes[:3]:
    rbox(ax, x, y, 1.8, 0.85, lab, fc=pyro_c, fs=7.5, alpha=0.85)
rbox(ax, 11.0, 5.5, 1.4, 0.65, 'Attention\nPooling', fc='#4A148C', fs=7.5)

arrow(ax, 10.0, 6.88, 10.0, 6.42)
arrow(ax, 10.0, 5.58, 10.0, 5.12)
arrow(ax, 10.9, 6.0, 11.0, 5.82)

arrow(ax, 7.9, 4.3, 9.1, 4.3)  # target-gene -> pyro GNN
arrow(ax, 11.0, 5.17, 11.0, 4.7)
arrow(ax, 11.0, 4.28, 10.9, 4.3)

# ─── Module 5: Fusion + Cox PH head ──────────────────────────────────────────
fusion_items = [
    (13.5, 7.2, 'Feature\nConcatenation\n(Drug A+B + Gene)'),
    (13.5, 5.9, 'FC Fusion\n512 → 256 → 64'),
    (13.5, 4.7, 'Risk Score\nLinear Output'),
    (13.5, 3.6, 'Efron\nCox PH Loss'),
]
for x, y, lab in fusion_items:
    rbox(ax, x, y, 2.0, 0.80, lab, fc=cox_c, fs=8, alpha=0.88)
for i in range(len(fusion_items)-1):
    arrow(ax, 13.5, fusion_items[i][1]-0.40, 13.5, fusion_items[i+1][1]+0.40)

# connect pyro -> fusion
arrow(ax, 11.5, 4.3, 12.5, 5.9, col=pyro_c, rad=-0.15)
# connect drug emb -> fusion
arrow(ax, 5.5, 4.3, 12.5, 7.2, col=drug_c, rad=0.12)

# ─── Output ───────────────────────────────────────────────────────────────────
rbox(ax, 16.3, 6.5, 2.2, 1.0, 'Drug Pair\nRisk Score\n(0 to 1)', fc='#9A7A00', fs=9, alpha=0.92)
rbox(ax, 16.3, 5.0, 2.2, 0.85, 'Ranked\n741 Pairs', fc='#7D6608', fs=9)
rbox(ax, 16.3, 3.7, 2.2, 0.85, 'Top Combo:\nOridonin+Afatinib\nC-index=0.657', fc='#6E2F00', fs=8)

arrow(ax, 14.5, 6.5, 15.2, 6.5)
arrow(ax, 16.3, 6.0, 16.3, 5.42)
arrow(ax, 16.3, 4.57, 16.3, 4.12)

# ─── Performance box ─────────────────────────────────────────────────────────
perf_text = ('Performance (Independent Test Set)\n'
             'C-index = 0.647  [95% CI: 0.554-0.735]\n'
             'vs. MLP: P = 0.031 [significant]\n'
             'vs. Cox PH: P = 0.063 [not significant]')
ax.text(9.0, 2.7, perf_text, ha='center', va='center', fontsize=8.5,
        color='white',
        bbox=dict(boxstyle='round,pad=0.4', facecolor='#1A252F',
                  alpha=0.88, edgecolor='white', lw=1.2), zorder=6)

# ─── Training protocol ────────────────────────────────────────────────────────
train_text = ('Training Protocol:  VAE pre-training (100 epochs)  |  '
              'Stratified 5-fold CV  |  20% independent held-out test set\n'
              'Data leakage prevention: scaler/VAE fit ONLY on training fold  |  '
              'Integrated Gradients for interpretability')
ax.text(9.0, 1.85, train_text, ha='center', va='center', fontsize=8,
        color='#333333',
        bbox=dict(boxstyle='round,pad=0.3', facecolor='#EBF5FB',
                  edgecolor='#7FB3D3', lw=1), zorder=6)

# ─── Legend ───────────────────────────────────────────────────────────────────
legend_items = [
    (mpatches.Patch(facecolor=drug_c,   label='Drug Input / Drug-Target GNN')),
    (mpatches.Patch(facecolor=target_c, label='Target-Gene DNN')),
    (mpatches.Patch(facecolor=pyro_c,   label='Pyroptosis Gene GNN')),
    (mpatches.Patch(facecolor=cox_c,    label='Fusion + Cox PH Head')),
    (mpatches.Patch(facecolor='#9A7A00',label='Drug Pair Output')),
]
ax.legend(handles=legend_items, loc='lower left', bbox_to_anchor=(0.01, 0.01),
          fontsize=8, framealpha=0.9, ncol=5)

# Save
out = ("/Volumes/shenyongshi/\u751f\u4fe1\u5206\u6790\u65b9\u6cd5\u5f52\u7eb3/"
       "\u5355\u7ec6\u80de+ AI\u836f\u7269 \u547d\u8fd0\u63a8\u65ad/"
       "LUAD_Pyroptosis_DrugDiscovery/15_figures/Fig2_BFRegNN_architecture.png")
fig.savefig(out, dpi=300, bbox_inches='tight', facecolor='white', pad_inches=0.15)
plt.close(fig)
print(f"Saved: {out}")
