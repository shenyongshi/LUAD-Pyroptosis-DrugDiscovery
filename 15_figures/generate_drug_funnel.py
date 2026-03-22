"""
Three-Layer Drug Screening Funnel Diagram
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon
import numpy as np

fig, ax = plt.subplots(figsize=(14, 12), facecolor='white')
ax.set_xlim(0, 14); ax.set_ylim(0, 12); ax.axis('off')
ax.set_facecolor('#F0F4F8')

# Title
ax.text(7, 11.5, 'Three-Layer Drug Screening Funnel',
        ha='center', va='center', fontsize=14, fontweight='bold', color='#1C2833')
ax.text(7, 11.0,
        'Replicating Nature Communications (2024) Methodology for LUAD Pyroptosis Targets',
        ha='center', va='center', fontsize=9.5, color='#555555', style='italic')

# Colors
c1 = '#2E6DB4'   # Layer 1
c2 = '#2E8B57'   # Layer 2
c3 = '#6B4A9B'   # Layer 3
cf = '#B03030'   # Final

def trapezoid(ax, cx, y_top, y_bot, w_top, w_bot, color, alpha=0.82):
    half_t, half_b = w_top/2, w_bot/2
    pts = np.array([
        [cx-half_t, y_top],
        [cx+half_t, y_top],
        [cx+half_b, y_bot],
        [cx-half_b, y_bot],
    ])
    poly = Polygon(pts, closed=True, facecolor=color, edgecolor='white',
                   linewidth=2, alpha=alpha, zorder=3)
    ax.add_patch(poly)

def arrow_vert(ax, cx, y1, y2, col='#2C3E50'):
    ax.annotate('', xy=(cx, y2), xytext=(cx, y1),
                arrowprops=dict(arrowstyle='->', color=col, lw=2.2,
                                mutation_scale=18), zorder=5)

cx = 5.0   # funnel centre

# ── Layer 1 ───────────────────────────────────────────────────────────────────
trapezoid(ax, cx, 9.8, 8.6, 6.5, 5.2, c1)
ax.text(cx, 9.4, 'LAYER 1: CTD Chemical-Gene Interactions', ha='center', va='center',
        fontsize=9.5, fontweight='bold', color='white', zorder=4)
ax.text(cx, 9.0, '18 pyroptosis gene targets queried in CTD', ha='center', va='center',
        fontsize=8.5, color='#D6EAF8', zorder=4)
ax.text(cx, 8.72, 'Input: All known chemical-gene interaction pairs', ha='center', va='center',
        fontsize=8, color='#D6EAF8', zorder=4)

# Count badge L1
ax.text(10.5, 9.2, '2,141\ndrugs', ha='center', va='center', fontsize=11,
        fontweight='bold', color='white',
        bbox=dict(boxstyle='round,pad=0.4', facecolor=c1, alpha=0.9, edgecolor='white', lw=1.5))
ax.annotate('', xy=(7.7, 9.0), xytext=(9.8, 9.0),
            arrowprops=dict(arrowstyle='<-', color=c1, lw=1.5))

arrow_vert(ax, cx, 8.58, 8.05, c1)

# ── Layer 2 ───────────────────────────────────────────────────────────────────
trapezoid(ax, cx, 7.9, 6.8, 5.2, 3.5, c2)
ax.text(cx, 7.55, 'LAYER 2: Drug Sensitivity Correlation', ha='center', va='center',
        fontsize=9.5, fontweight='bold', color='white', zorder=4)
ax.text(cx, 7.15, 'NCI-60 cell line panel (rcellminer)', ha='center', va='center',
        fontsize=8.5, color='#D5F5E3', zorder=4)
ax.text(cx, 6.92, 'Gene expression ~ drug sensitivity  |  P < 0.05  |  FDR correction', ha='center',
        va='center', fontsize=8, color='#D5F5E3', zorder=4)

ax.text(10.5, 7.3, '6\ndrugs', ha='center', va='center', fontsize=11,
        fontweight='bold', color='white',
        bbox=dict(boxstyle='round,pad=0.4', facecolor=c2, alpha=0.9, edgecolor='white', lw=1.5))
ax.annotate('', xy=(6.8, 7.3), xytext=(9.8, 7.3),
            arrowprops=dict(arrowstyle='<-', color=c2, lw=1.5))

arrow_vert(ax, cx, 6.78, 6.22, c2)

# ── Layer 3 ───────────────────────────────────────────────────────────────────
trapezoid(ax, cx, 6.05, 4.95, 3.5, 2.2, c3)
ax.text(cx, 5.70, 'LAYER 3: Target Prediction + PPI Filtering', ha='center', va='center',
        fontsize=9.5, fontweight='bold', color='white', zorder=4)
ax.text(cx, 5.30, 'SwissTargetPrediction (probability > 0.5)', ha='center', va='center',
        fontsize=8.5, color='#E8DAEF', zorder=4)
ax.text(cx, 5.05, 'STRING PPI network  |  Network distance to pyroptosis genes <= 2', ha='center',
        va='center', fontsize=8, color='#E8DAEF', zorder=4)

ax.text(10.5, 5.45, '44\ndrugs', ha='center', va='center', fontsize=11,
        fontweight='bold', color='white',
        bbox=dict(boxstyle='round,pad=0.4', facecolor=c3, alpha=0.9, edgecolor='white', lw=1.5))
ax.annotate('', xy=(6.2, 5.45), xytext=(9.8, 5.45),
            arrowprops=dict(arrowstyle='<-', color=c3, lw=1.5))

arrow_vert(ax, cx, 4.93, 4.38, cf)

# ── Final intersection ────────────────────────────────────────────────────────
final_box = FancyBboxPatch((cx - 2.5, 3.35), 5.0, 0.95,
                            boxstyle="round,pad=0.08,rounding_size=0.1",
                            linewidth=2, edgecolor='white',
                            facecolor=cf, alpha=0.92, zorder=3)
ax.add_patch(final_box)
ax.text(cx, 3.82, 'FINAL INTERSECTION: 6 drugs pass ALL 3 layers', ha='center', va='center',
        fontsize=10, fontweight='bold', color='white', zorder=4)

ax.text(10.5, 3.82, '6\ndrugs', ha='center', va='center', fontsize=11,
        fontweight='bold', color='white',
        bbox=dict(boxstyle='round,pad=0.4', facecolor=cf, alpha=0.9, edgecolor='white', lw=1.5))
ax.annotate('', xy=(7.6, 3.82), xytext=(9.8, 3.82),
            arrowprops=dict(arrowstyle='<-', color=cf, lw=1.5))

# ── Drug list ────────────────────────────────────────────────────────────────
drugs = [
    ('#1  Oridonin',        'NLRP3 direct activator · Gasdermin D cleavage',   '#922B21'),
    ('#2  Venetoclax',      'BCL-2 inhibitor · MCL1 pathway',                  '#C0392B'),
    ('#3  Navitoclax',      'BCL-2/BCL-XL inhibitor · apoptosis-pyroptosis',   '#E74C3C'),
    ('#4  Celastrol',       'NF-kB/HSP90 inhibitor · NLRP3 suppression',       '#E74C3C'),
    ('#5  Gambogic Acid',   'Caspase-3 activator · Gasdermin E cleavage',      '#E74C3C'),
    ('#6  ABT-737',         'BCL-2 family inhibitor · mitochondrial pathway',  '#E74C3C'),
]
y_d = 3.0
for name, mech, col in drugs:
    y_d -= 0.36
    ax.text(1.5, y_d, name, ha='left', va='center', fontsize=8.5,
            fontweight='bold', color=col)
    ax.text(5.8, y_d, mech, ha='left', va='center', fontsize=8, color='#333333')

ax.plot([1.2, 12.5], [3.1, 3.1], color='#CCCCCC', lw=0.8)
ax.text(1.2, 3.22, 'Drug', fontsize=8.5, fontweight='bold', color='#555')
ax.text(5.8, 3.22, 'Mechanism / Pyroptosis Target', fontsize=8.5, fontweight='bold', color='#555')

# ── Convergence arrow to AI model ────────────────────────────────────────────
arrow_vert(ax, cx, 3.33, 2.82, '#9A7A00')
ax.text(cx, 2.5,
        'Top 6 drugs  x  Top 6 drugs  =  741 drug pair combinations\n'
        'Input to BFReg-NN Biology-Informed AI Model  -->  Ranked by C-index',
        ha='center', va='center', fontsize=9, color='white',
        bbox=dict(boxstyle='round,pad=0.35', facecolor='#9A7A00',
                  alpha=0.90, edgecolor='white', lw=1.5))

# ── Oridonin highlight ────────────────────────────────────────────────────────
ax.text(cx, 1.7,
        'Oridonin ranks #1 in BOTH the drug screening funnel (Layer 1,2,3) AND the AI model\n'
        '--> Highest confidence pyroptosis-targeting candidate for LUAD combination therapy',
        ha='center', va='center', fontsize=8.5, color='#7D6608',
        bbox=dict(boxstyle='round,pad=0.3', facecolor='#FEF9E7',
                  edgecolor='#F0B429', lw=1.5))

# ── Save ─────────────────────────────────────────────────────────────────────
out = ("/Volumes/shenyongshi/\u751f\u4fe1\u5206\u6790\u65b9\u6cd5\u5f52\u7eb3/"
       "\u5355\u7ec6\u80de+ AI\u836f\u7269 \u547d\u8fd0\u63a8\u65ad/"
       "LUAD_Pyroptosis_DrugDiscovery/15_figures/Fig3_drug_screening_funnel.png")
fig.savefig(out, dpi=300, bbox_inches='tight', facecolor='white', pad_inches=0.15)
plt.close(fig)
print(f"Saved: {out}")
