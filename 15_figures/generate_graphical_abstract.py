"""
generate_graphical_abstract.py
Graphical Abstract for LUAD Pyroptosis + AI Drug Combination Study
Journal of Translational Medicine - publication quality 300 DPI
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Wedge
from matplotlib.patheffects import withStroke
import matplotlib.patheffects as pe
import numpy as np

# ── Color palette (Okabe-Ito colorblind-safe) ─────────────────────────────
BLUE    = "#0072B2"   # Section 1
ORANGE  = "#E69F00"   # Section 2
GREEN   = "#009E73"   # Section 3
PURPLE  = "#CC79A7"   # Section 4
GRAY    = "#555555"
LIGHT_GRAY = "#F5F5F5"
WHITE   = "#FFFFFF"
DARK    = "#222222"

# Section background alpha fills
BLUE_BG   = "#E8F4FD"
ORANGE_BG = "#FEF9E7"
GREEN_BG  = "#E9F7EF"
PURPLE_BG = "#F5EEF8"

# ── Canvas ─────────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(18, 10), dpi=300, facecolor=WHITE)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 18)
ax.set_ylim(0, 10)
ax.axis("off")

def rbox(ax, x, y, w, h, facecolor, edgecolor, lw=1.2, radius=0.25, alpha=1.0, zorder=2):
    """Fancy rounded rectangle."""
    fancy = FancyBboxPatch((x, y), w, h,
                           boxstyle=f"round,pad=0,rounding_size={radius}",
                           facecolor=facecolor, edgecolor=edgecolor,
                           linewidth=lw, alpha=alpha, zorder=zorder)
    ax.add_patch(fancy)
    return fancy

def arrow(ax, x0, y0, x1, y1, color=GRAY, lw=2.0, zorder=3):
    """Simple arrow between sections."""
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>", color=color,
                                lw=lw, mutation_scale=18),
                zorder=zorder)

def label(ax, x, y, text, fontsize=9, color=DARK, bold=False,
          ha="center", va="center", zorder=5):
    weight = "bold" if bold else "normal"
    ax.text(x, y, text, fontsize=fontsize, color=color, fontweight=weight,
            ha=ha, va=va, zorder=zorder, fontfamily="DejaVu Sans")

def section_header(ax, x, y, w, h, title, color, bg_color):
    """Section background + header bar."""
    rbox(ax, x, y, w, h, bg_color, color, lw=2.0, radius=0.35, alpha=0.9, zorder=1)
    rbox(ax, x, y + h - 0.72, w, 0.72, color, color, lw=0, radius=0.25, alpha=1.0, zorder=2)
    ax.text(x + w/2, y + h - 0.36, title,
            fontsize=11, color=WHITE, fontweight="bold",
            ha="center", va="center", zorder=5, fontfamily="DejaVu Sans")

# ══════════════════════════════════════════════════════════════════
# TITLE BANNER
# ══════════════════════════════════════════════════════════════════
rbox(ax, 0.3, 9.1, 17.4, 0.75, DARK, DARK, lw=0, radius=0.2, zorder=1)
ax.text(9.0, 9.47,
        "Pyroptosis-Based Prognostic Signature and AI-Driven Drug Combination Discovery in LUAD",
        fontsize=13, color=WHITE, fontweight="bold",
        ha="center", va="center", zorder=5, fontfamily="DejaVu Sans")

# ══════════════════════════════════════════════════════════════════
# SECTION 1 – MULTI-OMICS DATA  (x=0.3 → 4.7)
# ══════════════════════════════════════════════════════════════════
S1x, S1y, S1w, S1h = 0.3, 0.6, 4.2, 8.2
section_header(ax, S1x, S1y, S1w, S1h, "① Multi-omics Data", BLUE, BLUE_BG)

# TCGA box
rbox(ax, 0.55, 7.25, 3.7, 0.95, BLUE, BLUE, lw=1.5, radius=0.2, alpha=0.12)
rbox(ax, 0.55, 7.25, 3.7, 0.95, WHITE, BLUE, lw=1.5, radius=0.2)
ax.text(2.4, 7.72, "TCGA-LUAD",
        fontsize=10, color=BLUE, fontweight="bold", ha="center", va="center")
ax.text(2.4, 7.43, "542 tumor  +  59 normal  |  458 OS samples",
        fontsize=7.5, color=GRAY, ha="center", va="center")

# Pyroptosis gene set box
rbox(ax, 0.55, 5.9, 3.7, 1.1, WHITE, BLUE, lw=1.5, radius=0.2)
ax.text(2.4, 6.68, "101 Pyroptosis Genes",
        fontsize=10, color=BLUE, fontweight="bold", ha="center", va="center")
ax.text(2.4, 6.42, "7 databases + 6 literature sources",
        fontsize=7.5, color=GRAY, ha="center", va="center")
ax.text(2.4, 6.18, "14 functional categories",
        fontsize=7.5, color=GRAY, ha="center", va="center")

# DEG results box
rbox(ax, 0.55, 4.5, 3.7, 1.15, WHITE, BLUE, lw=1.5, radius=0.2)
ax.text(2.4, 5.30, "DESeq2 Differential Expression",
        fontsize=9.5, color=BLUE, fontweight="bold", ha="center", va="center")
ax.text(2.4, 5.02, "74 pyroptosis DEGs significant", fontsize=7.5, color=GRAY, ha="center", va="center")
# Up/down arrows
ax.text(1.55, 4.73, "34↑ upregulated", fontsize=7.5, color="#C0392B", ha="center", fontweight="bold")
ax.text(3.25, 4.73, "40↓ downregulated", fontsize=7.5, color="#2E86C1", ha="center", fontweight="bold")

# Enrichment box
rbox(ax, 0.55, 3.1, 3.7, 1.15, WHITE, BLUE, lw=1.5, radius=0.2)
ax.text(2.4, 3.90, "Anti-circular Enrichment (3-layer)",
        fontsize=9.0, color=BLUE, fontweight="bold", ha="center", va="center")
ax.text(2.4, 3.62, "GSEA · GO (1,456 terms) · KEGG (102)", fontsize=7.5, color=GRAY, ha="center")
ax.text(2.4, 3.38, "NF-κB · IFN · JAK-STAT pathways", fontsize=7.5, color=GRAY, ha="center")

# scRNA strip at bottom of S1
rbox(ax, 0.55, 0.9, 3.7, 1.95, WHITE, BLUE, lw=1.5, radius=0.2, alpha=0.85)
ax.text(2.4, 2.58, "Single-cell Validation (GSE131907)",
        fontsize=9.0, color=BLUE, fontweight="bold", ha="center", va="center")
ax.text(2.4, 2.30, "29,911 cells · 44 LUAD patients", fontsize=7.5, color=GRAY, ha="center")
ax.text(2.4, 2.06, "8 cell types: T cells · Myeloid · Epithelial", fontsize=7.0, color=GRAY, ha="center")
ax.text(2.4, 1.82, "IL1A↑ Myeloid · NLRP1↑ T cells · MCL1↑ Epithelial", fontsize=6.8, color=GRAY, ha="center")
# mini UMAP icon (scatter dots)
for _ in range(35):
    xi = 1.35 + np.random.rand()*0.55
    yi = 1.00 + np.random.rand()*0.45
    c = np.random.choice([BLUE, ORANGE, GREEN, PURPLE, "#E74C3C", "#1ABC9C", "#9B59B6", GRAY])
    ax.scatter(xi, yi, s=6, color=c, zorder=4, alpha=0.85)
ax.text(1.63, 0.96, "UMAP", fontsize=5.5, color=GRAY, ha="center")

# ══════════════════════════════════════════════════════════════════
# SECTION 2 – PROGNOSTIC SIGNATURE  (x=4.85 → 9.05)
# ══════════════════════════════════════════════════════════════════
S2x, S2y, S2w, S2h = 4.85, 0.6, 4.2, 8.2
section_header(ax, S2x, S2y, S2w, S2h, "② Prognostic Signature", ORANGE, ORANGE_BG)

# ML comparison
rbox(ax, 5.10, 7.25, 3.7, 0.95, WHITE, ORANGE, lw=1.5, radius=0.2)
ax.text(6.95, 7.72, "12-Algorithm ML Benchmark",
        fontsize=10, color=ORANGE, fontweight="bold", ha="center")
ax.text(6.95, 7.43, "LASSO · ElasticNet · XGBoost · RSF · GBM",
        fontsize=7.5, color=GRAY, ha="center")

# 6-gene box
rbox(ax, 5.10, 5.65, 3.7, 1.35, WHITE, ORANGE, lw=2.5, radius=0.2)
ax.text(6.95, 6.80, "6-Gene Pyroptosis Signature",
        fontsize=10.5, color=ORANGE, fontweight="bold", ha="center")
# Gene pills
genes = [("FADD", "#E74C3C"), ("IL1A", "#E67E22"), ("NLRP1", "#8E44AD"),
         ("MCL1", "#27AE60"), ("DHX33", "#2980B9"), ("MLKL", "#C0392B")]
xs = [5.25, 6.30, 7.35, 5.25, 6.30, 7.35]
ys = [6.43, 6.43, 6.43, 6.10, 6.10, 6.10]
for (gene, gc), gx, gy in zip(genes, xs, ys):
    rbox(ax, gx-0.38, gy-0.17, 0.82, 0.32, gc, gc, lw=0, radius=0.1, alpha=0.18)
    ax.text(gx, gy, gene, fontsize=8, color=gc, fontweight="bold", ha="center", va="center")

# C-index badge
circle = plt.Circle((8.55, 6.05), 0.45, color=ORANGE, zorder=4)
ax.add_patch(circle)
ax.text(8.55, 6.11, "C-index", fontsize=6.5, color=WHITE, ha="center", va="center",
        fontweight="bold", zorder=5)
ax.text(8.55, 5.88, "0.650", fontsize=8, color=WHITE, ha="center", va="center",
        fontweight="bold", zorder=5)

# KM curve mini icon
km_x = np.array([5.15, 5.55, 5.95, 6.25, 6.55, 6.85, 7.25])
km_hi = np.array([4.95, 4.75, 4.60, 4.35, 4.20, 4.05, 3.90])
km_lo = np.array([4.95, 4.85, 4.78, 4.72, 4.65, 4.55, 4.48])
rbox(ax, 5.10, 3.65, 3.7, 1.75, WHITE, ORANGE, lw=1.5, radius=0.2)
ax.plot(km_x, km_hi, color="#E74C3C", lw=2.0, zorder=4)
ax.plot(km_x, km_lo, color="#2980B9", lw=2.0, zorder=4)
ax.text(7.38, 4.02, "High risk", fontsize=6.5, color="#E74C3C", va="center")
ax.text(7.38, 4.55, "Low risk",  fontsize=6.5, color="#2980B9", va="center")
ax.text(6.95, 5.27, "Kaplan-Meier  p < 0.001",
        fontsize=8, color=ORANGE, ha="center", fontweight="bold")
ax.text(6.95, 5.02, "Median OS: 38.4 vs 67.2 months", fontsize=7.5, color=GRAY, ha="center")
ax.text(6.95, 4.76, "1-yr AUC=0.701 · 3-yr=0.669 · 5-yr=0.642", fontsize=7, color=GRAY, ha="center")

# External validation
rbox(ax, 5.10, 2.45, 3.7, 1.00, WHITE, ORANGE, lw=1.5, radius=0.2)
ax.text(6.95, 3.18, "External Validation",
        fontsize=10, color=ORANGE, fontweight="bold", ha="center")
ax.text(6.95, 2.90, "GSE72094 (n=398)  C-index=0.622  P=0.003 ✓",
        fontsize=7.5, color="#27AE60", ha="center", fontweight="bold")
ax.text(6.95, 2.65, "GSE31210 (n=226)  C-index=0.602  P=0.032 ✓",
        fontsize=7.5, color="#27AE60", ha="center", fontweight="bold")

# Nomogram
rbox(ax, 5.10, 0.9, 3.7, 1.30, WHITE, ORANGE, lw=1.5, radius=0.2)
ax.text(6.95, 2.00, "Nomogram  C-index = 0.703",
        fontsize=9.5, color=ORANGE, fontweight="bold", ha="center")
ax.text(6.95, 1.72, "Risk Score + TNM Stage + Age", fontsize=7.5, color=GRAY, ha="center")
ax.text(6.95, 1.45, "DCA: highest net benefit across all thresholds", fontsize=7.0, color=GRAY, ha="center")
ax.text(6.95, 1.18, "Immune: 16/28 cell types significant (ssGSEA)", fontsize=7.0, color=GRAY, ha="center")

# ══════════════════════════════════════════════════════════════════
# SECTION 3 – DRUG DISCOVERY  (x=9.35 → 13.55)
# ══════════════════════════════════════════════════════════════════
S3x, S3y, S3w, S3h = 9.35, 0.6, 4.2, 8.2
section_header(ax, S3x, S3y, S3w, S3h, "③ Drug Screening Funnel", GREEN, GREEN_BG)

# Funnel layers as trapezoids
def draw_trapezoid(ax, cx, y_top, w_top, h, w_bot, color, label_left, label_right, fontsize=8):
    """Draw a funnel layer trapezoid."""
    pts = np.array([
        [cx - w_top/2, y_top + h],
        [cx + w_top/2, y_top + h],
        [cx + w_bot/2, y_top],
        [cx - w_bot/2, y_top],
    ])
    poly = plt.Polygon(pts, closed=True, facecolor=color, edgecolor=WHITE, lw=2, alpha=0.85, zorder=3)
    ax.add_patch(poly)
    ax.text(cx, y_top + h/2 + 0.05, label_left, fontsize=fontsize,
            color=WHITE, ha="center", va="center", fontweight="bold", zorder=5)
    ax.text(cx, y_top + h/2 - 0.22, label_right, fontsize=7,
            color=WHITE, ha="center", va="center", zorder=5, alpha=0.92)

cx3 = 11.45
draw_trapezoid(ax, cx3, 6.30, 3.40, 1.30, 3.00, "#1A7F5A",
               "Layer 1: CTD", "18 pyroptosis genes → 2,141 drugs")
draw_trapezoid(ax, cx3, 5.00, 3.00, 1.10, 2.50, "#21936A",
               "Layer 2: NCI-60", "Pharmacogenomics → 6 drugs")
draw_trapezoid(ax, cx3, 3.85, 2.50, 0.95, 1.90, "#27AE60",
               "Layer 3: PPI Network", "SwissTarget + PPI ≤2 → 44 drugs")
draw_trapezoid(ax, cx3, 2.90, 1.90, 0.85, 1.30, "#2ECC71",
               "3-Layer Intersection", "6 drugs pass ALL filters")

# Oridonin star highlight
rbox(ax, 9.60, 1.60, 3.7, 1.05, WHITE, GREEN, lw=2.0, radius=0.2)
ax.text(11.45, 2.35, "★  Oridonin  #1 Across All Layers",
        fontsize=10, color=GREEN, fontweight="bold", ha="center")
ax.text(11.45, 2.05, "NLRP3 activator · GSDMD cleavage · MCL1↓",
        fontsize=7.5, color=GRAY, ha="center")
ax.text(11.45, 1.80, "+ Venetoclax · Navitoclax · Celastrol · Gambogic Acid · ABT-737",
        fontsize=6.8, color=GRAY, ha="center")

# Mutation/CNV strip
rbox(ax, 9.60, 0.9, 3.7, 0.65, WHITE, GREEN, lw=1.2, radius=0.15)
ax.text(11.45, 1.22, "Mutation: NLRP1 3.29% · MCL1 amp 72.8%  |  TMB high-risk > low-risk  P=0.021",
        fontsize=6.8, color=GRAY, ha="center")

# Layer labels on right
for ly, ltxt in [(7.00, "CTD"), (5.65, "NCI-60"), (4.40, "PPI"), (3.42, "∩")]:
    ax.text(13.35, ly, ltxt, fontsize=7, color=GREEN, ha="center",
            va="center", fontweight="bold", alpha=0.7)

# ══════════════════════════════════════════════════════════════════
# SECTION 4 – AI DRUG COMBINATION  (x=13.85 → 17.65)
# ══════════════════════════════════════════════════════════════════
S4x, S4y, S4w, S4h = 13.85, 0.6, 3.85, 8.2
section_header(ax, S4x, S4y, S4w, S4h, "④ AI Drug Combination", PURPLE, PURPLE_BG)

# BFReg-NN modules
modules = [
    ("Drug-Target\nGNN", 7.62, "#9B59B6"),
    ("Target-Gene\nDNN", 6.30, "#8E44AD"),
    ("Pyroptosis\nGene GNN", 5.00, "#7D3C98"),
    ("Cox PH\nHead", 3.72, "#6C3483"),
]
for mname, my, mc in modules:
    rbox(ax, 14.10, my - 0.38, 3.35, 0.82, mc, mc, lw=0, radius=0.18, alpha=0.15)
    rbox(ax, 14.10, my - 0.38, 3.35, 0.82, WHITE, mc, lw=1.8, radius=0.18)
    ax.text(15.775, my + 0.03, mname, fontsize=8, color=mc,
            ha="center", va="center", fontweight="bold")

# Arrows between modules
for y_from, y_to in [(7.24, 6.92), (5.92, 5.60), (4.62, 4.32)]:
    ax.annotate("", xy=(15.775, y_to), xytext=(15.775, y_from),
                arrowprops=dict(arrowstyle="-|>", color=PURPLE, lw=1.5, mutation_scale=12),
                zorder=4)

# 741 pairs label
ax.text(15.775, 3.20, "741 Drug Pairs Evaluated",
        fontsize=8.5, color=PURPLE, ha="center", fontweight="bold")

# Top combination box
rbox(ax, 14.10, 1.70, 3.35, 1.30, PURPLE, PURPLE, lw=0, radius=0.2, alpha=0.15)
rbox(ax, 14.10, 1.70, 3.35, 1.30, WHITE, PURPLE, lw=2.5, radius=0.2)
ax.text(15.775, 2.72, "★  Top Drug Combination  #1",
        fontsize=9.5, color=PURPLE, ha="center", fontweight="bold")
ax.text(15.775, 2.44, "Oridonin  +  Afatinib",
        fontsize=12, color=DARK, ha="center", fontweight="bold")
ax.text(15.775, 2.18, "C-index = 0.657",
        fontsize=9, color=PURPLE, ha="center", fontweight="bold")
ax.text(15.775, 1.92, "#2: Osimertinib+Oridonin  0.656  |  #3: Disulfiram+Afatinib  0.656",
        fontsize=6.5, color=GRAY, ha="center")

# Experimental validation
rbox(ax, 14.10, 0.9, 3.35, 0.72, WHITE, PURPLE, lw=1.5, radius=0.15)
ax.text(15.775, 1.27, "Experimental Validation →  A549 · H1975 · PC-9",
        fontsize=7.5, color=PURPLE, ha="center", fontweight="bold")

# ══════════════════════════════════════════════════════════════════
# INTER-SECTION ARROWS
# ══════════════════════════════════════════════════════════════════
for x0, x1, yc, c in [
    (4.50, 4.85, 5.0, ORANGE),
    (9.05, 9.35, 5.0, GREEN),
    (13.55, 13.85, 5.0, PURPLE),
]:
    ax.annotate("",
                xy=(x1, yc), xytext=(x0, yc),
                arrowprops=dict(arrowstyle="-|>", color=c,
                                lw=2.5, mutation_scale=22),
                zorder=6)

# ══════════════════════════════════════════════════════════════════
# FOOTER
# ══════════════════════════════════════════════════════════════════
rbox(ax, 0.3, 0.05, 17.4, 0.42, "#F0F0F0", GRAY, lw=0.5, radius=0.1, alpha=0.9)
ax.text(9.0, 0.26,
        "Journal of Translational Medicine  |  "
        "TCGA-LUAD · GSE72094 · GSE31210 · GSE131907  |  "
        "LASSO-Cox · BFReg-NN · scRNA-seq Validation",
        fontsize=7, color=GRAY, ha="center", va="center")

# ══════════════════════════════════════════════════════════════════
# SAVE
# ══════════════════════════════════════════════════════════════════
np.random.seed(42)  # reproducible UMAP dots

out = ("/Volumes/shenyongshi/生信分析方法归纳/"
       "单细胞+ AI药物 命运推断/"
       "LUAD_Pyroptosis_DrugDiscovery/"
       "15_figures/Graphical_Abstract.png")

plt.savefig(out, dpi=300, bbox_inches="tight",
            facecolor=WHITE, edgecolor="none")
print(f"Saved → {out}")
plt.close()
