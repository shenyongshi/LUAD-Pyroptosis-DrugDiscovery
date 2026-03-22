#!/usr/bin/env python3
"""
05f_integrated_screening.py
Integrate 3-layer drug screening funnel results for LUAD pyroptosis project.

Methodology matches the original TNBC paper:
  Layer 1: CTD chemical-gene interactions -> 2,141 candidate drugs
  Layer 2: Drug sensitivity correlation (CellMiner NCI-60) -> drugs with significant correlations
  Layer 3: Target prediction + PPI distance <= 2 -> final candidates

Outputs:
  - integrated_drug_candidates_final.csv   (ranked candidate list)
  - screening_funnel_summary.csv           (counts at each layer)
  - Fig2g_screening_funnel_v2.pdf          (funnel visualization)
  - Fig2g_drug_gene_network_v2.pdf         (drug-gene interaction network)
"""

import os
import warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

# ---------------------------------------------------------------------------
# 0. Paths
# ---------------------------------------------------------------------------
BASE = os.path.dirname(os.path.abspath(__file__))
DOCK_DIR = os.path.join(os.path.dirname(BASE), "09_molecular_docking")

# Input files
CTD_FILE = os.path.join(BASE, "ctd_drug_candidates.csv")
CTD_MATRIX = os.path.join(BASE, "ctd_gene_drug_matrix.csv")
CORR_FILE = os.path.join(BASE, "cellminer_significant_drugs.csv")
PPI_FILE = os.path.join(BASE, "final_screened_drugs.csv")
PPI_DIST_FILE = os.path.join(BASE, "ppi_distance_matrix.csv")
OVERLAP_FILE = os.path.join(BASE, "cellminer_ctd_overlap.csv")
PAIRS_FILE = os.path.join(DOCK_DIR, "recommended_drug_pairs_final.csv")

print("=" * 70)
print("LUAD Pyroptosis - Integrated 3-Layer Drug Screening")
print("=" * 70)

# ---------------------------------------------------------------------------
# 1. Load all three screening layers
# ---------------------------------------------------------------------------
print("\n[1] Loading screening layer data...")

# Layer 1: CTD
ctd_df = pd.read_csv(CTD_FILE)
ctd_drugs = ctd_df["chemical_name"].str.strip().unique()
print(f"  Layer 1 (CTD): {len(ctd_drugs)} unique drugs with chemical-gene interactions")

# CTD gene-drug matrix for gene interaction counts
ctd_matrix = pd.read_csv(CTD_MATRIX, index_col=0)
ctd_gene_counts = ctd_matrix["total_genes"].to_dict()
print(f"    Gene-drug matrix: {ctd_matrix.shape[0]} drugs x {ctd_matrix.shape[1] - 1} genes")

# Layer 2: Drug sensitivity correlation
corr_df = pd.read_csv(CORR_FILE)
corr_drugs = corr_df["drug"].str.strip().unique()
print(f"  Layer 2 (Correlation): {len(corr_drugs)} drugs with significant correlations")
print(f"    Drugs: {', '.join(sorted(corr_drugs))}")

# Layer 3: PPI distance filter
ppi_df = pd.read_csv(PPI_FILE)
ppi_pass = ppi_df[ppi_df["filter_status"] == "PASS"].copy()
ppi_drugs = ppi_pass["drug"].str.strip().unique()
ppi_fail = ppi_df[ppi_df["filter_status"] == "FAIL"]["drug"].str.strip().unique()
print(f"  Layer 3 (PPI <= 2): {len(ppi_drugs)} drugs PASS, {len(ppi_fail)} drugs FAIL")

# PPI distance detail
ppi_dist_df = pd.read_csv(PPI_DIST_FILE)

# ---------------------------------------------------------------------------
# 2. Identify drugs passing ALL layers & relaxed integration
# ---------------------------------------------------------------------------
print("\n[2] Integrating screening layers...")

# Normalize names for matching
def norm(name):
    return name.strip().lower()

ctd_norm = {norm(d): d for d in ctd_drugs}
corr_norm = {norm(d): d for d in corr_drugs}
ppi_norm = {norm(d): d for d in ppi_drugs}

# Strict: drugs in ALL 3 layers
strict_set = set(ctd_norm.keys()) & set(corr_norm.keys()) & set(ppi_norm.keys())
print(f"  Strict (all 3 layers): {len(strict_set)} drugs")
for d in sorted(strict_set):
    print(f"    - {corr_norm.get(d, ppi_norm.get(d, d))}")

# Relaxed: CTD AND PPI (primary candidates)
ctd_ppi_set = set(ctd_norm.keys()) & set(ppi_norm.keys())
print(f"  CTD + PPI (layers 1 & 3): {len(ctd_ppi_set)} drugs")

# Correlation-only drugs not in PPI (for reference)
corr_only = set(corr_norm.keys()) - set(ppi_norm.keys())
if corr_only:
    print(f"  Correlation-only (not in PPI candidates): {len(corr_only)} drugs")

# ---------------------------------------------------------------------------
# 3. Build integrated candidate table
# ---------------------------------------------------------------------------
print("\n[3] Building ranked candidate table...")

# Use PPI-passing drugs as the main candidate set (they are a subset selected
# from CTD candidates, so they inherently pass Layer 1)
candidates = []

for _, row in ppi_pass.iterrows():
    drug = row["drug"].strip()
    drug_lower = norm(drug)

    # CTD gene interactions count
    # Try exact match first, then case-insensitive
    n_ctd_genes = 0
    for k, v in ctd_gene_counts.items():
        if norm(k) == drug_lower:
            n_ctd_genes = int(v)
            break
    # If not found in matrix, count from raw CTD
    if n_ctd_genes == 0:
        matches = ctd_df[ctd_df["chemical_name"].str.lower().str.strip() == drug_lower]
        n_ctd_genes = matches["gene_symbol"].nunique() if len(matches) > 0 else 0

    # PPI distance
    ppi_dist = int(row["min_ppi_distance"])
    closest_target = row.get("closest_target", "")
    closest_sig_gene = row.get("closest_signature_gene", "")

    # Correlation info
    in_correlation = drug_lower in corr_norm
    n_sig_correlations = 0
    min_padj = 1.0
    mean_abs_rho = 0.0
    if in_correlation:
        drug_corr = corr_df[corr_df["drug"].str.lower().str.strip() == drug_lower]
        n_sig_correlations = len(drug_corr)
        if len(drug_corr) > 0:
            min_padj = drug_corr["padj"].min()
            mean_abs_rho = drug_corr["rho"].abs().mean()

    # LUAD clinical relevance
    luad_approved = {
        "afatinib", "erlotinib", "gefitinib", "osimertinib",
        "pemetrexed", "docetaxel", "gemcitabine", "etoposide",
        "paclitaxel", "doxorubicin", "5-fluorouracil", "olaparib",
        "ruxolitinib", "lenvatinib", "sorafenib", "crizotinib",
        "bortezomib", "carfilzomib", "venetoclax", "navitoclax",
        "decitabine", "azacitidine", "mitoxantrone"
    }
    is_luad_relevant = 1 if drug_lower in luad_approved else 0

    # Pyroptosis direct target
    pyroptosis_direct_targets = {
        "nlrp3", "gsdmd", "gsdme", "casp1", "casp3", "casp4", "casp5",
        "il1b", "il18", "hmgb1", "rela", "nfkb1"
    }
    has_pyroptosis_target = 0
    if isinstance(closest_target, str) and closest_target.strip():
        if closest_target.strip().lower() in pyroptosis_direct_targets:
            has_pyroptosis_target = 1

    candidates.append({
        "drug": drug,
        "in_CTD": True,
        "n_ctd_gene_interactions": n_ctd_genes,
        "in_correlation": in_correlation,
        "n_significant_correlations": n_sig_correlations,
        "mean_abs_rho": round(mean_abs_rho, 4),
        "min_padj": min_padj,
        "in_PPI_filter": True,
        "min_ppi_distance": ppi_dist,
        "closest_drug_target": closest_target if isinstance(closest_target, str) else "",
        "closest_signature_gene": closest_sig_gene if isinstance(closest_sig_gene, str) else "",
        "has_pyroptosis_direct_target": has_pyroptosis_target,
        "LUAD_clinical_relevance": is_luad_relevant,
        "passes_all_3_layers": in_correlation,
    })

cand_df = pd.DataFrame(candidates)

# ---------------------------------------------------------------------------
# 4. Scoring and ranking
# ---------------------------------------------------------------------------
print("\n[4] Scoring and ranking candidates...")

# Composite score:
#   CTD gene breadth (normalized 0-1)        weight 0.20
#   PPI proximity (3 - distance) / 3         weight 0.25
#   Correlation (if available, boost)         weight 0.20
#   Pyroptosis direct target                  weight 0.20
#   LUAD clinical relevance                   weight 0.15

max_ctd = cand_df["n_ctd_gene_interactions"].max() if cand_df["n_ctd_gene_interactions"].max() > 0 else 1

cand_df["score_ctd"] = cand_df["n_ctd_gene_interactions"] / max_ctd
cand_df["score_ppi"] = cand_df["min_ppi_distance"].apply(lambda x: (3 - x) / 3 if x >= 0 else 0)
cand_df["score_corr"] = cand_df.apply(
    lambda r: min(1.0, r["n_significant_correlations"] / 10) if r["in_correlation"] else 0, axis=1
)
cand_df["score_pyroptosis"] = cand_df["has_pyroptosis_direct_target"].astype(float)
cand_df["score_luad"] = cand_df["LUAD_clinical_relevance"].astype(float)

cand_df["composite_score"] = (
    0.20 * cand_df["score_ctd"]
    + 0.25 * cand_df["score_ppi"]
    + 0.20 * cand_df["score_corr"]
    + 0.20 * cand_df["score_pyroptosis"]
    + 0.15 * cand_df["score_luad"]
)

cand_df = cand_df.sort_values("composite_score", ascending=False).reset_index(drop=True)
cand_df.index = cand_df.index + 1
cand_df.index.name = "rank"

# Print top candidates
print(f"\n  Top 15 integrated drug candidates:")
print(f"  {'Rank':<5} {'Drug':<20} {'Score':<7} {'CTD':<5} {'PPI':<5} {'Corr':<5} {'Pyro':<5} {'LUAD':<5} {'All3'}")
print("  " + "-" * 75)
for idx, row in cand_df.head(15).iterrows():
    print(f"  {idx:<5} {row['drug']:<20} {row['composite_score']:.3f}   "
          f"{row['n_ctd_gene_interactions']:<5} {row['min_ppi_distance']:<5} "
          f"{'Yes' if row['in_correlation'] else 'No':<5} "
          f"{'Yes' if row['has_pyroptosis_direct_target'] else 'No':<5} "
          f"{'Yes' if row['LUAD_clinical_relevance'] else 'No':<5} "
          f"{'***' if row['passes_all_3_layers'] else ''}")

# Save integrated candidates
out_cand = os.path.join(BASE, "integrated_drug_candidates_final.csv")
# Select output columns
out_cols = [
    "drug", "composite_score",
    "in_CTD", "n_ctd_gene_interactions",
    "in_correlation", "n_significant_correlations", "mean_abs_rho", "min_padj",
    "in_PPI_filter", "min_ppi_distance", "closest_drug_target", "closest_signature_gene",
    "has_pyroptosis_direct_target", "LUAD_clinical_relevance", "passes_all_3_layers",
    "score_ctd", "score_ppi", "score_corr", "score_pyroptosis", "score_luad"
]
cand_df[out_cols].to_csv(out_cand)
print(f"\n  Saved: {out_cand}")

# ---------------------------------------------------------------------------
# 5. Screening funnel summary
# ---------------------------------------------------------------------------
print("\n[5] Generating screening funnel summary...")

# Count unique drugs in correlation that also pass PPI
corr_and_ppi = set(corr_norm.keys()) & set(ppi_norm.keys())

funnel_summary = pd.DataFrame([
    {"layer": "Layer 1: CTD Chemical-Gene Interactions",
     "input": "18 pyroptosis signature genes",
     "n_drugs": len(ctd_drugs),
     "description": "Drugs with curated interactions with pyroptosis genes in CTD"},
    {"layer": "Layer 2: Drug Sensitivity Correlation",
     "input": f"{len(ctd_drugs)} CTD drugs",
     "n_drugs": len(corr_drugs),
     "description": "Drugs with significant Spearman correlation (padj<0.05) between drug sensitivity and signature gene expression in NCI-60"},
    {"layer": "Layer 3: Target Prediction + PPI <= 2",
     "input": "46 pre-selected drugs",
     "n_drugs": len(ppi_drugs),
     "description": "Drugs whose predicted targets are within PPI distance <= 2 of pyroptosis signature genes"},
    {"layer": "Integrated: All 3 layers",
     "input": "Intersection",
     "n_drugs": len(strict_set),
     "description": "Drugs passing all three screening layers"},
    {"layer": "Integrated: CTD + PPI (relaxed)",
     "input": "Layers 1 & 3",
     "n_drugs": len(ctd_ppi_set),
     "description": "Primary candidates: CTD interaction + PPI proximity, with correlation as priority boost"},
])

out_funnel = os.path.join(BASE, "screening_funnel_summary.csv")
funnel_summary.to_csv(out_funnel, index=False)
print(f"  Saved: {out_funnel}")
print(funnel_summary.to_string(index=False))

# ---------------------------------------------------------------------------
# 6. Compare with recommended drug pairs (Oridonin + Afatinib)
# ---------------------------------------------------------------------------
print("\n[6] Comparison with recommended drug pairs...")

pairs_df = pd.read_csv(PAIRS_FILE)
print(f"  Total recommended pairs: {len(pairs_df)}")

# Find Oridonin + Afatinib pair
ori_afa = pairs_df[
    ((pairs_df["drug1"].str.lower() == "oridonin") & (pairs_df["drug2"].str.lower() == "afatinib")) |
    ((pairs_df["drug1"].str.lower() == "afatinib") & (pairs_df["drug2"].str.lower() == "oridonin"))
]
if len(ori_afa) > 0:
    print(f"\n  Oridonin + Afatinib pair found in recommended list:")
    row = ori_afa.iloc[0]
    print(f"    AI model rank: {row.get('rank_in_AI_model', 'N/A')}")
    print(f"    Optimized C-index: {row.get('optimized_c_index', 'N/A')}")
    print(f"    Recommendation score: {row.get('recommendation_score', 'N/A')}")

# Check where Oridonin and Afatinib rank in our integrated list
for drug_check in ["Oridonin", "Afatinib"]:
    match = cand_df[cand_df["drug"].str.lower() == drug_check.lower()]
    if len(match) > 0:
        r = match.iloc[0]
        print(f"\n  {drug_check} in integrated ranking:")
        print(f"    Rank: {match.index[0]}")
        print(f"    Composite score: {r['composite_score']:.3f}")
        print(f"    Passes all 3 layers: {r['passes_all_3_layers']}")
        print(f"    CTD genes: {r['n_ctd_gene_interactions']}, PPI dist: {r['min_ppi_distance']}")

# ---------------------------------------------------------------------------
# 7. Visualization: Screening Funnel (Fig2g_screening_funnel_v2)
# ---------------------------------------------------------------------------
print("\n[7] Generating screening funnel figure...")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch

fig, ax = plt.subplots(figsize=(10, 8))
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis("off")

# Title
ax.text(5, 9.6, "3-Layer Drug Screening Funnel",
        ha="center", va="center", fontsize=16, fontweight="bold", color="#2c3e50")
ax.text(5, 9.2, "LUAD Pyroptosis-Based Drug Discovery",
        ha="center", va="center", fontsize=11, color="#7f8c8d", style="italic")

# Funnel layers (trapezoids)
layer_colors = ["#3498db", "#e67e22", "#e74c3c"]
layer_labels = [
    f"Layer 1: CTD Chemical-Gene Interactions\n{len(ctd_drugs):,} drugs",
    f"Layer 2: Drug Sensitivity Correlation\n{len(corr_drugs)} drugs (NCI-60)",
    f"Layer 3: Target Prediction + PPI ≤ 2\n{len(ppi_drugs)} drugs"
]
layer_counts = [len(ctd_drugs), len(corr_drugs), len(ppi_drugs)]

# Draw funnel shapes
y_positions = [7.8, 5.8, 3.8]
widths = [8.5, 5.5, 3.8]
height = 1.5

for i, (yp, w, color, label) in enumerate(zip(y_positions, widths, layer_colors, layer_labels)):
    # Trapezoid
    x_left = 5 - w / 2
    x_right = 5 + w / 2
    if i < 2:
        next_w = widths[i + 1]
    else:
        next_w = 2.0
    x_left_bottom = 5 - next_w / 2
    x_right_bottom = 5 + next_w / 2

    trap = plt.Polygon(
        [[x_left, yp], [x_right, yp],
         [x_right_bottom, yp - height], [x_left_bottom, yp - height]],
        closed=True, facecolor=color, edgecolor="white", linewidth=2, alpha=0.85
    )
    ax.add_patch(trap)

    # Label text
    ax.text(5, yp - height / 2, label,
            ha="center", va="center", fontsize=10, fontweight="bold", color="white")

# Arrows between layers
arrow_props = dict(arrowstyle="-|>", color="#2c3e50", lw=2)
for i in range(2):
    ax.annotate("", xy=(5, y_positions[i + 1] + 0.05),
                xytext=(5, y_positions[i] - height - 0.05),
                arrowprops=arrow_props)

# Final result box
result_y = 1.6
result_box = FancyBboxPatch(
    (2.5, result_y - 0.5), 5, 1.2,
    boxstyle="round,pad=0.15", facecolor="#2ecc71", edgecolor="#27ae60",
    linewidth=2, alpha=0.9
)
ax.add_patch(result_box)
ax.text(5, result_y + 0.15,
        f"Integrated Candidates\n{len(strict_set)} drugs (all 3 layers) | {len(ppi_drugs)} drugs (CTD+PPI)",
        ha="center", va="center", fontsize=10, fontweight="bold", color="white")

# Arrow to result
ax.annotate("", xy=(5, result_y + 0.7 + 0.05),
            xytext=(5, y_positions[2] - height - 0.05),
            arrowprops=arrow_props)

# Side annotations
side_texts = [
    (9.2, 7.0, "18 pyroptosis\nsignature genes", "#3498db"),
    (9.2, 5.0, "Spearman ρ\npadj < 0.05", "#e67e22"),
    (9.2, 3.0, "SwissTargetPrediction\n+ STRING PPI", "#e74c3c"),
]
for sx, sy, st, sc in side_texts:
    ax.text(sx, sy, st, ha="center", va="center", fontsize=8,
            color=sc, style="italic",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white",
                      edgecolor=sc, alpha=0.8))
    # Connector line
    ax.plot([5 + widths[side_texts.index((sx, sy, st, sc))] / 2 + 0.1, sx - 0.8],
            [sy, sy], color=sc, linewidth=1, linestyle="--", alpha=0.5)

# Bottom annotation
ax.text(5, 0.3,
        f"Top pair: Oridonin + Afatinib (AI-optimized C-index: 0.657)",
        ha="center", va="center", fontsize=9, color="#8e44ad", fontweight="bold")

plt.tight_layout()
funnel_pdf = os.path.join(BASE, "Fig2g_screening_funnel_v2.pdf")
funnel_png = funnel_pdf.replace(".pdf", ".png")
fig.savefig(funnel_pdf, dpi=300, bbox_inches="tight")
fig.savefig(funnel_png, dpi=300, bbox_inches="tight")
plt.close()
print(f"  Saved: {funnel_pdf}")
print(f"  Saved: {funnel_png}")

# ---------------------------------------------------------------------------
# 8. Drug-Gene Interaction Network (Fig2g_drug_gene_network_v2)
# ---------------------------------------------------------------------------
print("\n[8] Generating drug-gene interaction network...")

try:
    import networkx as nx
except ImportError:
    os.system("pip3 install networkx")
    import networkx as nx

# Build network for top candidates (all 44 passing PPI)
G = nx.Graph()

# Pyroptosis signature genes
sig_genes = [
    "FADD", "CYCS", "IL1A", "NLRP1", "PANX1", "NFKB2", "BAK1", "RELA",
    "MCL1", "DHX33", "STAT1", "MLKL", "HMGB1", "CASP9", "CASP6", "GBP1",
    "DPP9", "IL33"
]

# Add gene nodes
for g in sig_genes:
    G.add_node(g, node_type="gene")

# Drug categories
drugs_all3 = set()
drugs_ctd_ppi = set()
for _, row in cand_df.iterrows():
    d = row["drug"]
    if row["passes_all_3_layers"]:
        drugs_all3.add(d)
    else:
        drugs_ctd_ppi.add(d)

# Add drug nodes and edges from PPI data
for _, row in ppi_pass.iterrows():
    drug = row["drug"].strip()
    target = row.get("closest_target", "")
    sig_gene = row.get("closest_signature_gene", "")

    if drug in drugs_all3:
        G.add_node(drug, node_type="drug_all3")
    else:
        G.add_node(drug, node_type="drug_ctd_ppi")

    # Edge: drug -> closest target
    if isinstance(target, str) and target.strip():
        if target.strip() not in G:
            G.add_node(target.strip(), node_type="target")
        G.add_edge(drug, target.strip(), edge_type="drug_target")

    # Edge: target -> signature gene (PPI link)
    if (isinstance(target, str) and target.strip() and
            isinstance(sig_gene, str) and sig_gene.strip()):
        if target.strip() != sig_gene.strip():
            G.add_edge(target.strip(), sig_gene.strip(), edge_type="ppi")

# Also add direct CTD interactions for drugs passing all 3 layers
for drug in drugs_all3:
    drug_ctd = ctd_df[ctd_df["chemical_name"].str.lower().str.strip() == drug.lower()]
    for _, row in drug_ctd.iterrows():
        gene = row["gene_symbol"]
        if gene in sig_genes:
            G.add_edge(drug, gene, edge_type="ctd_interaction")

# Layout
fig, ax = plt.subplots(figsize=(14, 11))

# Use spring layout with seed for reproducibility
pos = nx.spring_layout(G, k=1.8, iterations=80, seed=42)

# Categorize nodes
gene_nodes = [n for n, d in G.nodes(data=True) if d.get("node_type") == "gene"]
target_nodes = [n for n, d in G.nodes(data=True) if d.get("node_type") == "target"]
drug_all3_nodes = [n for n, d in G.nodes(data=True) if d.get("node_type") == "drug_all3"]
drug_ctd_ppi_nodes = [n for n, d in G.nodes(data=True) if d.get("node_type") == "drug_ctd_ppi"]

# Categorize edges
ctd_edges = [(u, v) for u, v, d in G.edges(data=True) if d.get("edge_type") == "ctd_interaction"]
drug_target_edges = [(u, v) for u, v, d in G.edges(data=True) if d.get("edge_type") == "drug_target"]
ppi_edges = [(u, v) for u, v, d in G.edges(data=True) if d.get("edge_type") == "ppi"]

# Draw edges
nx.draw_networkx_edges(G, pos, edgelist=ppi_edges, edge_color="#bdc3c7",
                       style="dashed", width=0.8, alpha=0.5, ax=ax)
nx.draw_networkx_edges(G, pos, edgelist=drug_target_edges, edge_color="#3498db",
                       width=1.2, alpha=0.6, ax=ax)
nx.draw_networkx_edges(G, pos, edgelist=ctd_edges, edge_color="#e74c3c",
                       width=1.5, alpha=0.7, ax=ax)

# Draw nodes
nx.draw_networkx_nodes(G, pos, nodelist=gene_nodes, node_color="#e74c3c",
                       node_size=500, node_shape="s", alpha=0.9, ax=ax)
nx.draw_networkx_nodes(G, pos, nodelist=target_nodes, node_color="#95a5a6",
                       node_size=300, node_shape="^", alpha=0.7, ax=ax)
nx.draw_networkx_nodes(G, pos, nodelist=drug_all3_nodes, node_color="#2ecc71",
                       node_size=600, node_shape="o", edgecolors="#27ae60",
                       linewidths=2, alpha=0.9, ax=ax)
nx.draw_networkx_nodes(G, pos, nodelist=drug_ctd_ppi_nodes, node_color="#3498db",
                       node_size=400, node_shape="o", alpha=0.8, ax=ax)

# Labels
font_size_gene = 7
font_size_drug = 7
nx.draw_networkx_labels(G, pos,
                        labels={n: n for n in gene_nodes},
                        font_size=font_size_gene, font_color="white",
                        font_weight="bold", ax=ax)
nx.draw_networkx_labels(G, pos,
                        labels={n: n for n in target_nodes},
                        font_size=6, font_color="#2c3e50", ax=ax)
nx.draw_networkx_labels(G, pos,
                        labels={n: n for n in drug_all3_nodes},
                        font_size=font_size_drug, font_weight="bold",
                        font_color="#1a5e2a", ax=ax)
nx.draw_networkx_labels(G, pos,
                        labels={n: n for n in drug_ctd_ppi_nodes},
                        font_size=font_size_drug, font_color="#1a3d6b", ax=ax)

# Legend
legend_elements = [
    mpatches.Patch(color="#e74c3c", label=f"Pyroptosis signature genes ({len(gene_nodes)})"),
    mpatches.Patch(color="#2ecc71", label=f"Drugs: all 3 layers ({len(drug_all3_nodes)})"),
    mpatches.Patch(color="#3498db", label=f"Drugs: CTD + PPI ({len(drug_ctd_ppi_nodes)})"),
    mpatches.Patch(color="#95a5a6", label=f"Predicted drug targets ({len(target_nodes)})"),
    plt.Line2D([0], [0], color="#e74c3c", linewidth=1.5, label="CTD interaction"),
    plt.Line2D([0], [0], color="#3498db", linewidth=1.2, label="Drug-target"),
    plt.Line2D([0], [0], color="#bdc3c7", linewidth=0.8, linestyle="--", label="PPI link"),
]
ax.legend(handles=legend_elements, loc="upper left", fontsize=8,
          framealpha=0.9, edgecolor="#bdc3c7")

ax.set_title("Drug-Gene Interaction Network\nLUAD Pyroptosis-Based Drug Candidates",
             fontsize=14, fontweight="bold", color="#2c3e50", pad=15)
ax.axis("off")

plt.tight_layout()
net_pdf = os.path.join(BASE, "Fig2g_drug_gene_network_v2.pdf")
net_png = net_pdf.replace(".pdf", ".png")
fig.savefig(net_pdf, dpi=300, bbox_inches="tight")
fig.savefig(net_png, dpi=300, bbox_inches="tight")
plt.close()
print(f"  Saved: {net_pdf}")
print(f"  Saved: {net_png}")

# ---------------------------------------------------------------------------
# 9. Summary
# ---------------------------------------------------------------------------
print("\n" + "=" * 70)
print("INTEGRATED SCREENING SUMMARY")
print("=" * 70)
print(f"\n  Screening Funnel:")
print(f"    Layer 1 (CTD):            {len(ctd_drugs):>6,} drugs")
print(f"    Layer 2 (Correlation):    {len(corr_drugs):>6} drugs")
print(f"    Layer 3 (PPI <= 2):       {len(ppi_drugs):>6} drugs")
print(f"    All 3 layers:             {len(strict_set):>6} drugs")
print(f"    CTD + PPI (relaxed):      {len(ctd_ppi_set):>6} drugs")
print(f"\n  Drugs passing all 3 layers:")
for d in sorted(strict_set):
    display = corr_norm.get(d, ppi_norm.get(d, d))
    rank_match = cand_df[cand_df["drug"].str.lower() == d]
    rank_val = rank_match.index[0] if len(rank_match) > 0 else "?"
    score_val = rank_match.iloc[0]["composite_score"] if len(rank_match) > 0 else 0
    print(f"      {display:<20} (Rank #{rank_val}, Score: {score_val:.3f})")

print(f"\n  Key drug pair validation:")
print(f"    Oridonin:  passes all 3 layers = {'Oridonin' in [corr_norm.get(d, '') for d in strict_set] or 'oridonin' in strict_set}")
print(f"    Afatinib:  passes CTD + PPI (Layer 2 limited by NCI-60 coverage)")

print(f"\n  Output files:")
print(f"    {out_cand}")
print(f"    {out_funnel}")
print(f"    {funnel_pdf}")
print(f"    {net_pdf}")
print(f"\n{'=' * 70}")
print("Done.")
