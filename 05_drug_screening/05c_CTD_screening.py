#!/usr/bin/env python3
"""
05c_CTD_screening.py
====================
CTD (Comparative Toxicogenomics Database) Drug Screening for LUAD Pyroptosis

Replicates the original TNBC paper's CTD drug screening step:
  - The TNBC paper used 9 pyroptosis signature genes to query CTD and found 3804 drugs.
  - We apply the same approach to our LUAD pyroptosis signature genes.

Gene sets:
  - FDR-significant (4 genes):  FADD, CYCS, IL1A, NLRP1
  - StepAIC 6-gene model:       FADD, IL1A, NLRP1, MCL1, DHX33, MLKL
  - Full significant (18 genes): FADD, CYCS, IL1A, NLRP1, PANX1, NFKB2, BAK1, RELA,
                                  MCL1, DHX33, STAT1, MLKL, HMGB1, CASP9, CASP6,
                                  GBP1, DPP9, IL33

Strategy:
  1. Download CTD bulk file (CTD_chem_gene_ixns.tsv.gz, ~40 MB compressed)
     from https://ctdbase.org/reports/CTD_chem_gene_ixns.tsv.gz
  2. Parse and filter for our 18 signature genes (Homo sapiens only)
  3. Supplement with DGIdb v5 GraphQL API for additional drug interactions
  4. Filter for drug-like compounds, build gene-drug matrix

Outputs:
  - ctd_all_interactions.csv       (all chemical-gene interactions)
  - ctd_drug_candidates.csv        (filtered drug-like compounds with gene counts)
  - ctd_gene_drug_matrix.csv       (binary matrix: rows=drugs, cols=genes)
  - ctd_gene_sets_queried.json     (gene set metadata)
"""

import os
import sys
import json
import time
import gzip
import io
import requests
import pandas as pd
import numpy as np
import warnings
from typing import Dict, List, Set
from collections import defaultdict

warnings.filterwarnings('ignore')

# ============================================================
# Configuration
# ============================================================
PROJ_DIR = "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
OUT_DIR = os.path.join(PROJ_DIR, "05_drug_screening")
DATA_DIR = os.path.join(PROJ_DIR, "01_data")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(DATA_DIR, exist_ok=True)

CTD_BULK_URL = "https://ctdbase.org/reports/CTD_chem_gene_ixns.tsv.gz"
CTD_LOCAL_FILE = os.path.join(DATA_DIR, "CTD_chem_gene_ixns.tsv.gz")

# Gene sets
GENES_FDR = ["FADD", "CYCS", "IL1A", "NLRP1"]

GENES_STEPAIC = ["FADD", "IL1A", "NLRP1", "MCL1", "DHX33", "MLKL"]

GENES_FULL_18 = [
    "FADD", "CYCS", "IL1A", "NLRP1", "PANX1", "NFKB2", "BAK1", "RELA",
    "MCL1", "DHX33", "STAT1", "MLKL", "HMGB1", "CASP9", "CASP6",
    "GBP1", "DPP9", "IL33"
]

# Use the full 18-gene set for maximum coverage (same strategy as original paper)
SIGNATURE_GENES = GENES_FULL_18
SIGNATURE_GENES_SET = set(SIGNATURE_GENES)

# Non-drug chemicals to exclude
NON_DRUG_CHEMICALS = {
    "water", "oxygen", "ethanol", "methanol", "acetone", "glucose", "sucrose",
    "sodium chloride", "potassium chloride", "calcium chloride",
    "carbon dioxide", "nitrogen", "hydrogen", "helium", "argon",
    "acetic acid", "sulfuric acid", "hydrochloric acid", "nitric acid",
    "sodium hydroxide", "potassium hydroxide", "ammonia",
    "dimethyl sulfoxide", "formaldehyde", "paraformaldehyde",
    "tween 20", "tween 80", "triton x-100",
    "bovine serum albumin", "fetal bovine serum",
    "phosphate-buffered saline", "tris",
    "edta", "egta", "dtt", "beta-mercaptoethanol",
    "ethidium bromide", "propidium iodide",
    "agarose", "polyacrylamide",
    "mineral oil", "paraffin", "glycerol",
    "iron", "zinc", "copper", "manganese", "magnesium", "calcium",
    "sodium", "potassium", "lithium", "barium", "aluminum",
    "lead", "mercury", "arsenic", "cadmium", "chromium", "nickel",
    "silicon dioxide", "titanium dioxide", "zinc oxide",
    "carbon black", "asbestos",
    "tobacco smoke", "cigarette smoke", "air pollutants",
    "particulate matter", "diesel exhaust", "vehicle emissions",
    "benzo(a)pyrene", "aflatoxin b1",
    "urea", "creatinine", "cholesterol",
    "estradiol", "testosterone", "progesterone", "cortisol",
    "insulin", "glucagon",
    "lipopolysaccharide", "lipopolysaccharides",
    "phorbol 12-myristate 13-acetate",
    "hydrogen peroxide", "superoxide",
    "nitric oxide", "carbon monoxide",
    "adenosine triphosphate", "atp",
    "cycloheximide", "actinomycin d",
    "staurosporine", "thapsigargin", "tunicamycin", "brefeldin a",
}


# ============================================================
# Step 1a: Download and parse CTD bulk file
# ============================================================
def download_ctd_bulk() -> str:
    """Download CTD_chem_gene_ixns.tsv.gz if not already cached."""
    if os.path.exists(CTD_LOCAL_FILE):
        size_mb = os.path.getsize(CTD_LOCAL_FILE) / (1024 * 1024)
        print(f"  CTD bulk file already exists: {CTD_LOCAL_FILE} ({size_mb:.1f} MB)")
        return CTD_LOCAL_FILE

    print(f"  Downloading CTD bulk file from {CTD_BULK_URL}...")
    print(f"  This is ~40 MB and may take a few minutes...")
    try:
        resp = requests.get(CTD_BULK_URL, stream=True, timeout=300)
        resp.raise_for_status()
        total_size = int(resp.headers.get('content-length', 0))
        downloaded = 0
        with open(CTD_LOCAL_FILE, 'wb') as f:
            for chunk in resp.iter_content(chunk_size=1024 * 1024):  # 1 MB chunks
                f.write(chunk)
                downloaded += len(chunk)
                if total_size > 0:
                    pct = downloaded / total_size * 100
                    print(f"    Downloaded: {downloaded / 1024 / 1024:.1f} MB / "
                          f"{total_size / 1024 / 1024:.1f} MB ({pct:.0f}%)",
                          end='\r')
        print(f"\n  Download complete: {CTD_LOCAL_FILE}")
        return CTD_LOCAL_FILE
    except Exception as e:
        print(f"  Download failed: {e}")
        if os.path.exists(CTD_LOCAL_FILE):
            os.remove(CTD_LOCAL_FILE)
        return ""


def parse_ctd_bulk(filepath: str) -> List[dict]:
    """
    Parse CTD_chem_gene_ixns.tsv.gz and extract interactions for our signature genes.

    CTD TSV format (after header comments):
    Column layout:
      0: ChemicalName
      1: ChemicalID (MeSH)
      2: CasRN
      3: GeneSymbol
      4: GeneID
      5: GeneForms
      6: Organism
      7: OrganismID
      8: Interaction
      9: InteractionActions
      10: PubMedIDs
    """
    results = []
    total_lines = 0
    matched_lines = 0

    print(f"  Parsing CTD bulk file for {len(SIGNATURE_GENES)} signature genes...")
    print(f"  Filtering for Homo sapiens (taxon 9606)...")

    try:
        with gzip.open(filepath, 'rt', encoding='utf-8', errors='replace') as f:
            for line in f:
                # Skip comment lines
                if line.startswith('#'):
                    continue

                total_lines += 1

                # Progress indicator every 1M lines
                if total_lines % 1_000_000 == 0:
                    print(f"    Processed {total_lines:,} lines, found {matched_lines} matches...",
                          end='\r')

                fields = line.strip().split('\t')
                if len(fields) < 8:
                    continue

                gene_symbol = fields[3].strip()
                organism_id = fields[7].strip()

                # Filter: must be one of our signature genes AND Homo sapiens
                if gene_symbol not in SIGNATURE_GENES_SET:
                    continue
                if organism_id != "9606":
                    continue

                matched_lines += 1
                results.append({
                    "chemical_name": fields[0].strip(),
                    "chemical_id": fields[1].strip() if len(fields) > 1 else "",
                    "cas_rn": fields[2].strip() if len(fields) > 2 else "",
                    "gene_symbol": gene_symbol,
                    "gene_id": fields[4].strip() if len(fields) > 4 else "",
                    "gene_forms": fields[5].strip() if len(fields) > 5 else "",
                    "organism": fields[6].strip() if len(fields) > 6 else "Homo sapiens",
                    "organism_id": organism_id,
                    "interaction": fields[8].strip() if len(fields) > 8 else "",
                    "interaction_actions": fields[9].strip() if len(fields) > 9 else "",
                    "pubmed_ids": fields[10].strip() if len(fields) > 10 else "",
                    "source": "CTD",
                })

        print(f"\n  CTD bulk parse complete:")
        print(f"    Total lines scanned: {total_lines:,}")
        print(f"    Matching interactions: {matched_lines}")

    except Exception as e:
        print(f"  Error parsing CTD file: {e}")

    return results


# ============================================================
# Step 1b: DGIdb v5 GraphQL API (supplementary source)
# ============================================================
def query_dgidb_v5(gene: str) -> List[dict]:
    """Query DGIdb v5 GraphQL API for drug-gene interactions."""
    url = "https://dgidb.org/api/graphql"
    query = """
    query($genes: [String!]!) {
      genes(names: $genes) {
        nodes {
          name
          conceptId
          interactions {
            drug {
              name
              conceptId
            }
            interactionScore
            interactionTypes {
              type
              directionality
            }
            publications {
              pmid
            }
            sources {
              fullName
            }
          }
        }
      }
    }
    """
    results = []
    try:
        resp = requests.post(
            url,
            json={"query": query, "variables": {"genes": [gene]}},
            timeout=30,
        )
        if resp.status_code == 200:
            data = resp.json()
            nodes = data.get("data", {}).get("genes", {}).get("nodes", [])
            for node in nodes:
                gene_name = node.get("name", gene)
                for ixn in node.get("interactions", []):
                    drug_info = ixn.get("drug", {})
                    drug_name = drug_info.get("name", "")
                    if not drug_name:
                        continue
                    int_types = [
                        t.get("type", "")
                        for t in ixn.get("interactionTypes", [])
                    ]
                    sources = [
                        s.get("fullName", "")
                        for s in ixn.get("sources", [])
                    ]
                    pmids = [
                        str(p.get("pmid", ""))
                        for p in ixn.get("publications", [])
                        if p.get("pmid")
                    ]
                    results.append({
                        "chemical_name": drug_name,
                        "chemical_id": drug_info.get("conceptId", ""),
                        "cas_rn": "",
                        "gene_symbol": gene_name,
                        "gene_id": node.get("conceptId", ""),
                        "gene_forms": "",
                        "organism": "Homo sapiens",
                        "organism_id": "9606",
                        "interaction": ", ".join(int_types) if int_types else "",
                        "interaction_actions": ", ".join(int_types),
                        "pubmed_ids": ", ".join(pmids),
                        "source": "DGIdb",
                        "dgidb_sources": ", ".join(sources),
                    })
    except Exception as e:
        print(f"    DGIdb v5 error for {gene}: {e}")
    return results


def query_all_dgidb(genes: List[str]) -> List[dict]:
    """Query DGIdb for all signature genes."""
    all_results = []
    seen = set()

    for i, gene in enumerate(genes, 1):
        print(f"  [{i}/{len(genes)}] DGIdb query: {gene}...")
        results = query_dgidb_v5(gene)
        for r in results:
            key = (r["chemical_name"].lower(), r["gene_symbol"].upper())
            if key not in seen:
                seen.add(key)
                all_results.append(r)
        print(f"    -> {len(results)} interactions")
        if i < len(genes):
            time.sleep(0.5)

    return all_results


# ============================================================
# Step 2: Filter for drug-like compounds
# ============================================================
def is_drug_like(chemical_name: str) -> bool:
    """Return True if the chemical is likely a drug/therapeutic compound."""
    name_lower = chemical_name.lower().strip()

    if name_lower in NON_DRUG_CHEMICALS:
        return False

    exclude_patterns = [
        "smoke", "pollutant", "dust", "particulate",
        "nanoparticle", "nanotube",
        "pesticide", "herbicide", "insecticide", "fungicide",
        "diesel", "gasoline", "petroleum",
        "radiation", "ultraviolet", "x-ray",
        "sirna", "shrna", "mirna", "antisense",
        "extract",
    ]
    for pattern in exclude_patterns:
        if pattern in name_lower:
            return False

    if len(name_lower) <= 2:
        return False

    class_patterns = [
        "compounds", "derivatives", "analogs", "congeners",
        "family", "class",
    ]
    for pattern in class_patterns:
        if name_lower.endswith(pattern):
            return False

    return True


def filter_drug_candidates(all_interactions: pd.DataFrame) -> pd.DataFrame:
    """Filter interactions to keep only drug-like compounds."""
    mask = all_interactions["chemical_name"].apply(is_drug_like)
    filtered = all_interactions[mask].copy()

    gene_counts = (
        filtered.groupby("chemical_name")["gene_symbol"]
        .nunique()
        .reset_index()
        .rename(columns={"gene_symbol": "n_target_genes"})
    )
    filtered = filtered.merge(gene_counts, on="chemical_name", how="left")
    filtered = filtered.sort_values(
        ["n_target_genes", "chemical_name"],
        ascending=[False, True],
    )
    return filtered


# ============================================================
# Step 3: Build gene-drug interaction matrix
# ============================================================
def build_gene_drug_matrix(interactions: pd.DataFrame) -> pd.DataFrame:
    """Create binary matrix: rows=drugs, columns=signature genes."""
    drugs = sorted(interactions["chemical_name"].unique())
    genes = SIGNATURE_GENES

    matrix = pd.DataFrame(0, index=drugs, columns=genes)
    for _, row in interactions.iterrows():
        drug = row["chemical_name"]
        gene = row["gene_symbol"]
        if gene in genes and drug in matrix.index:
            matrix.loc[drug, gene] = 1

    matrix["total_genes"] = matrix[genes].sum(axis=1)
    matrix = matrix.sort_values("total_genes", ascending=False)
    return matrix


# ============================================================
# Step 4: Summary statistics
# ============================================================
def print_summary(
    all_interactions: pd.DataFrame,
    drug_candidates: pd.DataFrame,
    matrix: pd.DataFrame,
    ctd_count: int,
    dgidb_count: int,
):
    """Print summary statistics matching the original paper's format."""
    print("\n" + "=" * 70)
    print("CTD DRUG SCREENING SUMMARY FOR LUAD PYROPTOSIS")
    print("=" * 70)

    print(f"\nSignature genes queried: {len(SIGNATURE_GENES)}")
    print(f"  FDR-significant (4): {', '.join(GENES_FDR)}")
    print(f"  StepAIC model  (6): {', '.join(GENES_STEPAIC)}")
    print(f"  Full set      (18): {', '.join(GENES_FULL_18)}")

    print(f"\n--- All Chemical-Gene Interactions ---")
    print(f"  Total interactions found: {len(all_interactions)}")
    print(f"  Unique chemicals: {all_interactions['chemical_name'].nunique()}")
    print(f"  Genes with interactions: {all_interactions['gene_symbol'].nunique()}")
    print(f"  From CTD bulk file: {ctd_count}")
    print(f"  From DGIdb (supplementary): {dgidb_count}")

    # Per-gene counts
    print(f"\n  Interactions per gene:")
    gene_counts = (
        all_interactions.groupby("gene_symbol")
        .size()
        .reindex(SIGNATURE_GENES, fill_value=0)
        .sort_values(ascending=False)
    )
    for gene, count in gene_counts.items():
        marker = " *" if gene in GENES_FDR else ""
        print(f"    {gene}: {count} chemicals{marker}")

    # By source
    print(f"\n  By data source:")
    source_counts = all_interactions.groupby("source").size().sort_values(ascending=False)
    for src, count in source_counts.items():
        print(f"    {src}: {count}")

    print(f"\n--- Drug-Like Candidates (Filtered) ---")
    n_unique_drugs = drug_candidates["chemical_name"].nunique()
    print(f"  Unique drug candidates: {n_unique_drugs}")

    multi_gene = drug_candidates[drug_candidates["n_target_genes"] >= 2]
    n_multi = multi_gene["chemical_name"].nunique()
    print(f"  Drugs targeting >= 2 signature genes: {n_multi}")

    multi3 = drug_candidates[drug_candidates["n_target_genes"] >= 3]
    n_multi3 = multi3["chemical_name"].nunique()
    print(f"  Drugs targeting >= 3 signature genes: {n_multi3}")

    multi5 = drug_candidates[drug_candidates["n_target_genes"] >= 5]
    n_multi5 = multi5["chemical_name"].nunique()
    print(f"  Drugs targeting >= 5 signature genes: {n_multi5}")

    # Top multi-gene drugs
    if n_multi > 0:
        top_count = min(30, n_unique_drugs)
        print(f"\n  Top {top_count} drugs by number of target genes:")
        top_drugs = (
            drug_candidates
            .drop_duplicates("chemical_name")
            .nlargest(top_count, "n_target_genes")
        )
        for _, row in top_drugs.iterrows():
            genes_hit = (
                drug_candidates[drug_candidates["chemical_name"] == row["chemical_name"]]
                ["gene_symbol"].unique()
            )
            print(f"    {row['chemical_name']}: {int(row['n_target_genes'])} genes "
                  f"({', '.join(sorted(genes_hit))})")

    # Comparison with original paper
    print(f"\n--- Comparison with Original TNBC Paper ---")
    print(f"  Original TNBC study: 9 genes -> 3804 drugs from CTD")
    print(f"  Our LUAD study:      {len(SIGNATURE_GENES)} genes -> {n_unique_drugs} drug candidates")
    print(f"  (Note: CTD provides all chemical-gene interactions including")
    print(f"   environmental chemicals; our drug count is after filtering)")
    print(f"  Total chemicals before filtering: {all_interactions['chemical_name'].nunique()}")

    print(f"\n  * = FDR-significant gene")


# ============================================================
# MAIN
# ============================================================
def main():
    print("#" * 70)
    print("# 05c: CTD DRUG SCREENING FOR LUAD PYROPTOSIS SIGNATURE GENES")
    print("# Replicating the original paper's CTD screening approach")
    print("#" * 70)

    # --------------------------------------------------------
    # Step 1a: Download and parse CTD bulk file
    # --------------------------------------------------------
    print(f"\n{'=' * 70}")
    print("STEP 1a: CTD Bulk File (CTD_chem_gene_ixns.tsv.gz)")
    print(f"{'=' * 70}")

    ctd_file = download_ctd_bulk()
    ctd_results = []
    if ctd_file:
        ctd_results = parse_ctd_bulk(ctd_file)
    else:
        print("  WARNING: CTD bulk download failed. Will rely on DGIdb only.")

    # --------------------------------------------------------
    # Step 1b: Supplement with DGIdb
    # --------------------------------------------------------
    print(f"\n{'=' * 70}")
    print("STEP 1b: DGIdb Supplementary Query")
    print(f"{'=' * 70}")

    dgidb_results = query_all_dgidb(SIGNATURE_GENES)

    # --------------------------------------------------------
    # Merge and deduplicate
    # --------------------------------------------------------
    print(f"\n{'=' * 70}")
    print("MERGING RESULTS")
    print(f"{'=' * 70}")

    ctd_count = len(ctd_results)
    dgidb_count_raw = len(dgidb_results)

    # Deduplicate across sources by (chemical_name_lower, gene_symbol)
    seen = set()
    merged = []
    for r in ctd_results:
        key = (r["chemical_name"].lower(), r["gene_symbol"].upper())
        if key not in seen:
            seen.add(key)
            merged.append(r)
    for r in dgidb_results:
        key = (r["chemical_name"].lower(), r["gene_symbol"].upper())
        if key not in seen:
            seen.add(key)
            merged.append(r)

    dgidb_added = len(merged) - len([r for r in merged if r.get("source") == "CTD"])
    print(f"  CTD interactions: {ctd_count}")
    print(f"  DGIdb interactions (raw): {dgidb_count_raw}")
    print(f"  After deduplication: {len(merged)} unique (chemical, gene) pairs")

    if not merged:
        print("\nERROR: No interactions found from any source!")
        sys.exit(1)

    all_df = pd.DataFrame(merged)
    all_df["gene_symbol"] = all_df["gene_symbol"].str.upper()
    all_df = all_df[all_df["gene_symbol"].isin(SIGNATURE_GENES_SET)].copy()

    # --------------------------------------------------------
    # Step 2: Filter for drug-like compounds
    # --------------------------------------------------------
    print(f"\n{'=' * 70}")
    print("STEP 2: Filtering for drug-like compounds")
    print(f"{'=' * 70}")

    drug_df = filter_drug_candidates(all_df)
    n_removed = all_df["chemical_name"].nunique() - drug_df["chemical_name"].nunique()
    print(f"  Total unique chemicals: {all_df['chemical_name'].nunique()}")
    print(f"  Removed {n_removed} non-drug chemicals")
    print(f"  Remaining drug candidates: {drug_df['chemical_name'].nunique()}")

    # --------------------------------------------------------
    # Step 3: Build gene-drug interaction matrix
    # --------------------------------------------------------
    print(f"\n{'=' * 70}")
    print("STEP 3: Building gene-drug interaction matrix")
    print(f"{'=' * 70}")

    matrix = build_gene_drug_matrix(drug_df)
    print(f"  Matrix dimensions: {matrix.shape[0]} drugs x {matrix.shape[1] - 1} genes")

    # --------------------------------------------------------
    # Step 4: Save outputs
    # --------------------------------------------------------
    print(f"\n{'=' * 70}")
    print("STEP 4: Saving outputs")
    print(f"{'=' * 70}")

    out_all = os.path.join(OUT_DIR, "ctd_all_interactions.csv")
    all_df.to_csv(out_all, index=False)
    print(f"  Saved: {out_all}")
    print(f"    ({len(all_df)} rows, {all_df['chemical_name'].nunique()} unique chemicals)")

    out_drugs = os.path.join(OUT_DIR, "ctd_drug_candidates.csv")
    drug_df.to_csv(out_drugs, index=False)
    print(f"  Saved: {out_drugs}")
    print(f"    ({len(drug_df)} rows, {drug_df['chemical_name'].nunique()} unique drugs)")

    out_matrix = os.path.join(OUT_DIR, "ctd_gene_drug_matrix.csv")
    matrix.to_csv(out_matrix)
    print(f"  Saved: {out_matrix}")
    print(f"    ({matrix.shape[0]} drugs x {matrix.shape[1]} columns)")

    gene_sets_info = {
        "fdr_significant_4": GENES_FDR,
        "stepaic_6": GENES_STEPAIC,
        "full_18": GENES_FULL_18,
        "queried": SIGNATURE_GENES,
        "ctd_interactions": ctd_count,
        "dgidb_interactions": dgidb_count_raw,
        "total_unique_chemicals": int(all_df["chemical_name"].nunique()),
        "drug_candidates_after_filter": int(drug_df["chemical_name"].nunique()),
    }
    out_genesets = os.path.join(OUT_DIR, "ctd_gene_sets_queried.json")
    with open(out_genesets, 'w') as f:
        json.dump(gene_sets_info, f, indent=2)
    print(f"  Saved: {out_genesets}")

    # --------------------------------------------------------
    # Summary
    # --------------------------------------------------------
    print_summary(all_df, drug_df, matrix, ctd_count, dgidb_added)

    print(f"\n{'=' * 70}")
    print("05c CTD SCREENING COMPLETE")
    print(f"{'=' * 70}")


if __name__ == "__main__":
    main()
