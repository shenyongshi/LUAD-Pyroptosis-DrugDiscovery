#!/usr/bin/env python3
"""
05b_drug_targets_corrected.py
=============================
Fix C2: Correct Drug-Target Mapping

Problem: The original 05_drug_screening.R assigned downstream effectors
(e.g., CASP3, BAX, BCL2) as "targets" for drugs that do NOT physically
bind those proteins. This script corrects the mapping by:

1. Querying DGIdb API for validated direct drug-gene interactions
2. Querying Open Targets Platform for drug-target evidence
3. Separating direct targets from downstream effectors
4. Applying curated corrections from DrugBank/literature

Key corrections:
  - Cisplatin: DNA adducts (no direct protein target); mechanistic = DDR pathway
  - EGFR-TKIs: direct target = EGFR only (not CASP3/BAX/BCL2)
  - Etoposide: direct target = TOP2A/TOP2B (not CASP9/BAX/CYCS)
  - Gambogic Acid: direct targets = TXN, BCL2, MCL1 (literature-validated)
"""

import os
import sys
import json
import time
import requests
import pandas as pd
import warnings

warnings.filterwarnings('ignore')

# ============================================================
# Configuration
# ============================================================
PROJ_DIR = "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
OUT_DIR = os.path.join(PROJ_DIR, "05_drug_screening")
os.makedirs(OUT_DIR, exist_ok=True)

# All candidate drugs from original screening
CANDIDATE_DRUGS = [
    "Cisplatin", "Carboplatin", "Oxaliplatin",
    "Pemetrexed", "5-Fluorouracil", "Gemcitabine", "Methotrexate", "Decitabine",
    "Mitoxantrone", "Doxorubicin", "Etoposide", "Irinotecan",
    "Paclitaxel", "Docetaxel",
    "Erlotinib", "Gefitinib", "Afatinib", "Osimertinib",
    "Sorafenib", "Sunitinib", "Crizotinib",
    "Venetoclax", "Navitoclax", "Obatoclax",
    "Disulfiram", "VX-765", "MCC950", "Necrosulfonamide",
    "Gambogic acid", "Curcumin", "Resveratrol", "Berberine",
    "Celastrol", "Triptolide", "Artesunate", "Shikonin",
    "Oridonin", "Wogonin", "Withaferin A", "Sulforaphane", "Piperlongumine",
    "Bortezomib", "Vorinostat", "Panobinostat",
    "Ruxolitinib", "Tofacitinib",
    "Metformin", "Olaparib", "Simvastatin", "Chloroquine",
    "Rapamycin", "Aspirin",
]


# ============================================================
# 1. Curated Direct Target Knowledge Base (DrugBank + Literature)
#    This serves as the ground truth and fallback when APIs fail.
# ============================================================
CURATED_DIRECT_TARGETS = {
    # --- Platinum agents: DNA-damaging, no direct protein target ---
    "Cisplatin": {
        "direct": [
            {"gene": "DNA", "mechanism": "DNA crosslinking (not a protein target)",
             "source": "DrugBank:DB00515", "evidence_score": 1.0}
        ],
        "downstream": ["TP53", "BAX", "BCL2", "CASP3", "CASP9"],
        "note": "Cisplatin forms DNA adducts; downstream apoptosis is indirect"
    },
    "Carboplatin": {
        "direct": [
            {"gene": "DNA", "mechanism": "DNA crosslinking",
             "source": "DrugBank:DB00958", "evidence_score": 1.0}
        ],
        "downstream": ["TP53", "CASP3", "CASP9", "BAX"]
    },
    "Oxaliplatin": {
        "direct": [
            {"gene": "DNA", "mechanism": "DNA crosslinking",
             "source": "DrugBank:DB00526", "evidence_score": 1.0}
        ],
        "downstream": ["BAX", "CASP3", "CASP9", "TP53"]
    },

    # --- Antimetabolites ---
    "Pemetrexed": {
        "direct": [
            {"gene": "TYMS", "mechanism": "Thymidylate synthase inhibitor",
             "source": "DrugBank:DB00642", "evidence_score": 1.0},
            {"gene": "DHFR", "mechanism": "Dihydrofolate reductase inhibitor",
             "source": "DrugBank:DB00642", "evidence_score": 0.9},
            {"gene": "GART", "mechanism": "GAR transformylase inhibitor",
             "source": "DrugBank:DB00642", "evidence_score": 0.8},
        ],
        "downstream": ["TP53", "CASP3", "BAX"]
    },
    "5-Fluorouracil": {
        "direct": [
            {"gene": "TYMS", "mechanism": "Thymidylate synthase inhibitor",
             "source": "DrugBank:DB00544", "evidence_score": 1.0},
        ],
        "downstream": ["TP53", "CASP3", "CASP8", "BAX"]
    },
    "Gemcitabine": {
        "direct": [
            {"gene": "RRM1", "mechanism": "Ribonucleotide reductase M1 inhibitor",
             "source": "DrugBank:DB00441", "evidence_score": 1.0},
            {"gene": "RRM2", "mechanism": "Ribonucleotide reductase M2 inhibitor",
             "source": "DrugBank:DB00441", "evidence_score": 0.9},
        ],
        "downstream": ["CASP3", "CASP9", "BAX", "TP53"]
    },
    "Methotrexate": {
        "direct": [
            {"gene": "DHFR", "mechanism": "Dihydrofolate reductase inhibitor",
             "source": "DrugBank:DB00563", "evidence_score": 1.0},
        ],
        "downstream": ["CASP3", "BAX", "BCL2"]
    },
    "Decitabine": {
        "direct": [
            {"gene": "DNMT1", "mechanism": "DNA methyltransferase 1 inhibitor",
             "source": "DrugBank:DB01169", "evidence_score": 1.0},
            {"gene": "DNMT3A", "mechanism": "DNA methyltransferase 3A inhibitor",
             "source": "DrugBank:DB01169", "evidence_score": 0.8},
            {"gene": "DNMT3B", "mechanism": "DNA methyltransferase 3B inhibitor",
             "source": "DrugBank:DB01169", "evidence_score": 0.8},
        ],
        "downstream": ["CASP1", "GSDMD", "GSDME", "CASP3"]
    },

    # --- Topoisomerase inhibitors ---
    "Mitoxantrone": {
        "direct": [
            {"gene": "TOP2A", "mechanism": "Topoisomerase II alpha inhibitor",
             "source": "DrugBank:DB01204", "evidence_score": 1.0},
            {"gene": "TOP2B", "mechanism": "Topoisomerase II beta inhibitor",
             "source": "DrugBank:DB01204", "evidence_score": 0.95},
        ],
        "downstream": ["BTK", "CASP3", "BAX"]
    },
    "Doxorubicin": {
        "direct": [
            {"gene": "TOP2A", "mechanism": "Topoisomerase II alpha inhibitor",
             "source": "DrugBank:DB00997", "evidence_score": 1.0},
            {"gene": "TOP2B", "mechanism": "Topoisomerase II beta inhibitor",
             "source": "DrugBank:DB00997", "evidence_score": 0.95},
        ],
        "downstream": ["TP53", "BAX", "CASP3"]
    },
    "Etoposide": {
        "direct": [
            {"gene": "TOP2A", "mechanism": "Topoisomerase II alpha poison",
             "source": "DrugBank:DB00773", "evidence_score": 1.0},
            {"gene": "TOP2B", "mechanism": "Topoisomerase II beta poison",
             "source": "DrugBank:DB00773", "evidence_score": 0.95},
        ],
        "downstream": ["TP53", "CASP3", "CASP9", "BAX", "CYCS"],
        "note": "Etoposide traps TOP2-DNA cleavage complex; CASP9/BAX/CYCS are downstream"
    },
    "Irinotecan": {
        "direct": [
            {"gene": "TOP1", "mechanism": "Topoisomerase I inhibitor",
             "source": "DrugBank:DB00762", "evidence_score": 1.0},
        ],
        "downstream": ["TP53", "CASP3", "BAX"]
    },

    # --- Taxanes: tubulin binders ---
    "Paclitaxel": {
        "direct": [
            {"gene": "TUBB", "mechanism": "Beta-tubulin stabilizer",
             "source": "DrugBank:DB01229", "evidence_score": 1.0},
            {"gene": "TUBB1", "mechanism": "Tubulin beta-1 stabilizer",
             "source": "DrugBank:DB01229", "evidence_score": 0.9},
        ],
        "downstream": ["BCL2", "BAX", "CASP3", "CASP8"]
    },
    "Docetaxel": {
        "direct": [
            {"gene": "TUBB", "mechanism": "Beta-tubulin stabilizer",
             "source": "DrugBank:DB01248", "evidence_score": 1.0},
        ],
        "downstream": ["BCL2", "CASP3", "CASP9", "BAX"]
    },

    # --- EGFR-TKIs: direct target = EGFR (and ERBB2 for some) ---
    "Erlotinib": {
        "direct": [
            {"gene": "EGFR", "mechanism": "EGFR tyrosine kinase inhibitor",
             "source": "DrugBank:DB00530", "evidence_score": 1.0},
        ],
        "downstream": ["CASP3", "BAX", "BCL2"],
        "note": "Erlotinib binds EGFR kinase domain; CASP3/BAX/BCL2 are downstream"
    },
    "Gefitinib": {
        "direct": [
            {"gene": "EGFR", "mechanism": "EGFR tyrosine kinase inhibitor",
             "source": "DrugBank:DB00317", "evidence_score": 1.0},
        ],
        "downstream": ["CASP3", "CASP9", "BAX"]
    },
    "Afatinib": {
        "direct": [
            {"gene": "EGFR", "mechanism": "Irreversible pan-ERBB inhibitor",
             "source": "DrugBank:DB08916", "evidence_score": 1.0},
            {"gene": "ERBB2", "mechanism": "HER2 kinase inhibitor",
             "source": "DrugBank:DB08916", "evidence_score": 0.95},
            {"gene": "ERBB4", "mechanism": "HER4 kinase inhibitor",
             "source": "DrugBank:DB08916", "evidence_score": 0.8},
        ],
        "downstream": ["CASP3"]
    },
    "Osimertinib": {
        "direct": [
            {"gene": "EGFR", "mechanism": "Third-gen EGFR-TKI (T790M mutant selective)",
             "source": "DrugBank:DB09330", "evidence_score": 1.0},
        ],
        "downstream": ["CASP3", "CASP9"]
    },

    # --- Multi-target TKIs ---
    "Sorafenib": {
        "direct": [
            {"gene": "BRAF", "mechanism": "RAF kinase inhibitor",
             "source": "DrugBank:DB00398", "evidence_score": 1.0},
            {"gene": "RAF1", "mechanism": "C-RAF kinase inhibitor",
             "source": "DrugBank:DB00398", "evidence_score": 0.95},
            {"gene": "VEGFR2", "mechanism": "VEGFR2 kinase inhibitor",
             "source": "DrugBank:DB00398", "evidence_score": 0.9},
            {"gene": "KIT", "mechanism": "c-KIT kinase inhibitor",
             "source": "DrugBank:DB00398", "evidence_score": 0.85},
            {"gene": "FLT3", "mechanism": "FLT3 kinase inhibitor",
             "source": "DrugBank:DB00398", "evidence_score": 0.8},
        ],
        "downstream": ["MCL1", "BCL2", "CASP3", "CASP9"]
    },
    "Sunitinib": {
        "direct": [
            {"gene": "VEGFR2", "mechanism": "VEGFR2 kinase inhibitor",
             "source": "DrugBank:DB01268", "evidence_score": 1.0},
            {"gene": "PDGFRA", "mechanism": "PDGFRa kinase inhibitor",
             "source": "DrugBank:DB01268", "evidence_score": 0.9},
            {"gene": "KIT", "mechanism": "c-KIT kinase inhibitor",
             "source": "DrugBank:DB01268", "evidence_score": 0.9},
            {"gene": "FLT3", "mechanism": "FLT3 kinase inhibitor",
             "source": "DrugBank:DB01268", "evidence_score": 0.85},
        ],
        "downstream": ["CASP3", "BCL2", "BAX"]
    },
    "Crizotinib": {
        "direct": [
            {"gene": "ALK", "mechanism": "ALK kinase inhibitor",
             "source": "DrugBank:DB08865", "evidence_score": 1.0},
            {"gene": "MET", "mechanism": "c-MET kinase inhibitor",
             "source": "DrugBank:DB08865", "evidence_score": 0.9},
            {"gene": "ROS1", "mechanism": "ROS1 kinase inhibitor",
             "source": "DrugBank:DB08865", "evidence_score": 0.85},
        ],
        "downstream": ["CASP3", "BAX"]
    },

    # --- BCL2 family inhibitors ---
    "Venetoclax": {
        "direct": [
            {"gene": "BCL2", "mechanism": "Selective BCL2 BH3 mimetic",
             "source": "DrugBank:DB11581", "evidence_score": 1.0},
        ],
        "downstream": ["BAX", "CASP3", "CASP9"]
    },
    "Navitoclax": {
        "direct": [
            {"gene": "BCL2", "mechanism": "BCL2/BCL-XL/BCL-W inhibitor",
             "source": "ChEMBL:CHEMBL1091644", "evidence_score": 1.0},
            {"gene": "BCL2L1", "mechanism": "BCL-XL inhibitor",
             "source": "ChEMBL:CHEMBL1091644", "evidence_score": 0.95},
        ],
        "downstream": ["MCL1", "BAX"]
    },
    "Obatoclax": {
        "direct": [
            {"gene": "BCL2", "mechanism": "Pan-BCL2 family inhibitor",
             "source": "ChEMBL:CHEMBL545816", "evidence_score": 0.9},
            {"gene": "MCL1", "mechanism": "MCL1 inhibitor",
             "source": "ChEMBL:CHEMBL545816", "evidence_score": 0.85},
        ],
        "downstream": ["BAK1", "BAX"]
    },

    # --- Inflammasome/Pyroptosis-specific ---
    "Disulfiram": {
        "direct": [
            {"gene": "GSDMD", "mechanism": "Gasdermin D pore formation inhibitor (Cys191)",
             "source": "Hu et al., Science 2020", "evidence_score": 1.0},
            {"gene": "ALDH2", "mechanism": "Aldehyde dehydrogenase inhibitor",
             "source": "DrugBank:DB00822", "evidence_score": 0.9},
        ],
        "downstream": ["CASP1", "NLRP3"]
    },
    "VX-765": {
        "direct": [
            {"gene": "CASP1", "mechanism": "Selective caspase-1 inhibitor",
             "source": "Wannamaker et al., JPET 2007", "evidence_score": 1.0},
        ],
        "downstream": ["IL1B", "IL18"]
    },
    "MCC950": {
        "direct": [
            {"gene": "NLRP3", "mechanism": "Selective NLRP3 inflammasome inhibitor (NACHT domain)",
             "source": "Coll et al., Nature Med 2015", "evidence_score": 1.0},
        ],
        "downstream": ["CASP1", "IL1B"]
    },
    "Necrosulfonamide": {
        "direct": [
            {"gene": "GSDMD", "mechanism": "Gasdermin D inhibitor (Cys191 alkylation)",
             "source": "Rathkey et al., J Biol Chem 2018", "evidence_score": 0.95},
            {"gene": "MLKL", "mechanism": "MLKL oligomerization inhibitor",
             "source": "Sun et al., Cell 2012", "evidence_score": 0.9},
        ],
        "downstream": ["RIPK3"]
    },

    # --- Natural product pyroptosis inducers ---
    "Gambogic acid": {
        "direct": [
            {"gene": "TXN", "mechanism": "Thioredoxin inhibitor (covalent binding)",
             "source": "Zhang et al., Free Radic Biol Med 2014", "evidence_score": 0.95},
            {"gene": "BCL2", "mechanism": "BCL2 BH3 domain binder",
             "source": "Zhai et al., PNAS 2008", "evidence_score": 0.9},
            {"gene": "MCL1", "mechanism": "MCL1 inhibitor",
             "source": "Zhai et al., PNAS 2008", "evidence_score": 0.9},
            {"gene": "TFRC", "mechanism": "Transferrin receptor binder",
             "source": "Kasibhatla et al., Mol Cancer Ther 2005", "evidence_score": 0.85},
        ],
        "downstream": ["CASP3", "HMGB1", "BAX", "CASP9"],
        "note": "GA directly binds TXN/BCL2/MCL1; CASP3 activation is downstream"
    },
    "Curcumin": {
        "direct": [
            {"gene": "NFKB1", "mechanism": "NF-kB p65 inhibitor (IKK binding)",
             "source": "Aggarwal et al., Ann NY Acad Sci 2004", "evidence_score": 0.85},
            {"gene": "COX2", "mechanism": "Cyclooxygenase-2 inhibitor",
             "source": "DrugBank:DB11672", "evidence_score": 0.8},
            {"gene": "STAT3", "mechanism": "STAT3 phosphorylation inhibitor",
             "source": "Bharti et al., Blood 2003", "evidence_score": 0.75},
        ],
        "downstream": ["NLRP3", "CASP1", "IL1B", "TNF"]
    },
    "Resveratrol": {
        "direct": [
            {"gene": "SIRT1", "mechanism": "Sirtuin-1 activator",
             "source": "DrugBank:DB02709", "evidence_score": 0.85},
            {"gene": "COX1", "mechanism": "COX-1 inhibitor",
             "source": "DrugBank:DB02709", "evidence_score": 0.8},
            {"gene": "COX2", "mechanism": "COX-2 inhibitor",
             "source": "DrugBank:DB02709", "evidence_score": 0.8},
        ],
        "downstream": ["CASP3", "CASP9", "BCL2", "BAX", "NLRP3"]
    },
    "Berberine": {
        "direct": [
            {"gene": "AMPK", "mechanism": "AMPK activator (indirect, mitochondrial complex I)",
             "source": "Turner et al., Metabolism 2008", "evidence_score": 0.85},
            {"gene": "KCNH2", "mechanism": "hERG channel blocker",
             "source": "DrugBank:DB04115", "evidence_score": 0.8},
        ],
        "downstream": ["CASP1", "GSDMD", "NLRP3", "IL1B"]
    },
    "Celastrol": {
        "direct": [
            {"gene": "HSP90AA1", "mechanism": "HSP90 inhibitor (C-terminus)",
             "source": "Hieronymus et al., Cancer Cell 2006", "evidence_score": 0.85},
            {"gene": "NFKB1", "mechanism": "NF-kB inhibitor (IKK targeting)",
             "source": "Lee et al., J Biol Chem 2006", "evidence_score": 0.85},
        ],
        "downstream": ["NLRP3", "CASP1", "GSDMD", "TNF"]
    },
    "Triptolide": {
        "direct": [
            {"gene": "ERCC3", "mechanism": "XPB/TFIIH subunit inhibitor (covalent)",
             "source": "Titov et al., Nature Chem Biol 2011", "evidence_score": 1.0},
        ],
        "downstream": ["NFKB1", "TNF", "CASP3", "CASP8"]
    },
    "Artesunate": {
        "direct": [
            {"gene": "PfATP6", "mechanism": "SERCA-type Ca2+-ATPase (antimalarial primary)",
             "source": "DrugBank:DB09274", "evidence_score": 0.9},
        ],
        "downstream": ["GSDME", "CASP3", "BAX", "CASP9"],
        "note": "Anticancer mechanism via iron-dependent ROS; GSDME cleavage is downstream"
    },
    "Shikonin": {
        "direct": [
            {"gene": "PKM2", "mechanism": "Pyruvate kinase M2 inhibitor",
             "source": "Chen et al., Oncogene 2011", "evidence_score": 0.9},
        ],
        "downstream": ["RIPK1", "RIPK3", "GSDMD", "CASP1"]
    },
    "Oridonin": {
        "direct": [
            {"gene": "NLRP3", "mechanism": "NLRP3 NACHT domain binder (Cys279)",
             "source": "He et al., Nat Commun 2018", "evidence_score": 1.0},
        ],
        "downstream": ["CASP1", "GSDMD", "IL1B"]
    },
    "Wogonin": {
        "direct": [
            {"gene": "CDK9", "mechanism": "CDK9 kinase inhibitor",
             "source": "Lucas et al., PLoS One 2015", "evidence_score": 0.8},
        ],
        "downstream": ["CASP3", "CASP9", "BAX", "NLRP3"]
    },
    "Withaferin A": {
        "direct": [
            {"gene": "VIM", "mechanism": "Vimentin binder (Cys328 covalent)",
             "source": "Bargagna-Mohan et al., Chem Biol 2007", "evidence_score": 0.95},
            {"gene": "NFKB1", "mechanism": "NF-kB inhibitor (IKKbeta targeting)",
             "source": "Kaileh et al., J Biol Chem 2007", "evidence_score": 0.85},
        ],
        "downstream": ["NLRP3", "CASP1"]
    },
    "Sulforaphane": {
        "direct": [
            {"gene": "KEAP1", "mechanism": "KEAP1-NRF2 disruptor (Cys151 modification)",
             "source": "DrugBank:DB12729", "evidence_score": 1.0},
            {"gene": "HDAC6", "mechanism": "HDAC6 inhibitor",
             "source": "Myzak et al., FASEB J 2006", "evidence_score": 0.8},
        ],
        "downstream": ["NLRP3", "CASP1", "NFKB1", "IL1B"]
    },
    "Piperlongumine": {
        "direct": [
            {"gene": "GSTP1", "mechanism": "GSTP1 inhibitor (covalent, ROS elevation)",
             "source": "Raj et al., Nature 2011", "evidence_score": 0.9},
        ],
        "downstream": ["CASP3", "BAX", "STAT3"]
    },

    # --- Proteasome/HDAC inhibitors ---
    "Bortezomib": {
        "direct": [
            {"gene": "PSMB5", "mechanism": "20S proteasome beta-5 subunit inhibitor",
             "source": "DrugBank:DB00188", "evidence_score": 1.0},
            {"gene": "PSMB1", "mechanism": "20S proteasome beta-1 subunit inhibitor",
             "source": "DrugBank:DB00188", "evidence_score": 0.8},
        ],
        "downstream": ["CASP3", "CASP8", "CASP9", "BAX", "NFKB1"]
    },
    "Vorinostat": {
        "direct": [
            {"gene": "HDAC1", "mechanism": "HDAC1 inhibitor",
             "source": "DrugBank:DB02546", "evidence_score": 1.0},
            {"gene": "HDAC2", "mechanism": "HDAC2 inhibitor",
             "source": "DrugBank:DB02546", "evidence_score": 0.95},
            {"gene": "HDAC3", "mechanism": "HDAC3 inhibitor",
             "source": "DrugBank:DB02546", "evidence_score": 0.95},
            {"gene": "HDAC6", "mechanism": "HDAC6 inhibitor",
             "source": "DrugBank:DB02546", "evidence_score": 0.9},
        ],
        "downstream": ["CASP3", "BAX", "BCL2", "CASP9"]
    },
    "Panobinostat": {
        "direct": [
            {"gene": "HDAC1", "mechanism": "Pan-HDAC inhibitor",
             "source": "DrugBank:DB06603", "evidence_score": 1.0},
            {"gene": "HDAC2", "mechanism": "HDAC2 inhibitor",
             "source": "DrugBank:DB06603", "evidence_score": 0.95},
            {"gene": "HDAC6", "mechanism": "HDAC6 inhibitor",
             "source": "DrugBank:DB06603", "evidence_score": 0.9},
        ],
        "downstream": ["CASP3", "CASP9", "BAX"]
    },

    # --- JAK/STAT inhibitors ---
    "Ruxolitinib": {
        "direct": [
            {"gene": "JAK1", "mechanism": "JAK1 kinase inhibitor",
             "source": "DrugBank:DB08877", "evidence_score": 1.0},
            {"gene": "JAK2", "mechanism": "JAK2 kinase inhibitor",
             "source": "DrugBank:DB08877", "evidence_score": 1.0},
        ],
        "downstream": ["STAT1", "STAT3", "CASP1"]
    },
    "Tofacitinib": {
        "direct": [
            {"gene": "JAK1", "mechanism": "JAK1 kinase inhibitor",
             "source": "DrugBank:DB08895", "evidence_score": 1.0},
            {"gene": "JAK3", "mechanism": "JAK3 kinase inhibitor",
             "source": "DrugBank:DB08895", "evidence_score": 1.0},
        ],
        "downstream": ["STAT1", "STAT3"]
    },

    # --- Others ---
    "Metformin": {
        "direct": [
            {"gene": "PRKAB1", "mechanism": "AMPK activator (indirect, complex I inhibition)",
             "source": "DrugBank:DB00331", "evidence_score": 0.85},
        ],
        "downstream": ["CASP1", "NLRP3", "IL1B", "GSDMD"]
    },
    "Olaparib": {
        "direct": [
            {"gene": "PARP1", "mechanism": "PARP1 inhibitor (catalytic + trapping)",
             "source": "DrugBank:DB09074", "evidence_score": 1.0},
            {"gene": "PARP2", "mechanism": "PARP2 inhibitor",
             "source": "DrugBank:DB09074", "evidence_score": 0.9},
        ],
        "downstream": ["TP53", "CASP3", "BAX"]
    },
    "Simvastatin": {
        "direct": [
            {"gene": "HMGCR", "mechanism": "HMG-CoA reductase inhibitor",
             "source": "DrugBank:DB00641", "evidence_score": 1.0},
        ],
        "downstream": ["NLRP3", "CASP1", "IL1B"]
    },
    "Chloroquine": {
        "direct": [
            {"gene": "DNA", "mechanism": "DNA intercalator (antimalarial)",
             "source": "DrugBank:DB00608", "evidence_score": 0.7},
        ],
        "downstream": ["CASP3", "GSDME", "BAX"],
        "note": "Anticancer mechanism mainly via autophagy/lysosome inhibition"
    },
    "Rapamycin": {
        "direct": [
            {"gene": "MTOR", "mechanism": "mTORC1 inhibitor (via FKBP12)",
             "source": "DrugBank:DB00877", "evidence_score": 1.0},
            {"gene": "FKBP1A", "mechanism": "FKBP12 binding partner",
             "source": "DrugBank:DB00877", "evidence_score": 0.95},
        ],
        "downstream": ["CASP3", "CASP9", "BAX", "BCL2"]
    },
    "Aspirin": {
        "direct": [
            {"gene": "PTGS1", "mechanism": "COX-1 irreversible inhibitor (Ser530 acetylation)",
             "source": "DrugBank:DB00945", "evidence_score": 1.0},
            {"gene": "PTGS2", "mechanism": "COX-2 inhibitor",
             "source": "DrugBank:DB00945", "evidence_score": 0.9},
        ],
        "downstream": ["NLRP3", "CASP1", "IL1B", "TNF"]
    },
}


# ============================================================
# 2. Query DGIdb API for validation
# ============================================================
def query_dgidb(drug_name: str) -> list:
    """Query DGIdb API for drug-gene interactions."""
    url = "https://dgidb.org/api/v2/interactions.json"
    params = {"drugs": drug_name}
    try:
        resp = requests.get(url, params=params, timeout=20)
        if resp.status_code == 200:
            data = resp.json()
            results = []
            for term in data.get("matchedTerms", []):
                for interaction in term.get("interactions", []):
                    gene = interaction.get("geneName", "")
                    int_type = interaction.get("interactionTypes", [])
                    sources = interaction.get("sources", [])
                    score = interaction.get("score", 0)
                    if gene:
                        results.append({
                            "gene": gene,
                            "interaction_types": int_type,
                            "sources": sources,
                            "dgidb_score": score,
                        })
            return results
    except Exception as e:
        print(f"    [WARN] DGIdb query failed for {drug_name}: {e}")
    return []


# ============================================================
# 3. Query Open Targets for drug-target evidence
# ============================================================
def query_open_targets(drug_name: str) -> list:
    """Query Open Targets Platform for drug-target associations."""
    # Use the GraphQL API
    url = "https://api.platform.opentargets.org/api/v4/graphql"
    query = """
    query DrugSearch($queryString: String!) {
      search(queryString: $queryString, entityNames: ["drug"]) {
        hits {
          id
          name
          entity
          object {
            ... on Drug {
              id
              name
              mechanismsOfAction {
                rows {
                  mechanismOfAction
                  targets {
                    id
                    approvedSymbol
                  }
                }
              }
            }
          }
        }
      }
    }
    """
    try:
        resp = requests.post(url, json={"query": query, "variables": {"queryString": drug_name}},
                             timeout=20)
        if resp.status_code == 200:
            data = resp.json()
            results = []
            hits = data.get("data", {}).get("search", {}).get("hits", [])
            for hit in hits:
                obj = hit.get("object", {})
                if obj:
                    moa = obj.get("mechanismsOfAction", {})
                    if moa:
                        for row in moa.get("rows", []):
                            mechanism = row.get("mechanismOfAction", "")
                            for target in row.get("targets", []):
                                results.append({
                                    "gene": target.get("approvedSymbol", ""),
                                    "mechanism": mechanism,
                                    "source": "Open Targets Platform",
                                })
            return results
    except Exception as e:
        print(f"    [WARN] Open Targets query failed for {drug_name}: {e}")
    return []


# ============================================================
# 4. Build corrected drug-target mapping
# ============================================================
def build_corrected_mapping():
    """Build corrected drug-target mapping combining curated + API data."""
    print("\n" + "=" * 70)
    print("BUILDING CORRECTED DRUG-TARGET MAPPING")
    print("=" * 70)

    all_rows = []
    direct_only_rows = []

    for drug in CANDIDATE_DRUGS:
        print(f"\n--- {drug} ---")

        # Normalize drug name for lookup
        drug_key = drug
        for k in CURATED_DIRECT_TARGETS:
            if k.lower() == drug.lower():
                drug_key = k
                break

        curated = CURATED_DIRECT_TARGETS.get(drug_key, None)

        # Query APIs (with rate limiting)
        print(f"  Querying DGIdb...")
        dgidb_results = query_dgidb(drug)
        time.sleep(0.3)  # rate limit

        print(f"  Querying Open Targets...")
        ot_results = query_open_targets(drug)
        time.sleep(0.3)

        if dgidb_results:
            print(f"    DGIdb: {len(dgidb_results)} interactions found")
        if ot_results:
            print(f"    Open Targets: {len(ot_results)} mechanisms found")

        # Use curated data as primary source
        if curated:
            # Add direct targets
            for target_info in curated["direct"]:
                gene = target_info["gene"]
                row = {
                    "drug": drug,
                    "target_gene": gene,
                    "interaction_type": "direct",
                    "mechanism": target_info.get("mechanism", ""),
                    "source": target_info.get("source", "Curated"),
                    "evidence_score": target_info.get("evidence_score", 0.8),
                    "validated_by_dgidb": _gene_in_dgidb(gene, dgidb_results),
                    "validated_by_opentargets": _gene_in_ot(gene, ot_results),
                }
                all_rows.append(row)
                direct_only_rows.append(row)
                print(f"    DIRECT: {gene} ({target_info.get('mechanism', '')})")

            # Add downstream effectors
            for gene in curated.get("downstream", []):
                row = {
                    "drug": drug,
                    "target_gene": gene,
                    "interaction_type": "downstream",
                    "mechanism": "Downstream effector (not direct binding target)",
                    "source": "Pathway analysis",
                    "evidence_score": 0.3,
                    "validated_by_dgidb": _gene_in_dgidb(gene, dgidb_results),
                    "validated_by_opentargets": _gene_in_ot(gene, ot_results),
                }
                all_rows.append(row)

            if curated.get("note"):
                print(f"    NOTE: {curated['note']}")
        else:
            print(f"    [WARN] No curated data for {drug}; using API results only")
            # Fall back to DGIdb results
            for result in dgidb_results[:5]:  # Top 5
                row = {
                    "drug": drug,
                    "target_gene": result["gene"],
                    "interaction_type": "direct",
                    "mechanism": ", ".join(result.get("interaction_types", [])),
                    "source": "DGIdb",
                    "evidence_score": min(result.get("dgidb_score", 0) / 10.0, 1.0),
                    "validated_by_dgidb": True,
                    "validated_by_opentargets": _gene_in_ot(result["gene"], ot_results),
                }
                all_rows.append(row)
                direct_only_rows.append(row)

    return pd.DataFrame(all_rows), pd.DataFrame(direct_only_rows)


def _gene_in_dgidb(gene: str, dgidb_results: list) -> bool:
    """Check if gene appears in DGIdb results."""
    return any(r["gene"].upper() == gene.upper() for r in dgidb_results)


def _gene_in_ot(gene: str, ot_results: list) -> bool:
    """Check if gene appears in Open Targets results."""
    return any(r["gene"].upper() == gene.upper() for r in ot_results)


# ============================================================
# 5. Summary statistics and comparison with original
# ============================================================
def print_comparison_summary(all_df: pd.DataFrame, direct_df: pd.DataFrame):
    """Print summary comparing original vs corrected mapping."""
    print("\n" + "=" * 70)
    print("COMPARISON: ORIGINAL vs CORRECTED DRUG-TARGET MAPPING")
    print("=" * 70)

    # Key corrections
    corrections = [
        ("Cisplatin", "Original: TP53,BAX,BCL2,CASP3,CASP9 (all listed as targets)",
         "Corrected: DNA (direct); TP53,BAX,BCL2,CASP3,CASP9 (downstream)"),
        ("Erlotinib", "Original: EGFR,CASP3,BAX,BCL2 (all listed as targets)",
         "Corrected: EGFR (direct); CASP3,BAX,BCL2 (downstream)"),
        ("Gefitinib", "Original: EGFR,CASP3,CASP9,BAX (all listed as targets)",
         "Corrected: EGFR (direct); CASP3,CASP9,BAX (downstream)"),
        ("Afatinib", "Original: EGFR,ERBB2,CASP3 (all listed as targets)",
         "Corrected: EGFR,ERBB2,ERBB4 (direct); CASP3 (downstream)"),
        ("Osimertinib", "Original: EGFR,CASP3,CASP9 (all listed as targets)",
         "Corrected: EGFR (direct); CASP3,CASP9 (downstream)"),
        ("Etoposide", "Original: TOP2A,TP53,CASP3,CASP9 (mixed direct+downstream)",
         "Corrected: TOP2A,TOP2B (direct); TP53,CASP3,CASP9,BAX,CYCS (downstream)"),
        ("Gambogic acid", "Original: TXN,MCL1,BCL2,HMGB1 (mostly correct)",
         "Corrected: TXN,BCL2,MCL1,TFRC (direct); CASP3,HMGB1,BAX,CASP9 (downstream)"),
        ("Paclitaxel", "Original: BCL2,BAX,CASP3,CASP8 (all listed as targets)",
         "Corrected: TUBB,TUBB1 (direct); BCL2,BAX,CASP3,CASP8 (downstream)"),
    ]

    for drug, original, corrected in corrections:
        print(f"\n  {drug}:")
        print(f"    {original}")
        print(f"    {corrected}")

    print(f"\n\nTotal drug-target interactions (all): {len(all_df)}")
    print(f"Total direct interactions only: {len(direct_df)}")
    print(f"Unique drugs: {all_df['drug'].nunique()}")
    print(f"Unique direct target genes: {direct_df['target_gene'].nunique()}")

    # API validation stats
    dgidb_validated = all_df[all_df['validated_by_dgidb']].shape[0]
    ot_validated = all_df[all_df['validated_by_opentargets']].shape[0]
    print(f"\nAPI Validation:")
    print(f"  DGIdb validated: {dgidb_validated}/{len(all_df)} interactions")
    print(f"  Open Targets validated: {ot_validated}/{len(all_df)} interactions")


# ============================================================
# MAIN
# ============================================================
def main():
    print("#" * 70)
    print("# FIX C2: CORRECT DRUG-TARGET MAPPING")
    print("# Separating direct targets from downstream effectors")
    print("#" * 70)

    # Build corrected mapping
    all_df, direct_df = build_corrected_mapping()

    # Save outputs
    all_path = os.path.join(OUT_DIR, "drug_targets_corrected.csv")
    all_df.to_csv(all_path, index=False)
    print(f"\nSaved: {all_path}")

    direct_path = os.path.join(OUT_DIR, "drug_targets_direct_only.csv")
    direct_df.to_csv(direct_path, index=False)
    print(f"Saved: {direct_path}")

    # Print comparison
    print_comparison_summary(all_df, direct_df)

    print("\n" + "=" * 70)
    print("FIX C2 COMPLETE: Drug-target mapping corrected")
    print("=" * 70)


if __name__ == "__main__":
    main()
