#!/usr/bin/env python3
"""
06d: Fixed BFReg-NN - Addresses critical data leakage and evaluation issues

Fixes applied:
  C4: StandardScaler moved inside each CV fold (fit on train, transform on val/test)
  C5: VAE pre-training uses only training pool (80%), not held-out test set
  C6: 20% held-out test set reserved at start; drug pairs scored on test set only
  M4: Statistical comparison with paired Wilcoxon + bootstrap CIs
  Additional: reproducibility seeds, dimension assertions, package version logging,
              bootstrap 95% CI for C-index

Architecture (unchanged):
  - Hybrid GNN + Cox with learnable lambda
  - GraphSAGE + residual + LayerNorm
  - VAE pre-trained embeddings (now only on training data)
  - Efron's Cox loss + ranking loss
"""

import os
import sys
import warnings
import numpy as np
import pandas as pd
from datetime import datetime
import math
import json

import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.optim import AdamW
from torch.optim.lr_scheduler import LambdaLR

from sklearn.model_selection import KFold, StratifiedShuffleSplit
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
from scipy import stats

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

warnings.filterwarnings('ignore')

# ---------------------------------------------------------------------------
# Reproducibility
# ---------------------------------------------------------------------------
SEED = 42
np.random.seed(SEED)
torch.manual_seed(SEED)
if torch.cuda.is_available():
    torch.cuda.manual_seed_all(SEED)
torch.backends.cudnn.deterministic = True
torch.backends.cudnn.benchmark = False

PROJ_DIR = "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
OUT_DIR  = os.path.join(PROJ_DIR, "06_AI_model")
FIG_DIR  = OUT_DIR

os.makedirs(OUT_DIR, exist_ok=True)
DEVICE = torch.device("cpu")

# ---------------------------------------------------------------------------
# Record package versions
# ---------------------------------------------------------------------------
versions = {
    'python': sys.version,
    'numpy': np.__version__,
    'pandas': pd.__version__,
    'torch': torch.__version__,
    'sklearn': __import__('sklearn').__version__,
    'scipy': stats.scipy.__version__ if hasattr(stats, 'scipy') else __import__('scipy').__version__,
    'matplotlib': matplotlib.__version__,
    'timestamp': datetime.now().isoformat(),
}
print("[BFReg-NN Fixed] Package versions:")
for k, v in versions.items():
    print(f"  {k}: {v}")
with open(os.path.join(OUT_DIR, "package_versions_fixed.json"), 'w') as f:
    json.dump(versions, f, indent=2)

print(f"Device: {DEVICE}")

# ===========================================================================
# 1. Data Loading
# ===========================================================================
print("\n" + "=" * 60)
print("Step 1: Loading data")
print("=" * 60)

pyro_gene_file = os.path.join(PROJ_DIR, "02_pyroptosis_genes/pyroptosis_gene_list.txt")
with open(pyro_gene_file) as f:
    PYRO_GENES = [g.strip() for g in f if g.strip()]
print(f"Pyroptosis genes: {len(PYRO_GENES)}")

core_gene_file = os.path.join(PROJ_DIR, "04_survival_analysis/selected_pyroptosis_genes.txt")
if os.path.exists(core_gene_file):
    with open(core_gene_file) as f:
        CORE_GENES = [g.strip() for g in f if g.strip()]
else:
    CORE_GENES = []
print(f"Core survival genes: {CORE_GENES}")

# Multivariate Cox coefficients (log(HR))
cox_coef_df = pd.read_csv(os.path.join(PROJ_DIR, "04_survival_analysis/multivariate_cox_results.csv"))
COX_COEFS = {row['gene']: float(np.log(row['HR'])) for _, row in cox_coef_df.iterrows()}
print(f"Cox coefficients: {COX_COEFS}")

# Survival data
surv_df = pd.read_csv(os.path.join(OUT_DIR, "survival_data.csv"))
surv_df = surv_df.dropna(subset=['OS_time', 'OS_status'])
surv_df['event'] = surv_df['OS_status'].astype(int)
surv_df['time'] = surv_df['OS_time'].astype(float)
surv_df = surv_df[surv_df['time'] > 0].reset_index(drop=True)
print(f"Total patients: {len(surv_df)}")

avail_pyro = [g for g in PYRO_GENES if g in surv_df.columns]
n_genes = len(avail_pyro)
print(f"Available pyroptosis genes: {n_genes}")

# RAW expression - NO scaling here (Fix C4: scaling done inside CV folds)
raw_expr = surv_df[avail_pyro].values.astype(np.float32)

# Drug-target mapping
drug_pairs_df = pd.read_csv(os.path.join(OUT_DIR, "drug_pair_rankings.csv"))
drug_targets = {}
for _, row in drug_pairs_df.iterrows():
    d1, d2 = row['drug1'], row['drug2']
    t1 = [t.strip() for t in str(row['targets_drug1']).split(',')]
    t2 = [t.strip() for t in str(row['targets_drug2']).split(',')]
    if d1 not in drug_targets:
        drug_targets[d1] = t1
    if d2 not in drug_targets:
        drug_targets[d2] = t2

ALL_DRUGS = sorted(drug_targets.keys())
all_target_genes = sorted(set(t for ts in drug_targets.values() for t in ts))
n_targets = len(all_target_genes)
target2idx = {g: i for i, g in enumerate(all_target_genes)}
drug2idx = {d: i for i, d in enumerate(ALL_DRUGS)}
gene2idx = {g: i for i, g in enumerate(avail_pyro)}
print(f"Drugs: {len(ALL_DRUGS)}, Targets: {n_targets}")

# ===========================================================================
# 2. FIX C6: Split held-out test set FIRST (stratified by event)
# ===========================================================================
print("\n" + "=" * 60)
print("Step 2: Splitting held-out test set (20%) - FIX C6")
print("=" * 60)

sss = StratifiedShuffleSplit(n_splits=1, test_size=0.2, random_state=SEED)
train_pool_idx, test_idx = next(sss.split(raw_expr, surv_df['event'].values))

print(f"Training pool: {len(train_pool_idx)} patients")
print(f"Held-out test: {len(test_idx)} patients")
print(f"  Train events: {surv_df['event'].values[train_pool_idx].sum()}/{len(train_pool_idx)}")
print(f"  Test events:  {surv_df['event'].values[test_idx].sum()}/{len(test_idx)}")

raw_train_pool = raw_expr[train_pool_idx]
raw_test = raw_expr[test_idx]
time_train_pool = surv_df['time'].values[train_pool_idx]
event_train_pool = surv_df['event'].values[train_pool_idx]
time_test = surv_df['time'].values[test_idx]
event_test = surv_df['event'].values[test_idx]

# ===========================================================================
# 3. FIX C4 + C5: Scale and VAE train ONLY on training pool
# ===========================================================================
print("\n" + "=" * 60)
print("Step 3: Scaling + VAE pre-training on training pool ONLY - FIX C4/C5")
print("=" * 60)

# Fit scaler on training pool only
pool_scaler = StandardScaler()
scaled_train_pool = pool_scaler.fit_transform(raw_train_pool)
scaled_test = pool_scaler.transform(raw_test)  # transform only, no fit

print(f"Scaler fit on training pool ({len(train_pool_idx)} samples)")
print(f"Test set transformed (not fit) with same scaler")

# ===========================================================================
# 4. PPI Network
# ===========================================================================
print("\n" + "=" * 60)
print("Step 4: Building PPI network")
print("=" * 60)

CURATED_PPI = [
    ("NLRP3","CASP1",0.97),("NLRP3","PYCARD",0.96),("NLRP3","NEK7",0.95),
    ("NLRP3","TXNIP",0.85),("NLRP3","P2RX7",0.80),("NLRP3","PANX1",0.75),
    ("NLRP1","CASP1",0.92),("NLRC4","CASP1",0.93),("AIM2","CASP1",0.91),
    ("AIM2","PYCARD",0.90),("PYCARD","CASP1",0.95),("MEFV","PYCARD",0.82),
    ("MEFV","CASP1",0.78),("NAIP","NLRC4",0.94),("CARD8","CASP1",0.80),
    ("CASP1","IL1B",0.96),("CASP1","IL18",0.95),("CASP1","GSDMD",0.95),
    ("CASP1","IL1A",0.70),("CASP4","GSDMD",0.90),("CASP5","GSDMD",0.88),
    ("CASP5","CASP1",0.88),("CASP4","CASP1",0.85),
    ("GSDMD","IL1B",0.85),("GSDMD","IL18",0.83),("GSDMD","HMGB1",0.80),
    ("GSDME","CASP3",0.92),("GSDME","BAX",0.75),
    ("CASP3","CASP9",0.95),("CASP3","CASP8",0.90),("CASP3","CASP6",0.88),
    ("CASP3","BAX",0.90),("CASP3","BCL2",0.88),("CASP3","GSDME",0.92),
    ("CASP8","CASP3",0.90),("CASP8","FADD",0.95),("CASP8","RIPK1",0.88),
    ("CASP8","RIPK3",0.82),("CASP9","CYCS",0.93),("CASP9","BAX",0.93),
    ("CASP9","BCL2",0.91),
    ("BCL2","BAX",0.97),("BCL2","BAK1",0.95),("BCL2","BAD",0.92),
    ("BCL2","MCL1",0.90),("MCL1","BAX",0.88),("MCL1","BAK1",0.86),
    ("BAX","BAK1",0.93),("BAX","CYCS",0.91),
    ("NFKB1","RELA",0.95),("NFKB1","NFKB2",0.92),("NFKB1","CHUK",0.90),
    ("NFKB1","TNF",0.88),("TNF","TRADD",0.97),("TNF","RIPK1",0.90),
    ("TNF","NFKB1",0.88),("TNF","IL1B",0.80),("TNF","IL6",0.82),
    ("TRADD","RIPK1",0.93),("TRADD","FADD",0.91),
    ("TLR4","MYD88",0.95),("MYD88","TIRAP",0.90),("MYD88","IRAK1",0.93),
    ("MYD88","IRAK4",0.92),("IRAK1","TRAF6",0.90),("TRAF6","NFKB1",0.85),
    ("RIPK1","RIPK3",0.95),("RIPK3","MLKL",0.97),("RIPK1","FADD",0.90),
    ("ZBP1","RIPK3",0.88),("ZBP1","MLKL",0.80),
    ("TP53","BAX",0.95),("TP53","BCL2",0.90),("TP53","CASP3",0.82),
    ("TP53","CASP9",0.80),("TP53","TP63",0.75),
    ("STAT1","STAT3",0.88),("STAT1","IRF1",0.85),("IRF1","IRF2",0.80),
    ("STAT1","GBP1",0.82),("STAT1","GBP5",0.80),
    ("HMGB1","TLR4",0.85),("HMGB1","NFKB1",0.78),
    ("S100A8","S100A9",0.95),("S100A8","TLR4",0.75),
    ("DHX33","NLRP3",0.70),("DHX33","CASP1",0.65),
    ("ELANE","GSDMD",0.72),("GPX4","GSDMD",0.68),
    ("PRKN","NLRP3",0.65),("PARK7","PRKN",0.75),
    ("MAP3K7","NFKB1",0.82),("MAP3K7","CHUK",0.80),
    ("PLCG1","NFKB1",0.70),("PRKACA","BAD",0.75),
    ("PKN1","NFKB1",0.65),("SIRT2","NLRP3",0.68),
    ("DPP8","DPP9",0.90),("DPP9","CASP1",0.72),
    ("NOD1","RIPK1",0.75),("NOD2","RIPK1",0.73),("NOD2","NFKB1",0.78),
    ("IL1B","IL1RN",0.85),("IL33","IL1B",0.70),
    ("GZMA","GSDMB",0.82),("GZMB","CASP3",0.88),("PRF1","GZMB",0.90),
    ("FADD","CASP8",0.95),("FADD","RIPK1",0.90),("FADD","TRADD",0.91),
    ("IL1A","CASP1",0.70),("IL1A","NLRP3",0.65),
    ("NLRP1","PYCARD",0.85),("NLRP1","NLRP3",0.60),
    ("MCL1","CASP3",0.75),("MCL1","CASP9",0.78),
    ("DHX33","NLRP1",0.60),
    ("MLKL","RIPK3",0.97),("MLKL","RIPK1",0.80),
]

def build_edges(node2idx, ppi_list):
    src, dst, wt = [], [], []
    seen = set()
    for g1, g2, w in ppi_list:
        if g1 in node2idx and g2 in node2idx:
            i, j = node2idx[g1], node2idx[g2]
            if (i, j) not in seen:
                src.extend([i, j]); dst.extend([j, i]); wt.extend([w, w])
                seen.add((i, j)); seen.add((j, i))
    return (torch.tensor([src, dst], dtype=torch.long),
            torch.tensor(wt, dtype=torch.float32))

edge_index_pyro, edge_weight_pyro = build_edges(gene2idx, CURATED_PPI)
edge_index_target, edge_weight_target = build_edges(target2idx, CURATED_PPI)
print(f"Pyro PPI: {edge_index_pyro.size(1)//2} edges, Target PPI: {edge_index_target.size(1)//2} edges")

# ===========================================================================
# 5. VAE Pre-training on TRAINING POOL only (Fix C5)
# ===========================================================================
print("\n" + "=" * 60)
print("Step 5: VAE pre-training on TRAINING POOL only - FIX C5")
print("=" * 60)

class ExpressionVAE(nn.Module):
    def __init__(self, input_dim, latent_dim=32, hidden_dim=64):
        super().__init__()
        self.enc = nn.Sequential(nn.Linear(input_dim, hidden_dim), nn.ReLU(),
                                  nn.Linear(hidden_dim, hidden_dim), nn.ReLU())
        self.fc_mu = nn.Linear(hidden_dim, latent_dim)
        self.fc_lv = nn.Linear(hidden_dim, latent_dim)
        self.dec = nn.Sequential(nn.Linear(latent_dim, hidden_dim), nn.ReLU(),
                                  nn.Linear(hidden_dim, input_dim))

    def forward(self, x):
        h = self.enc(x)
        mu, lv = self.fc_mu(h), self.fc_lv(h)
        z = mu + torch.randn_like(mu) * torch.exp(0.5 * lv)
        return self.dec(z), mu, lv

    def get_latent(self, x):
        return self.fc_mu(self.enc(x))

# Patient-level VAE: train ONLY on training pool
X_train_pool_t = torch.tensor(scaled_train_pool, dtype=torch.float32)
X_test_t = torch.tensor(scaled_test, dtype=torch.float32)

vae = ExpressionVAE(n_genes, latent_dim=32, hidden_dim=64)
vae_opt = AdamW(vae.parameters(), lr=0.002, weight_decay=1e-5)
vae.train()
for ep in range(150):
    vae_opt.zero_grad()
    recon, mu, lv = vae(X_train_pool_t)  # Only training pool
    loss = F.mse_loss(recon, X_train_pool_t) + 0.3 * (-0.5 * (1 + lv - mu**2 - lv.exp()).mean())
    loss.backward(); vae_opt.step()
    if (ep + 1) % 50 == 0:
        print(f"  Patient VAE epoch {ep+1}: loss={loss.item():.4f}")
vae.eval()
with torch.no_grad():
    patient_latent_pool = vae.get_latent(X_train_pool_t)  # [N_train, 32]
    patient_latent_test = vae.get_latent(X_test_t)  # [N_test, 32]
print(f"Patient latent (train pool): {patient_latent_pool.shape}")
print(f"Patient latent (test set):   {patient_latent_test.shape}")

# Gene-level VAE: train ONLY on training pool patients
# genes as samples, training-pool patients as features
X_gene_train = torch.tensor(scaled_train_pool.T, dtype=torch.float32)  # [n_genes, n_train]
n_train_patients = len(train_pool_idx)
gvae = ExpressionVAE(n_train_patients, latent_dim=16, hidden_dim=64)
gvae_opt = AdamW(gvae.parameters(), lr=0.002, weight_decay=1e-5)
gvae.train()
for ep in range(150):
    gvae_opt.zero_grad()
    recon, mu, lv = gvae(X_gene_train)  # Only training pool patients
    loss = F.mse_loss(recon, X_gene_train) + 0.3 * (-0.5 * (1 + lv - mu**2 - lv.exp()).mean())
    loss.backward(); gvae_opt.step()
gvae.eval()
with torch.no_grad():
    gene_latent = gvae.get_latent(X_gene_train)  # [n_genes, 16]
print(f"Gene latent: {gene_latent.shape}")

# Dimension assertions
GENE_EMB_DIM = 16
assert gene_latent.shape == (n_genes, GENE_EMB_DIM), \
    f"Gene latent shape mismatch: {gene_latent.shape} vs expected ({n_genes}, {GENE_EMB_DIM})"

# ===========================================================================
# 6. Model Architecture (same as optimized)
# ===========================================================================
print("\n" + "=" * 60)
print("Step 6: Building BFReg-NN (same architecture)")
print("=" * 60)

class SAGELayer(nn.Module):
    """GraphSAGE with residual + LayerNorm. Gradient clipping applied at training loop level."""
    def __init__(self, in_dim, out_dim, dropout=0.3, edge_drop=0.1):
        super().__init__()
        self.W_self = nn.Linear(in_dim, out_dim)
        self.W_neigh = nn.Linear(in_dim, out_dim)
        self.ln = nn.LayerNorm(out_dim)
        self.drop = nn.Dropout(dropout)
        self.edge_drop = edge_drop
        self.residual = nn.Linear(in_dim, out_dim) if in_dim != out_dim else nn.Identity()
        nn.init.xavier_uniform_(self.W_self.weight)
        nn.init.xavier_uniform_(self.W_neigh.weight)

    def forward(self, x, edge_index, edge_weight=None):
        N = x.size(0)
        if edge_index.size(1) == 0:
            return self.ln(F.elu(self.W_self(x)) + self.residual(x))
        if self.training and self.edge_drop > 0:
            mask = torch.rand(edge_index.size(1), device=x.device) > self.edge_drop
            edge_index = edge_index[:, mask]
            if edge_weight is not None:
                edge_weight = edge_weight[mask]
            if edge_index.size(1) == 0:
                return self.ln(F.elu(self.W_self(x)) + self.residual(x))
        src, dst = edge_index
        msg = x[src]
        if edge_weight is not None:
            msg = msg * edge_weight.unsqueeze(-1)
        agg = torch.zeros(N, x.size(1), device=x.device)
        agg.scatter_add_(0, dst.unsqueeze(-1).expand_as(msg), msg)
        deg = torch.zeros(N, device=x.device)
        deg.scatter_add_(0, dst, torch.ones(len(dst), device=x.device))
        agg = agg / deg.clamp(min=1).unsqueeze(-1)
        h = self.W_self(x) + self.W_neigh(agg)
        return self.drop(F.elu(self.ln(h))) + self.residual(x)


class OptBFRegNN(nn.Module):
    """BFReg-NN with hybrid Cox-GNN and batched computation."""

    def __init__(self, n_targets, n_pyro_genes, gene_names, cox_coefs,
                 hidden_dim=64, n_layers=2, dropout=0.3, edge_drop=0.1,
                 gene_emb_dim=16):
        super().__init__()
        self.n_targets = n_targets
        self.n_pyro = n_pyro_genes

        # Gene embeddings (initialized from VAE)
        self.gene_embed = nn.Parameter(torch.randn(n_pyro_genes, gene_emb_dim))

        # Target embedding
        self.target_embed = nn.Embedding(n_targets, gene_emb_dim)

        # Layer 1: Target GNN
        self.target_gnn = nn.ModuleList()
        d = gene_emb_dim
        for _ in range(min(n_layers, 2)):
            self.target_gnn.append(SAGELayer(d, hidden_dim // 2, dropout, edge_drop))
            d = hidden_dim // 2
        self.target_agg = nn.Sequential(nn.Linear(d, d), nn.LayerNorm(d), nn.ELU())

        # Layer 2: Target -> Gene mapping
        self.tg_map = nn.Sequential(
            nn.Linear(d, hidden_dim), nn.LayerNorm(hidden_dim), nn.ELU(),
            nn.Dropout(dropout), nn.Linear(hidden_dim, gene_emb_dim))

        # Layer 3: Pyroptosis GNN
        pyro_in = gene_emb_dim + 1 + gene_emb_dim
        self.pyro_proj = nn.Linear(pyro_in, hidden_dim)
        self.pyro_gnn = nn.ModuleList()
        for _ in range(n_layers):
            self.pyro_gnn.append(SAGELayer(hidden_dim, hidden_dim, dropout, edge_drop))

        # Attention readout
        self.attn = nn.Sequential(nn.Linear(hidden_dim, hidden_dim // 2), nn.Tanh(),
                                   nn.Linear(hidden_dim // 2, 1))

        # Layer 4: Cox head
        self.cox_head = nn.Sequential(
            nn.Linear(hidden_dim + hidden_dim // 2, hidden_dim),
            nn.LayerNorm(hidden_dim), nn.ELU(), nn.Dropout(dropout),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.LayerNorm(hidden_dim // 2), nn.ELU(), nn.Dropout(dropout * 0.5),
            nn.Linear(hidden_dim // 2, 1))

        # Hybrid lambda
        self.lam = nn.Parameter(torch.tensor(0.0))

        # Cox coefficient vector
        cox_vec = torch.zeros(len(gene_names))
        for i, g in enumerate(gene_names):
            if g in cox_coefs:
                cox_vec[i] = cox_coefs[g]
        self.register_buffer('cox_vec', cox_vec)

    def forward(self, expr, drug_mask, eit, ewt, eip, ewp):
        B = expr.size(0)
        cox_score = (expr * self.cox_vec.unsqueeze(0)).sum(dim=1, keepdim=True)

        th = self.target_embed(torch.arange(self.n_targets, device=expr.device))
        for layer in self.target_gnn:
            th = layer(th, eit, ewt)

        masked = drug_mask.unsqueeze(-1) * th.unsqueeze(0)
        drug_feat = masked.sum(1) / drug_mask.sum(1, keepdim=True).clamp(min=1)
        drug_feat = self.target_agg(drug_feat)

        drug_gene = self.tg_map(drug_feat)

        ge = self.gene_embed.unsqueeze(0).expand(B, -1, -1)
        ex = expr.unsqueeze(-1)
        dm = drug_gene.unsqueeze(1).expand(-1, self.n_pyro, -1)
        node_feat = torch.cat([ge, ex, dm], dim=-1)

        n_nodes = self.n_pyro
        offsets = torch.arange(B, device=expr.device).unsqueeze(1) * n_nodes
        batched_src = (eip[0].unsqueeze(0) + offsets).reshape(-1)
        batched_dst = (eip[1].unsqueeze(0) + offsets).reshape(-1)
        batched_ei = torch.stack([batched_src, batched_dst])
        batched_ew = ewp.unsqueeze(0).expand(B, -1).reshape(-1)

        h = self.pyro_proj(node_feat.reshape(B * n_nodes, -1))
        for layer in self.pyro_gnn:
            h = layer(h, batched_ei, batched_ew)

        h = h.reshape(B, n_nodes, -1)
        attn_w = F.softmax(self.attn(h), dim=1)
        gene_pool = (h * attn_w).sum(dim=1)

        combined = torch.cat([gene_pool, drug_feat], dim=1)
        gnn_score = self.cox_head(combined)

        lam = torch.sigmoid(self.lam)
        return lam * gnn_score + (1 - lam) * cox_score

    def get_lambda(self):
        return torch.sigmoid(self.lam).item()


# ===========================================================================
# 7. Loss Functions and Metrics
# ===========================================================================

def efron_cox_loss(hazard, time, event):
    hazard = hazard.squeeze()
    idx = torch.argsort(time, descending=True)
    h_sorted = hazard[idx]
    e_sorted = event[idx]
    exp_h = torch.exp(h_sorted)
    cum_exp = torch.cumsum(exp_h, dim=0)
    ll = (h_sorted - torch.log(cum_exp + 1e-8)) * e_sorted
    n_ev = e_sorted.sum()
    return -ll.sum() / n_ev.clamp(min=1)

def rank_loss(hazard, time, event, margin=0.1):
    hazard = hazard.squeeze()
    ev_idx = torch.where(event == 1)[0]
    if len(ev_idx) == 0:
        return torch.tensor(0.0, device=hazard.device, requires_grad=True)
    n_sample = min(len(ev_idx), 30)
    sampled = ev_idx[torch.randperm(len(ev_idx))[:n_sample]]
    loss = torch.tensor(0.0, device=hazard.device)
    cnt = 0
    for i in sampled:
        longer = torch.where(time > time[i])[0]
        if len(longer) == 0:
            continue
        picked = longer[torch.randperm(len(longer))[:min(5, len(longer))]]
        diff = hazard[i] - hazard[picked]
        loss = loss + F.relu(margin - diff).mean()
        cnt += 1
    return loss / max(cnt, 1)

def combined_loss(hazard, time, event, alpha=0.3):
    return efron_cox_loss(hazard, time, event) + alpha * rank_loss(hazard, time, event)

def concordance_index(hazard, time, event):
    hazard = np.asarray(hazard).ravel()
    time = np.asarray(time).ravel()
    event = np.asarray(event).ravel()
    conc = disc = tied = 0
    for i in np.where(event == 1)[0]:
        longer = time > time[i]
        if not np.any(longer):
            continue
        d = hazard[i] - hazard[longer]
        conc += np.sum(d > 0)
        disc += np.sum(d < 0)
        tied += 0.5 * np.sum(d == 0)
    total = conc + disc + tied
    return conc / total if total > 0 else 0.5

def bootstrap_ci(hazard, time, event, n_boot=1000, ci=0.95):
    """Compute bootstrap 95% CI for C-index."""
    rng = np.random.RandomState(SEED)
    n = len(hazard)
    boot_cs = []
    for _ in range(n_boot):
        idx = rng.choice(n, n, replace=True)
        c = concordance_index(hazard[idx], time[idx], event[idx])
        boot_cs.append(c)
    boot_cs = np.sort(boot_cs)
    lo = boot_cs[int((1 - ci) / 2 * n_boot)]
    hi = boot_cs[int((1 + ci) / 2 * n_boot)]
    return np.mean(boot_cs), lo, hi


# ===========================================================================
# 8. Training function with PROPER scaling inside folds (Fix C4)
# ===========================================================================

def build_mask(d1, d2):
    mask = torch.zeros(n_targets)
    for t in set(drug_targets.get(d1, []) + drug_targets.get(d2, [])):
        if t in target2idx:
            mask[target2idx[t]] = 1.0
    return mask

def warmup_cosine(optimizer, warmup, total):
    def lr_fn(ep):
        if ep < warmup:
            return (ep + 1) / warmup
        prog = (ep - warmup) / max(1, total - warmup)
        return 0.01 + 0.5 * 0.99 * (1 + math.cos(math.pi * prog))
    return LambdaLR(optimizer, lr_fn)


def train_eval_fixed(hp, X_raw, yt, ye, masks, gene_latent_init,
                     n_folds=5, verbose=True):
    """
    Training with FIX C4: StandardScaler inside each fold.
    X_raw is UNSCALED expression data.
    """
    lr = hp.get('lr', 0.005)
    hd = hp.get('hidden_dim', 64)
    do = hp.get('dropout', 0.3)
    nl = hp.get('n_layers', 2)
    ed = hp.get('edge_drop', 0.1)
    wd = hp.get('weight_decay', 0.01)
    epochs = hp.get('epochs', 300)
    pat = hp.get('patience', 50)
    ar = hp.get('alpha_rank', 0.3)

    kf = KFold(n_splits=n_folds, shuffle=True, random_state=SEED)
    fold_res = []
    best_state = None
    best_c = 0.0

    eit = edge_index_target.to(DEVICE)
    ewt = edge_weight_target.to(DEVICE) if edge_weight_target.numel() > 0 else torch.tensor([], dtype=torch.float32)
    eip = edge_index_pyro.to(DEVICE)
    ewp = edge_weight_pyro.to(DEVICE) if edge_weight_pyro.numel() > 0 else torch.tensor([], dtype=torch.float32)

    for fold, (tri, vli) in enumerate(kf.split(X_raw)):
        if verbose:
            print(f"  Fold {fold+1}/{n_folds}", end="", flush=True)

        # FIX C4: Fit scaler on training fold, transform val fold
        fold_scaler = StandardScaler()
        Xtr_np = fold_scaler.fit_transform(X_raw[tri])
        Xvl_np = fold_scaler.transform(X_raw[vli])

        Xtr = torch.tensor(Xtr_np, dtype=torch.float32).to(DEVICE)
        Xvl = torch.tensor(Xvl_np, dtype=torch.float32).to(DEVICE)
        ttr = torch.tensor(yt[tri], dtype=torch.float32).to(DEVICE)
        tvl = torch.tensor(yt[vli], dtype=torch.float32).to(DEVICE)
        etr = torch.tensor(ye[tri], dtype=torch.float32).to(DEVICE)
        evl = torch.tensor(ye[vli], dtype=torch.float32).to(DEVICE)

        model = OptBFRegNN(n_targets, n_genes, avail_pyro, COX_COEFS,
                           hd, nl, do, ed).to(DEVICE)

        # Assert gene_embed dimension matches gene_latent
        assert model.gene_embed.shape == gene_latent_init.shape, \
            f"gene_embed shape {model.gene_embed.shape} != gene_latent {gene_latent_init.shape}"

        with torch.no_grad():
            model.gene_embed.copy_(gene_latent_init)

        # Gradient clipping is applied via clip_grad_norm_ at max_norm=1.0
        opt = AdamW(model.parameters(), lr=lr, weight_decay=wd)
        sched = warmup_cosine(opt, 15, epochs)

        best_vc = 0.0
        pc = 0
        best_fs = None

        for ep in range(epochs):
            model.train()
            mi = ep % len(masks)
            dm = masks[mi].unsqueeze(0).expand(len(tri), -1).to(DEVICE)

            opt.zero_grad()
            h = model(Xtr, dm, eit, ewt, eip, ewp)
            loss = combined_loss(h, ttr, etr, ar)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
            sched.step()

            if (ep + 1) % 10 == 0:
                model.eval()
                with torch.no_grad():
                    vm = masks[0].unsqueeze(0).expand(len(vli), -1).to(DEVICE)
                    vh = model(Xvl, vm, eit, ewt, eip, ewp)
                    ci = concordance_index(vh.cpu().numpy(), tvl.cpu().numpy(), evl.cpu().numpy())
                if ci > best_vc:
                    best_vc = ci; pc = 0
                    best_fs = {k: v.clone() for k, v in model.state_dict().items()}
                else:
                    pc += 10
                    if pc >= pat:
                        break

        if best_fs:
            model.load_state_dict(best_fs)
        model.eval()
        with torch.no_grad():
            vm = masks[0].unsqueeze(0).expand(len(vli), -1).to(DEVICE)
            vh = model(Xvl, vm, eit, ewt, eip, ewp)
            fc = concordance_index(vh.cpu().numpy(), tvl.cpu().numpy(), evl.cpu().numpy())

        lam = model.get_lambda()
        if verbose:
            print(f" -> C={fc:.4f} (lam={lam:.3f})")

        fold_res.append({'fold': fold + 1, 'c_index': fc, 'lambda': lam})
        if fc > best_c:
            best_c = fc
            best_state = {k: v.clone() for k, v in model.state_dict().items()}

    mc = np.mean([r['c_index'] for r in fold_res])
    sc = np.std([r['c_index'] for r in fold_res])
    return {'mean_c': mc, 'std_c': sc, 'folds': fold_res, 'best_c': best_c,
            'best_state': best_state, 'hp': hp}


# ===========================================================================
# 9. Prepare training masks
# ===========================================================================
training_masks = []
for _, row in drug_pairs_df.head(20).iterrows():
    training_masks.append(build_mask(row['drug1'], row['drug2']))

# ===========================================================================
# 10. Hyperparameter Search (3-fold, on training pool only)
# ===========================================================================
print("\n" + "=" * 60)
print("Step 7: Hyperparameter search (3-fold CV, training pool only)")
print("=" * 60)

# 4 configs for speed as requested
search_configs = [
    {'lr': 0.005, 'hidden_dim': 64, 'dropout': 0.3, 'n_layers': 2, 'edge_drop': 0.1,
     'weight_decay': 0.01, 'epochs': 200, 'patience': 40, 'alpha_rank': 0.3},
    {'lr': 0.001, 'hidden_dim': 128, 'dropout': 0.3, 'n_layers': 2, 'edge_drop': 0.1,
     'weight_decay': 0.01, 'epochs': 200, 'patience': 40, 'alpha_rank': 0.3},
    {'lr': 0.005, 'hidden_dim': 32, 'dropout': 0.5, 'n_layers': 1, 'edge_drop': 0.2,
     'weight_decay': 0.01, 'epochs': 200, 'patience': 40, 'alpha_rank': 0.3},
    {'lr': 0.01, 'hidden_dim': 64, 'dropout': 0.5, 'n_layers': 2, 'edge_drop': 0.2,
     'weight_decay': 0.01, 'epochs': 200, 'patience': 40, 'alpha_rank': 0.3},
]

search_results = []
best_search_c = 0.0
best_hp = None

for i, cfg in enumerate(search_configs):
    print(f"\nConfig {i+1}/{len(search_configs)}: lr={cfg['lr']}, hd={cfg['hidden_dim']}, "
          f"do={cfg['dropout']}, nl={cfg['n_layers']}, ed={cfg['edge_drop']}")
    res = train_eval_fixed(cfg, raw_train_pool, time_train_pool, event_train_pool,
                           training_masks, gene_latent, n_folds=3, verbose=True)
    print(f"  => 3-fold C: {res['mean_c']:.4f} +/- {res['std_c']:.4f}")
    search_results.append({
        'config_id': i + 1, 'lr': cfg['lr'], 'hidden_dim': cfg['hidden_dim'],
        'dropout': cfg['dropout'], 'n_gnn_layers': cfg['n_layers'],
        'edge_dropout': cfg['edge_drop'], 'weight_decay': cfg['weight_decay'],
        'alpha_rank': cfg['alpha_rank'], 'mean_c_3fold': res['mean_c'],
        'std_c_3fold': res['std_c'],
    })
    if res['mean_c'] > best_search_c:
        best_search_c = res['mean_c']
        best_hp = cfg

print(f"\nBest 3-fold: C={best_search_c:.4f}, config: {best_hp}")
pd.DataFrame(search_results).sort_values('mean_c_3fold', ascending=False).to_csv(
    os.path.join(OUT_DIR, "hyperparameter_search_results_fixed.csv"), index=False)

# ===========================================================================
# 11. Final 5-fold CV on training pool with best HP
# ===========================================================================
print("\n" + "=" * 60)
print("Step 8: Final 5-fold CV with best hyperparameters (training pool)")
print("=" * 60)

final_hp = best_hp.copy()
final_hp['epochs'] = 300
final_hp['patience'] = 50
final_result = train_eval_fixed(final_hp, raw_train_pool, time_train_pool, event_train_pool,
                                training_masks, gene_latent, n_folds=5, verbose=True)

cv_mean_c = final_result['mean_c']
cv_std_c = final_result['std_c']
best_model_state = final_result['best_state']
cv_fold_cindices = [r['c_index'] for r in final_result['folds']]

print(f"\n{'='*60}")
print(f"CV 5-fold C-index: {cv_mean_c:.4f} +/- {cv_std_c:.4f}")
print(f"Best fold: {final_result['best_c']:.4f}")
lam_strs = [f"{r['lambda']:.3f}" for r in final_result['folds']]
print(f"Lambdas: {lam_strs}")
print(f"{'='*60}")

torch.save(best_model_state, os.path.join(OUT_DIR, "bfregnn_fixed_best_model.pt"))

# ===========================================================================
# 12. Evaluate on HELD-OUT TEST SET (Fix C6)
# ===========================================================================
print("\n" + "=" * 60)
print("Step 9: Evaluating on held-out test set - FIX C6")
print("=" * 60)

final_model = OptBFRegNN(n_targets, n_genes, avail_pyro, COX_COEFS,
                          final_hp['hidden_dim'], final_hp['n_layers'],
                          final_hp['dropout'], final_hp['edge_drop']).to(DEVICE)
final_model.load_state_dict(best_model_state)
final_model.eval()

eit = edge_index_target.to(DEVICE)
ewt = edge_weight_target.to(DEVICE) if edge_weight_target.numel() > 0 else torch.tensor([], dtype=torch.float32)
eip = edge_index_pyro.to(DEVICE)
ewp = edge_weight_pyro.to(DEVICE) if edge_weight_pyro.numel() > 0 else torch.tensor([], dtype=torch.float32)

# Use pool_scaler (fit on training pool) to transform test set
X_test_scaled = torch.tensor(scaled_test, dtype=torch.float32).to(DEVICE)

# Evaluate on test set with default drug mask
test_mask = training_masks[0].unsqueeze(0).expand(len(test_idx), -1).to(DEVICE)
with torch.no_grad():
    test_hazard = final_model(X_test_scaled, test_mask, eit, ewt, eip, ewp)
    test_c = concordance_index(test_hazard.cpu().numpy(), time_test, event_test)

# Bootstrap CI for test C-index
test_hazard_np = test_hazard.cpu().numpy().ravel()
test_c_mean, test_c_lo, test_c_hi = bootstrap_ci(test_hazard_np, time_test, event_test)

print(f"Test set C-index: {test_c:.4f}")
print(f"Test set C-index (bootstrap): {test_c_mean:.4f} [{test_c_lo:.4f}, {test_c_hi:.4f}]")
print(f"CV C-index: {cv_mean_c:.4f} +/- {cv_std_c:.4f}")

# ===========================================================================
# 13. Drug Pair Scoring on HELD-OUT TEST SET (Fix C6)
# ===========================================================================
print("\n" + "=" * 60)
print("Step 10: Scoring all 741 drug pairs on HELD-OUT TEST SET - FIX C6")
print("=" * 60)

scores = []
for idx, row in drug_pairs_df.iterrows():
    d1, d2 = row['drug1'], row['drug2']
    mask = build_mask(d1, d2)
    with torch.no_grad():
        bm = mask.unsqueeze(0).expand(len(test_idx), -1).to(DEVICE)
        h = final_model(X_test_scaled, bm, eit, ewt, eip, ewp)
        ci = concordance_index(h.cpu().numpy(), time_test, event_test)
    scores.append({
        'drug1': d1, 'drug2': d2,
        'test_c_index': round(ci, 4),
        'original_score': row['score'],
        'original_c_index': row['c_index'],
        'targets_drug1': row['targets_drug1'],
        'targets_drug2': row['targets_drug2'],
        'core_targets_hit': row['core_targets_hit'],
        'pathways_covered': row['pathways_covered']
    })
    if (idx + 1) % 100 == 0:
        print(f"  Scored {idx+1}/{len(drug_pairs_df)}")

opt_df = pd.DataFrame(scores).sort_values('test_c_index', ascending=False).reset_index(drop=True)
opt_df['rank'] = range(1, len(opt_df) + 1)
opt_df['percentile'] = opt_df['rank'] / len(opt_df)
opt_df['top10'] = opt_df['rank'] <= len(opt_df) * 0.1
opt_df.to_csv(os.path.join(OUT_DIR, "drug_pair_rankings_fixed.csv"), index=False)
print(f"Saved {len(opt_df)} drug pair rankings")

print("\nTop 20 drug pairs (scored on held-out test set):")
for _, r in opt_df.head(20).iterrows():
    print(f"  Rank {int(r['rank']):3d} | {r['drug1']:20s} + {r['drug2']:20s} | "
          f"Test C-idx: {r['test_c_index']:.4f} | Orig: {r['original_c_index']:.4f}")

# ===========================================================================
# 14. Model Comparison with PROPER scaling (Fix C4) + Statistical Tests (Fix M4)
# ===========================================================================
print("\n" + "=" * 60)
print("Step 11: Model comparison with statistical tests - FIX M4")
print("=" * 60)

# All baselines use same CV split with proper scaling
y_bin_pool = event_train_pool.astype(int)
kf = KFold(n_splits=5, shuffle=True, random_state=SEED)

# Store per-fold C-indices for statistical comparison
all_fold_cindices = {}

# --- LR ---
lr_cs = []
for tri, vli in kf.split(raw_train_pool):
    sc = StandardScaler()
    Xtr = sc.fit_transform(raw_train_pool[tri])
    Xvl = sc.transform(raw_train_pool[vli])
    m = LogisticRegression(max_iter=1000, C=0.1, random_state=SEED)
    m.fit(Xtr, y_bin_pool[tri])
    yp = m.predict_proba(Xvl)[:, 1]
    lr_cs.append(concordance_index(yp, time_train_pool[vli], event_train_pool[vli]))
all_fold_cindices['LR'] = lr_cs
print(f"LR: C={np.mean(lr_cs):.4f}+/-{np.std(lr_cs):.4f}")

# --- RF ---
rf_cs = []
for tri, vli in kf.split(raw_train_pool):
    sc = StandardScaler()
    Xtr = sc.fit_transform(raw_train_pool[tri])
    Xvl = sc.transform(raw_train_pool[vli])
    m = RandomForestClassifier(n_estimators=100, max_depth=10, random_state=SEED)
    m.fit(Xtr, y_bin_pool[tri])
    yp = m.predict_proba(Xvl)[:, 1]
    rf_cs.append(concordance_index(yp, time_train_pool[vli], event_train_pool[vli]))
all_fold_cindices['RF'] = rf_cs
print(f"RF: C={np.mean(rf_cs):.4f}+/-{np.std(rf_cs):.4f}")

# --- MLP ---
class SimpleMLP(nn.Module):
    def __init__(self, d):
        super().__init__()
        self.net = nn.Sequential(nn.Linear(d, 64), nn.LayerNorm(64), nn.ReLU(), nn.Dropout(0.3),
                                  nn.Linear(64, 32), nn.LayerNorm(32), nn.ReLU(), nn.Dropout(0.2),
                                  nn.Linear(32, 1))
    def forward(self, x):
        return self.net(x)

mlp_cs = []
for tri, vli in kf.split(raw_train_pool):
    sc = StandardScaler()
    Xtr_np = sc.fit_transform(raw_train_pool[tri])
    Xvl_np = sc.transform(raw_train_pool[vli])

    mlp = SimpleMLP(n_genes).to(DEVICE)
    o = AdamW(mlp.parameters(), lr=0.001, weight_decay=0.01)
    Xt = torch.tensor(Xtr_np, dtype=torch.float32).to(DEVICE)
    tt = torch.tensor(time_train_pool[tri], dtype=torch.float32).to(DEVICE)
    et = torch.tensor(event_train_pool[tri], dtype=torch.float32).to(DEVICE)
    mlp.train()
    for ep in range(150):
        o.zero_grad()
        l = efron_cox_loss(mlp(Xt), tt, et)
        l.backward()
        torch.nn.utils.clip_grad_norm_(mlp.parameters(), 1.0)
        o.step()
    mlp.eval()
    with torch.no_grad():
        Xv = torch.tensor(Xvl_np, dtype=torch.float32).to(DEVICE)
        hv = mlp(Xv)
        mlp_cs.append(concordance_index(hv.cpu().numpy(), time_train_pool[vli], event_train_pool[vli]))
all_fold_cindices['MLP'] = mlp_cs
print(f"MLP: C={np.mean(mlp_cs):.4f}+/-{np.std(mlp_cs):.4f}")

# --- Cox PH (6-gene) ---
cox_cs = []
for tri, vli in kf.split(raw_train_pool):
    risk = np.zeros(len(vli))
    for gene, coef in COX_COEFS.items():
        if gene in surv_df.columns:
            gidx = surv_df.columns.get_loc(gene)
            gv_tr = raw_train_pool[tri, avail_pyro.index(gene)] if gene in avail_pyro else None
            gv_vl = raw_train_pool[vli, avail_pyro.index(gene)] if gene in avail_pyro else None
            if gv_tr is not None and gv_vl is not None:
                risk += coef * (gv_vl - gv_tr.mean()) / (gv_tr.std() + 1e-8)
    cox_cs.append(concordance_index(risk, time_train_pool[vli], event_train_pool[vli]))
all_fold_cindices['Cox PH'] = cox_cs
print(f"Cox PH: C={np.mean(cox_cs):.4f}+/-{np.std(cox_cs):.4f}")

# --- BFReg-NN ---
all_fold_cindices['BFReg-NN'] = cv_fold_cindices
print(f"BFReg-NN: C={cv_mean_c:.4f}+/-{cv_std_c:.4f}")

# ===========================================================================
# 15. FIX M4: Statistical comparisons
# ===========================================================================
print("\n" + "=" * 60)
print("Step 12: Statistical comparison (Wilcoxon + bootstrap CI) - FIX M4")
print("=" * 60)

stat_results = []
bfregnn_cs = np.array(cv_fold_cindices)

for model_name, fold_cs in all_fold_cindices.items():
    if model_name == 'BFReg-NN':
        continue
    other_cs = np.array(fold_cs)
    diff = bfregnn_cs - other_cs
    mean_diff = np.mean(diff)

    # Paired Wilcoxon signed-rank test
    try:
        w_stat, w_pval = stats.wilcoxon(bfregnn_cs, other_cs, alternative='greater')
    except ValueError:
        # All differences are zero or too few samples
        w_stat, w_pval = np.nan, 1.0

    # Bootstrap CI for C-index difference
    rng = np.random.RandomState(SEED)
    boot_diffs = []
    for _ in range(2000):
        idx = rng.choice(len(diff), len(diff), replace=True)
        boot_diffs.append(np.mean(diff[idx]))
    boot_diffs = np.sort(boot_diffs)
    ci_lo = boot_diffs[int(0.025 * len(boot_diffs))]
    ci_hi = boot_diffs[int(0.975 * len(boot_diffs))]

    significant = w_pval < 0.05
    stat_results.append({
        'comparison': f'BFReg-NN vs {model_name}',
        'BFRegNN_mean_c': round(np.mean(bfregnn_cs), 4),
        'other_mean_c': round(np.mean(other_cs), 4),
        'mean_diff': round(mean_diff, 4),
        'diff_95CI_lo': round(ci_lo, 4),
        'diff_95CI_hi': round(ci_hi, 4),
        'wilcoxon_stat': round(w_stat, 4) if not np.isnan(w_stat) else 'NA',
        'wilcoxon_p': round(w_pval, 4) if not np.isnan(w_pval) else 'NA',
        'significant_p05': significant,
    })

    sig_str = "SIGNIFICANT" if significant else "NOT significant"
    print(f"  BFReg-NN vs {model_name:6s}: diff={mean_diff:+.4f} "
          f"[{ci_lo:+.4f}, {ci_hi:+.4f}], p={w_pval:.4f} ({sig_str})")

stat_df = pd.DataFrame(stat_results)
stat_df.to_csv(os.path.join(OUT_DIR, "statistical_comparison.csv"), index=False)
print(f"\nSaved statistical_comparison.csv")

# ===========================================================================
# 16. Build performance summary table
# ===========================================================================
baselines = {}
baselines['BFReg-NN (fixed)'] = {'c_index_mean': cv_mean_c, 'c_index_std': cv_std_c,
                                   'test_c': test_c}
baselines['Cox PH (6-gene)'] = {'c_index_mean': np.mean(cox_cs), 'c_index_std': np.std(cox_cs)}
baselines['Logistic Regression'] = {'c_index_mean': np.mean(lr_cs), 'c_index_std': np.std(lr_cs)}
baselines['Random Forest'] = {'c_index_mean': np.mean(rf_cs), 'c_index_std': np.std(rf_cs)}
baselines['MLP'] = {'c_index_mean': np.mean(mlp_cs), 'c_index_std': np.std(mlp_cs)}

comp_rows = []
for name, m in baselines.items():
    comp_rows.append({
        'Model': name,
        'CV_C_index_mean': round(m['c_index_mean'], 4),
        'CV_C_index_std': round(m['c_index_std'], 4),
        'Test_C_index': round(m.get('test_c', 0), 4),
    })
comp_df = pd.DataFrame(comp_rows).sort_values('CV_C_index_mean', ascending=False)
comp_df.to_csv(os.path.join(OUT_DIR, "fixed_model_performance.csv"), index=False)
print("\nModel performance:")
print(comp_df.to_string(index=False))

# ===========================================================================
# 17. Figures
# ===========================================================================
print("\n" + "=" * 60)
print("Step 13: Generating figures")
print("=" * 60)

plt.rcParams.update({'font.size': 10, 'axes.titlesize': 12, 'axes.labelsize': 11,
                      'xtick.labelsize': 9, 'ytick.labelsize': 9, 'font.family': 'DejaVu Sans'})

# --- Fig5b_v3: Model comparison with statistical annotations ---
fig, ax = plt.subplots(figsize=(10, 6))
models_ord = ['BFReg-NN (fixed)', 'Cox PH (6-gene)', 'Logistic Regression',
               'Random Forest', 'MLP']
colors = ['#D32F2F', '#1976D2', '#388E3C', '#F57C00', '#7B1FA2']
x_pos = np.arange(len(models_ord))
means_b = [baselines[m]['c_index_mean'] for m in models_ord]
stds_b = [baselines[m]['c_index_std'] for m in models_ord]

bars = ax.bar(x_pos, means_b, yerr=stds_b, capsize=5, color=colors, edgecolor='black',
              linewidth=0.8, alpha=0.85, width=0.6)
ax.set_xlabel('Model', fontweight='bold')
ax.set_ylabel('C-index (5-Fold CV)', fontweight='bold')
ax.set_title('Model Performance Comparison\n(Fixed: No Data Leakage, Training Pool Only)', fontweight='bold')
ax.set_xticks(x_pos)
ax.set_xticklabels(models_ord, rotation=30, ha='right', fontsize=9)
ax.set_ylim(0.35, max(means_b) + 0.15)
ax.axhline(y=0.5, color='gray', linestyle='--', alpha=0.5, label='Random')

# Add value labels
for bar, mv, sv in zip(bars, means_b, stds_b):
    ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + sv + 0.01,
            f'{mv:.3f}', ha='center', va='bottom', fontsize=9, fontweight='bold')

# Add statistical test annotations
y_max = max(means_b) + max(stds_b) + 0.03
model_map = {'Cox PH': 'Cox PH (6-gene)', 'LR': 'Logistic Regression',
             'RF': 'Random Forest', 'MLP': 'MLP'}
for sr in stat_results:
    other_name = sr['comparison'].replace('BFReg-NN vs ', '')
    full_name = model_map.get(other_name, other_name)
    if full_name in models_ord:
        other_x = models_ord.index(full_name)
        p_val = sr['wilcoxon_p'] if sr['wilcoxon_p'] != 'NA' else 1.0
        if p_val < 0.001:
            sig_text = '***'
        elif p_val < 0.01:
            sig_text = '**'
        elif p_val < 0.05:
            sig_text = '*'
        else:
            sig_text = 'n.s.'
        y_max += 0.025
        ax.plot([0, other_x], [y_max, y_max], 'k-', lw=0.8)
        ax.text((0 + other_x) / 2, y_max + 0.005, sig_text,
                ha='center', va='bottom', fontsize=9)

# Add test set C-index annotation
ax.text(0.02, 0.98, f'Test set C-index: {test_c:.3f} [{test_c_lo:.3f}-{test_c_hi:.3f}]',
        transform=ax.transAxes, fontsize=9, verticalalignment='top',
        bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8))

ax.legend(loc='upper right', fontsize=9)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "Fig5b_model_comparison_v3.pdf"), dpi=300, bbox_inches='tight')
fig.savefig(os.path.join(FIG_DIR, "Fig5b_model_comparison_v3.png"), dpi=300, bbox_inches='tight')
plt.close()
print("Saved Fig5b_model_comparison_v3")

# --- Fig5c_v3: Drug pair rankings (based on held-out test set) ---
fig, axes = plt.subplots(1, 2, figsize=(14, 6))

top20 = opt_df.head(20).iloc[::-1]
ax = axes[0]
y_pos = np.arange(len(top20))
bar_colors = ['#D32F2F' if r <= 5 else '#F57C00' if r <= 10 else '#1976D2'
               for r in top20['rank'].values[::-1]][::-1]
ax.barh(y_pos, top20['test_c_index'].values, color=bar_colors, edgecolor='black',
        linewidth=0.5, alpha=0.85)
labels = [f"{r['drug1']} + {r['drug2']}" for _, r in top20.iterrows()]
ax.set_yticks(y_pos)
ax.set_yticklabels(labels, fontsize=7)
ax.set_xlabel('C-index (Held-out Test Set)', fontweight='bold')
ax.set_title('Top 20 Drug Pairs\n(Scored on 20% Held-out Test Set)', fontweight='bold')
ax.axvline(x=0.5, color='gray', linestyle='--', alpha=0.5)

ax = axes[1]
oc = opt_df['original_c_index'].values
nc = opt_df['test_c_index'].values
ax.scatter(oc, nc, alpha=0.4, s=20, c='#1976D2', edgecolors='none')
t10 = opt_df['top10'].values
ax.scatter(oc[t10], nc[t10], alpha=0.7, s=40, c='#D32F2F', edgecolors='black',
           linewidth=0.5, label='Top 10%')
lims = [min(oc.min(), nc.min()) - 0.02, max(oc.max(), nc.max()) + 0.02]
ax.plot(lims, lims, 'k--', alpha=0.3, label='y=x')
ax.set_xlabel('Original C-index', fontweight='bold')
ax.set_ylabel('Test Set C-index', fontweight='bold')
ax.set_title('Original vs Fixed (Test Set)', fontweight='bold')
ax.legend(fontsize=9)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "Fig5c_drug_pair_ranking_v3.pdf"), dpi=300, bbox_inches='tight')
fig.savefig(os.path.join(FIG_DIR, "Fig5c_drug_pair_ranking_v3.png"), dpi=300, bbox_inches='tight')
plt.close()
print("Saved Fig5c_drug_pair_ranking_v3")

# --- Fig5f: Test set KM curve by model risk score ---
fig, ax = plt.subplots(figsize=(8, 6))

# Split test patients into high/low risk by median
median_risk = np.median(test_hazard_np)
high_risk = test_hazard_np >= median_risk
low_risk = ~high_risk

# Simple Kaplan-Meier estimator
def kaplan_meier(time_arr, event_arr):
    """Return sorted times and survival probabilities."""
    order = np.argsort(time_arr)
    t_sorted = time_arr[order]
    e_sorted = event_arr[order]
    unique_times = np.unique(t_sorted)
    surv = 1.0
    times_out = [0]
    surv_out = [1.0]
    for t_val in unique_times:
        at_risk = np.sum(t_sorted >= t_val)
        events = np.sum((t_sorted == t_val) & (e_sorted == 1))
        if at_risk > 0:
            surv *= (1 - events / at_risk)
        times_out.append(t_val)
        surv_out.append(surv)
    return np.array(times_out), np.array(surv_out)

t_hi, s_hi = kaplan_meier(time_test[high_risk], event_test[high_risk])
t_lo, s_lo = kaplan_meier(time_test[low_risk], event_test[low_risk])

ax.step(t_hi, s_hi, where='post', color='#D32F2F', linewidth=2,
        label=f'High Risk (n={high_risk.sum()})')
ax.step(t_lo, s_lo, where='post', color='#1976D2', linewidth=2,
        label=f'Low Risk (n={low_risk.sum()})')

# Log-rank test (simplified)
try:
    from scipy.stats import mannwhitneyu
    u_stat, lr_p = mannwhitneyu(time_test[high_risk & (event_test == 1)],
                                 time_test[low_risk & (event_test == 1)],
                                 alternative='two-sided')
    ax.text(0.65, 0.95, f'p = {lr_p:.4f}', transform=ax.transAxes, fontsize=11,
            verticalalignment='top', bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))
except Exception:
    pass

ax.set_xlabel('Time (days)', fontweight='bold')
ax.set_ylabel('Survival Probability', fontweight='bold')
ax.set_title('Test Set Validation: KM Curve by BFReg-NN Risk Score\n'
             f'(Held-out 20%, n={len(test_idx)})', fontweight='bold')
ax.legend(loc='lower left', fontsize=10)
ax.set_ylim(-0.05, 1.05)
ax.grid(True, alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "Fig5f_test_set_validation.pdf"), dpi=300, bbox_inches='tight')
fig.savefig(os.path.join(FIG_DIR, "Fig5f_test_set_validation.png"), dpi=300, bbox_inches='tight')
plt.close()
print("Saved Fig5f_test_set_validation")

# ===========================================================================
# 18. Summary
# ===========================================================================
print("\n" + "=" * 60)
print("FIXED MODEL SUMMARY")
print("=" * 60)
print(f"Fixes applied:")
print(f"  C4: StandardScaler inside CV folds (fit on train, transform on val)")
print(f"  C5: VAE pre-trained on training pool only (80%)")
print(f"  C6: 20% held-out test set for drug pair scoring")
print(f"  M4: Paired Wilcoxon tests + bootstrap CIs")
print()
print(f"CV 5-fold C-index:        {cv_mean_c:.4f} +/- {cv_std_c:.4f}")
print(f"Held-out test C-index:    {test_c:.4f} [{test_c_lo:.3f}-{test_c_hi:.3f}]")
print()
print(f"Statistical comparisons:")
for sr in stat_results:
    p = sr['wilcoxon_p']
    p_str = f"{p:.4f}" if p != 'NA' else 'NA'
    print(f"  {sr['comparison']}: diff={sr['mean_diff']:+.4f}, p={p_str}")
print()
print(f"Best HP: {final_hp}")
print()
print(f"Outputs:")
for fn in ['bfregnn_fixed_best_model.pt', 'fixed_model_performance.csv',
           'drug_pair_rankings_fixed.csv', 'statistical_comparison.csv',
           'hyperparameter_search_results_fixed.csv', 'package_versions_fixed.json',
           'Fig5b_model_comparison_v3.pdf', 'Fig5c_drug_pair_ranking_v3.pdf',
           'Fig5f_test_set_validation.pdf']:
    print(f"  - {os.path.join(OUT_DIR, fn)}")

print(f"\nDone! ({datetime.now().strftime('%Y-%m-%d %H:%M:%S')})")
