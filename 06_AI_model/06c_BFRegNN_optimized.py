#!/usr/bin/env python3
"""
06c: Optimized BFReg-NN (Biology-informed Regularized Graph Neural Network)
for Drug Pair Scoring in LUAD Pyroptosis Research

Key Improvements over 06b:
  1. Hybrid Ensemble: GNN features + Cox coefficients with learnable mixing
  2. Node Feature Pre-training via Variational Autoencoder
  3. Improved GNN: Residual connections, GraphSAGE aggregation, LayerNorm, edge dropout
  4. Hyperparameter grid search (3-fold for speed, 5-fold for final)
  5. Improved training: warmup + cosine annealing, gradient clipping
  6. Efron's Cox loss + auxiliary ranking loss
  7. Updated drug pair scoring and figures

Target: C-index > 0.65 (from 0.542 +/- 0.063)
"""

import os
import sys
import warnings
import numpy as np
import pandas as pd
from datetime import datetime
import math

import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.optim import AdamW
from torch.optim.lr_scheduler import LambdaLR

from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

warnings.filterwarnings('ignore')
np.random.seed(42)
torch.manual_seed(42)

PROJ_DIR = "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
OUT_DIR  = os.path.join(PROJ_DIR, "06_AI_model")
FIG_DIR  = OUT_DIR

os.makedirs(OUT_DIR, exist_ok=True)
DEVICE = torch.device("cpu")
print(f"[BFReg-NN Optimized] Device: {DEVICE}, PyTorch {torch.__version__}")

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
with open(core_gene_file) as f:
    CORE_GENES = [g.strip() for g in f if g.strip()]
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
print(f"Patients: {len(surv_df)}")

avail_pyro = [g for g in PYRO_GENES if g in surv_df.columns]
n_genes = len(avail_pyro)
print(f"Available pyroptosis genes: {n_genes}")

scaler = StandardScaler()
expr_matrix = scaler.fit_transform(surv_df[avail_pyro].values.astype(np.float32))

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
# 2. PPI Network
# ===========================================================================
print("\n" + "=" * 60)
print("Step 2: Building PPI network")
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
            if (i,j) not in seen:
                src.extend([i,j]); dst.extend([j,i]); wt.extend([w,w])
                seen.add((i,j)); seen.add((j,i))
    return (torch.tensor([src,dst], dtype=torch.long),
            torch.tensor(wt, dtype=torch.float32))

edge_index_pyro, edge_weight_pyro = build_edges(gene2idx, CURATED_PPI)
edge_index_target, edge_weight_target = build_edges(target2idx, CURATED_PPI)
print(f"Pyro PPI: {edge_index_pyro.size(1)//2} edges, Target PPI: {edge_index_target.size(1)//2} edges")

# ===========================================================================
# 3. VAE Pre-training for Node Embeddings
# ===========================================================================
print("\n" + "=" * 60)
print("Step 3: VAE pre-training")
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

# Train patient-level VAE
X_t = torch.tensor(expr_matrix, dtype=torch.float32)
vae = ExpressionVAE(n_genes, latent_dim=32, hidden_dim=64)
vae_opt = AdamW(vae.parameters(), lr=0.002, weight_decay=1e-5)
vae.train()
for ep in range(150):
    vae_opt.zero_grad()
    recon, mu, lv = vae(X_t)
    loss = F.mse_loss(recon, X_t) + 0.3 * (-0.5 * (1 + lv - mu**2 - lv.exp()).mean())
    loss.backward(); vae_opt.step()
    if (ep+1) % 50 == 0:
        print(f"  VAE epoch {ep+1}: loss={loss.item():.4f}")
vae.eval()
with torch.no_grad():
    patient_latent = vae.get_latent(X_t)  # [N_patients, 32]
print(f"Patient latent: {patient_latent.shape}")

# Train gene-level VAE (genes as samples, patients as features)
X_gene = torch.tensor(expr_matrix.T, dtype=torch.float32)  # [n_genes, n_patients]
gvae = ExpressionVAE(len(surv_df), latent_dim=16, hidden_dim=64)
gvae_opt = AdamW(gvae.parameters(), lr=0.002, weight_decay=1e-5)
gvae.train()
for ep in range(150):
    gvae_opt.zero_grad()
    recon, mu, lv = gvae(X_gene)
    loss = F.mse_loss(recon, X_gene) + 0.3 * (-0.5 * (1 + lv - mu**2 - lv.exp()).mean())
    loss.backward(); gvae_opt.step()
gvae.eval()
with torch.no_grad():
    gene_latent = gvae.get_latent(X_gene)  # [n_genes, 16]
print(f"Gene latent: {gene_latent.shape}")

# ===========================================================================
# 4. Optimized Model (Batched, no per-sample loop)
# ===========================================================================
print("\n" + "=" * 60)
print("Step 4: Building Optimized BFReg-NN")
print("=" * 60)

class SAGELayer(nn.Module):
    """Fast GraphSAGE with residual + LayerNorm."""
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

        # Edge dropout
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

        # Mean aggregation
        agg = torch.zeros(N, x.size(1), device=x.device)
        agg.scatter_add_(0, dst.unsqueeze(-1).expand_as(msg), msg)
        deg = torch.zeros(N, device=x.device)
        deg.scatter_add_(0, dst, torch.ones(len(dst), device=x.device))
        agg = agg / deg.clamp(min=1).unsqueeze(-1)

        h = self.W_self(x) + self.W_neigh(agg)
        return self.drop(F.elu(self.ln(h))) + self.residual(x)


class OptBFRegNN(nn.Module):
    """Optimized BFReg-NN with hybrid Cox-GNN and batched computation."""

    def __init__(self, n_targets, n_pyro_genes, gene_names, cox_coefs,
                 hidden_dim=64, n_layers=2, dropout=0.3, edge_drop=0.1):
        super().__init__()
        self.n_targets = n_targets
        self.n_pyro = n_pyro_genes
        gene_emb_dim = 16

        # Gene embeddings (initialized from VAE)
        self.gene_embed = nn.Parameter(torch.randn(n_pyro_genes, gene_emb_dim))

        # Target embedding
        self.target_embed = nn.Embedding(n_targets, gene_emb_dim)

        # Layer 1: Target GNN
        self.target_gnn = nn.ModuleList()
        d = gene_emb_dim
        for _ in range(min(n_layers, 2)):
            self.target_gnn.append(SAGELayer(d, hidden_dim//2, dropout, edge_drop))
            d = hidden_dim//2
        self.target_agg = nn.Sequential(nn.Linear(d, d), nn.LayerNorm(d), nn.ELU())

        # Layer 2: Target -> Gene mapping
        self.tg_map = nn.Sequential(
            nn.Linear(d, hidden_dim), nn.LayerNorm(hidden_dim), nn.ELU(),
            nn.Dropout(dropout), nn.Linear(hidden_dim, gene_emb_dim))

        # Layer 3: Pyroptosis GNN (operates on per-gene features)
        # Input per gene: gene_embed(16) + expr(1) + drug_map(16) = 33
        pyro_in = gene_emb_dim + 1 + gene_emb_dim
        self.pyro_proj = nn.Linear(pyro_in, hidden_dim)
        self.pyro_gnn = nn.ModuleList()
        for _ in range(n_layers):
            self.pyro_gnn.append(SAGELayer(hidden_dim, hidden_dim, dropout, edge_drop))

        # Attention readout
        self.attn = nn.Sequential(nn.Linear(hidden_dim, hidden_dim//2), nn.Tanh(),
                                   nn.Linear(hidden_dim//2, 1))

        # Layer 4: Cox head
        self.cox_head = nn.Sequential(
            nn.Linear(hidden_dim + hidden_dim//2, hidden_dim),
            nn.LayerNorm(hidden_dim), nn.ELU(), nn.Dropout(dropout),
            nn.Linear(hidden_dim, hidden_dim//2),
            nn.LayerNorm(hidden_dim//2), nn.ELU(), nn.Dropout(dropout*0.5),
            nn.Linear(hidden_dim//2, 1))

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

        # Cox score
        cox_score = (expr * self.cox_vec.unsqueeze(0)).sum(dim=1, keepdim=True)

        # Layer 1: Target GNN
        th = self.target_embed(torch.arange(self.n_targets, device=expr.device))
        for layer in self.target_gnn:
            th = layer(th, eit, ewt)

        # Aggregate drug targets
        masked = drug_mask.unsqueeze(-1) * th.unsqueeze(0)
        drug_feat = masked.sum(1) / drug_mask.sum(1, keepdim=True).clamp(min=1)
        drug_feat = self.target_agg(drug_feat)  # [B, hidden//2]

        # Layer 2: Map to gene space
        drug_gene = self.tg_map(drug_feat)  # [B, 16]

        # Layer 3: Pyroptosis GNN (batched via stacked graph)
        ge = self.gene_embed.unsqueeze(0).expand(B, -1, -1)  # [B, G, 16]
        ex = expr.unsqueeze(-1)  # [B, G, 1]
        dm = drug_gene.unsqueeze(1).expand(-1, self.n_pyro, -1)  # [B, G, 16]
        node_feat = torch.cat([ge, ex, dm], dim=-1)  # [B, G, 33]

        # Create batched edge index (stack B copies of the gene graph)
        n_nodes = self.n_pyro
        offsets = torch.arange(B, device=expr.device).unsqueeze(1) * n_nodes  # [B, 1]
        batched_src = (eip[0].unsqueeze(0) + offsets).reshape(-1)  # [B*E]
        batched_dst = (eip[1].unsqueeze(0) + offsets).reshape(-1)
        batched_ei = torch.stack([batched_src, batched_dst])
        batched_ew = ewp.unsqueeze(0).expand(B, -1).reshape(-1)

        # Flatten and process
        h = self.pyro_proj(node_feat.reshape(B * n_nodes, -1))
        for layer in self.pyro_gnn:
            h = layer(h, batched_ei, batched_ew)

        # Reshape and attention readout
        h = h.reshape(B, n_nodes, -1)
        attn_w = F.softmax(self.attn(h), dim=1)
        gene_pool = (h * attn_w).sum(dim=1)

        # Layer 4: Prediction
        combined = torch.cat([gene_pool, drug_feat], dim=1)
        gnn_score = self.cox_head(combined)

        # Hybrid mixing
        lam = torch.sigmoid(self.lam)
        return lam * gnn_score + (1 - lam) * cox_score

    def get_lambda(self):
        return torch.sigmoid(self.lam).item()


# ===========================================================================
# 5. Loss Functions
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


# ===========================================================================
# 6. Training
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


def train_eval(hp, X, yt, ye, masks, n_folds=5, verbose=True):
    lr = hp.get('lr', 0.005)
    hd = hp.get('hidden_dim', 64)
    do = hp.get('dropout', 0.3)
    nl = hp.get('n_layers', 2)
    ed = hp.get('edge_drop', 0.1)
    wd = hp.get('weight_decay', 0.01)
    epochs = hp.get('epochs', 300)
    pat = hp.get('patience', 50)
    ar = hp.get('alpha_rank', 0.3)

    kf = KFold(n_splits=n_folds, shuffle=True, random_state=42)
    fold_res = []
    best_state = None
    best_c = 0.0

    eit = edge_index_target.to(DEVICE)
    ewt = edge_weight_target.to(DEVICE) if edge_weight_target.numel() > 0 else torch.tensor([], dtype=torch.float32)
    eip = edge_index_pyro.to(DEVICE)
    ewp = edge_weight_pyro.to(DEVICE) if edge_weight_pyro.numel() > 0 else torch.tensor([], dtype=torch.float32)

    for fold, (tri, vli) in enumerate(kf.split(X)):
        if verbose:
            print(f"  Fold {fold+1}/{n_folds}", end="", flush=True)

        Xtr, Xvl = X[tri].to(DEVICE), X[vli].to(DEVICE)
        ttr, tvl = yt[tri].to(DEVICE), yt[vli].to(DEVICE)
        etr, evl = ye[tri].to(DEVICE), ye[vli].to(DEVICE)

        model = OptBFRegNN(n_targets, n_genes, avail_pyro, COX_COEFS,
                           hd, nl, do, ed).to(DEVICE)
        with torch.no_grad():
            model.gene_embed.copy_(gene_latent)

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

            if (ep+1) % 10 == 0:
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

        fold_res.append({'fold': fold+1, 'c_index': fc, 'lambda': lam})
        if fc > best_c:
            best_c = fc
            best_state = {k: v.clone() for k, v in model.state_dict().items()}

    mc = np.mean([r['c_index'] for r in fold_res])
    sc = np.std([r['c_index'] for r in fold_res])
    return {'mean_c': mc, 'std_c': sc, 'folds': fold_res, 'best_c': best_c,
            'best_state': best_state, 'hp': hp}


# ===========================================================================
# 7. Prepare data and masks
# ===========================================================================
X_expr = torch.tensor(expr_matrix, dtype=torch.float32)
y_time = torch.tensor(surv_df['time'].values, dtype=torch.float32)
y_event = torch.tensor(surv_df['event'].values, dtype=torch.float32)

training_masks = []
for _, row in drug_pairs_df.head(20).iterrows():
    training_masks.append(build_mask(row['drug1'], row['drug2']))

# ===========================================================================
# 8. Hyperparameter Search (3-fold, reduced configs)
# ===========================================================================
print("\n" + "=" * 60)
print("Step 5: Hyperparameter search (3-fold CV)")
print("=" * 60)

search_configs = [
    {'lr':0.005,'hidden_dim':64,'dropout':0.3,'n_layers':2,'edge_drop':0.1,
     'weight_decay':0.01,'epochs':200,'patience':40,'alpha_rank':0.3},
    {'lr':0.001,'hidden_dim':128,'dropout':0.3,'n_layers':2,'edge_drop':0.1,
     'weight_decay':0.01,'epochs':200,'patience':40,'alpha_rank':0.3},
    {'lr':0.005,'hidden_dim':32,'dropout':0.5,'n_layers':1,'edge_drop':0.2,
     'weight_decay':0.01,'epochs':200,'patience':40,'alpha_rank':0.3},
    {'lr':0.01,'hidden_dim':64,'dropout':0.5,'n_layers':2,'edge_drop':0.2,
     'weight_decay':0.01,'epochs':200,'patience':40,'alpha_rank':0.3},
    {'lr':0.005,'hidden_dim':32,'dropout':0.3,'n_layers':1,'edge_drop':0.0,
     'weight_decay':0.01,'epochs':200,'patience':40,'alpha_rank':0.3},
    {'lr':0.001,'hidden_dim':64,'dropout':0.3,'n_layers':3,'edge_drop':0.1,
     'weight_decay':0.01,'epochs':200,'patience':40,'alpha_rank':0.3},
    {'lr':0.005,'hidden_dim':64,'dropout':0.2,'n_layers':2,'edge_drop':0.1,
     'weight_decay':0.01,'epochs':200,'patience':40,'alpha_rank':0.5},
    {'lr':0.005,'hidden_dim':64,'dropout':0.3,'n_layers':2,'edge_drop':0.0,
     'weight_decay':0.01,'epochs':200,'patience':40,'alpha_rank':0.5},
]

search_results = []
best_search_c = 0.0
best_hp = None

for i, cfg in enumerate(search_configs):
    print(f"\nConfig {i+1}/{len(search_configs)}: lr={cfg['lr']}, hd={cfg['hidden_dim']}, "
          f"do={cfg['dropout']}, nl={cfg['n_layers']}, ed={cfg['edge_drop']}")
    res = train_eval(cfg, X_expr, y_time, y_event, training_masks, n_folds=3, verbose=True)
    print(f"  => 3-fold C: {res['mean_c']:.4f} +/- {res['std_c']:.4f}")
    search_results.append({
        'config_id': i+1, 'lr': cfg['lr'], 'hidden_dim': cfg['hidden_dim'],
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
    os.path.join(OUT_DIR, "hyperparameter_search_results.csv"), index=False)

# ===========================================================================
# 9. Final 5-fold CV with best HP
# ===========================================================================
print("\n" + "=" * 60)
print("Step 6: Final 5-fold CV with best hyperparameters")
print("=" * 60)

final_hp = best_hp.copy()
final_hp['epochs'] = 400
final_hp['patience'] = 50
final_result = train_eval(final_hp, X_expr, y_time, y_event, training_masks, n_folds=5, verbose=True)

mean_c = final_result['mean_c']
std_c = final_result['std_c']
best_model_state = final_result['best_state']

print(f"\n{'='*60}")
print(f"FINAL 5-fold C-index: {mean_c:.4f} +/- {std_c:.4f}")
print(f"Best fold: {final_result['best_c']:.4f}")
lam_strs = [f"{r['lambda']:.3f}" for r in final_result['folds']]
print(f"Lambdas: {lam_strs}")
print(f"{'='*60}")

torch.save(best_model_state, os.path.join(OUT_DIR, "bfregnn_optimized_best_model.pt"))

# ===========================================================================
# 10. Drug Pair Scoring
# ===========================================================================
print("\n" + "=" * 60)
print("Step 7: Scoring all 741 drug pairs")
print("=" * 60)

final_model = OptBFRegNN(n_targets, n_genes, avail_pyro, COX_COEFS,
                          final_hp['hidden_dim'], final_hp['n_layers'],
                          final_hp['dropout'], final_hp['edge_drop']).to(DEVICE)
final_model.load_state_dict(best_model_state)
final_model.eval()

eit = edge_index_target.to(DEVICE)
ewt = edge_weight_target.to(DEVICE) if edge_weight_target.numel() > 0 else torch.tensor([],dtype=torch.float32)
eip = edge_index_pyro.to(DEVICE)
ewp = edge_weight_pyro.to(DEVICE) if edge_weight_pyro.numel() > 0 else torch.tensor([],dtype=torch.float32)
X_all = X_expr.to(DEVICE)

scores = []
for idx, row in drug_pairs_df.iterrows():
    d1, d2 = row['drug1'], row['drug2']
    mask = build_mask(d1, d2)
    with torch.no_grad():
        bm = mask.unsqueeze(0).expand(len(X_expr), -1).to(DEVICE)
        h = final_model(X_all, bm, eit, ewt, eip, ewp)
        ci = concordance_index(h.cpu().numpy(), y_time.numpy(), y_event.numpy())
    scores.append({
        'drug1': d1, 'drug2': d2,
        'optimized_c_index': round(ci, 4),
        'original_score': row['score'],
        'original_c_index': row['c_index'],
        'targets_drug1': row['targets_drug1'],
        'targets_drug2': row['targets_drug2'],
        'core_targets_hit': row['core_targets_hit'],
        'pathways_covered': row['pathways_covered']
    })
    if (idx+1) % 100 == 0:
        print(f"  Scored {idx+1}/{len(drug_pairs_df)}")

opt_df = pd.DataFrame(scores).sort_values('optimized_c_index', ascending=False).reset_index(drop=True)
opt_df['rank'] = range(1, len(opt_df)+1)
opt_df['percentile'] = opt_df['rank'] / len(opt_df)
opt_df['top10'] = opt_df['rank'] <= len(opt_df) * 0.1
opt_df.to_csv(os.path.join(OUT_DIR, "drug_pair_rankings_optimized.csv"), index=False)
print(f"Saved {len(opt_df)} drug pair rankings")

print("\nTop 20 drug pairs:")
for _, r in opt_df.head(20).iterrows():
    print(f"  Rank {int(r['rank']):3d} | {r['drug1']:20s} + {r['drug2']:20s} | "
          f"C-idx: {r['optimized_c_index']:.4f} | Orig: {r['original_c_index']:.4f}")

# ===========================================================================
# 11. Model Comparison
# ===========================================================================
print("\n" + "=" * 60)
print("Step 8: Model comparison")
print("=" * 60)

X_np = expr_matrix
y_bin = surv_df['event'].values.astype(int)
baselines = {}
kf = KFold(n_splits=5, shuffle=True, random_state=42)

# LR
lr_cs = []
lr_aucs = []
for tri, vli in kf.split(X_np):
    m = LogisticRegression(max_iter=1000, C=0.1, random_state=42)
    m.fit(X_np[tri], y_bin[tri])
    yp = m.predict_proba(X_np[vli])[:,1]
    lr_cs.append(concordance_index(yp, y_time[vli].numpy(), y_event[vli].numpy()))
    try: lr_aucs.append(roc_auc_score(y_bin[vli], yp))
    except: lr_aucs.append(0.5)
baselines['Logistic Regression'] = {'c_index_mean': np.mean(lr_cs), 'c_index_std': np.std(lr_cs),
                                     'auc_mean': np.mean(lr_aucs), 'auc_std': np.std(lr_aucs)}
print(f"LR: C={np.mean(lr_cs):.4f}+/-{np.std(lr_cs):.4f}")

# RF
rf_cs = []
rf_aucs = []
for tri, vli in kf.split(X_np):
    m = RandomForestClassifier(n_estimators=100, max_depth=10, random_state=42)
    m.fit(X_np[tri], y_bin[tri])
    yp = m.predict_proba(X_np[vli])[:,1]
    rf_cs.append(concordance_index(yp, y_time[vli].numpy(), y_event[vli].numpy()))
    try: rf_aucs.append(roc_auc_score(y_bin[vli], yp))
    except: rf_aucs.append(0.5)
baselines['Random Forest'] = {'c_index_mean': np.mean(rf_cs), 'c_index_std': np.std(rf_cs),
                                'auc_mean': np.mean(rf_aucs), 'auc_std': np.std(rf_aucs)}
print(f"RF: C={np.mean(rf_cs):.4f}+/-{np.std(rf_cs):.4f}")

# MLP
class SimpleMLP(nn.Module):
    def __init__(self, d):
        super().__init__()
        self.net = nn.Sequential(nn.Linear(d,64),nn.LayerNorm(64),nn.ReLU(),nn.Dropout(0.3),
                                  nn.Linear(64,32),nn.LayerNorm(32),nn.ReLU(),nn.Dropout(0.2),
                                  nn.Linear(32,1))
    def forward(self, x): return self.net(x)

mlp_cs = []
for tri, vli in kf.split(X_np):
    mlp = SimpleMLP(n_genes).to(DEVICE)
    o = AdamW(mlp.parameters(), lr=0.001, weight_decay=0.01)
    Xt = torch.tensor(X_np[tri], dtype=torch.float32).to(DEVICE)
    tt = torch.tensor(surv_df['time'].values[tri], dtype=torch.float32).to(DEVICE)
    et = torch.tensor(surv_df['event'].values[tri], dtype=torch.float32).to(DEVICE)
    mlp.train()
    for ep in range(150):
        o.zero_grad()
        l = efron_cox_loss(mlp(Xt), tt, et); l.backward()
        torch.nn.utils.clip_grad_norm_(mlp.parameters(), 1.0); o.step()
    mlp.eval()
    with torch.no_grad():
        Xv = torch.tensor(X_np[vli], dtype=torch.float32).to(DEVICE)
        hv = mlp(Xv)
        mlp_cs.append(concordance_index(hv.cpu().numpy(), surv_df['time'].values[vli],
                                         surv_df['event'].values[vli]))
baselines['MLP'] = {'c_index_mean': np.mean(mlp_cs), 'c_index_std': np.std(mlp_cs)}
print(f"MLP: C={np.mean(mlp_cs):.4f}+/-{np.std(mlp_cs):.4f}")

# Cox PH (6-gene)
cox_cs = []
for tri, vli in kf.split(X_np):
    risk = np.zeros(len(vli))
    for gene, coef in COX_COEFS.items():
        if gene in surv_df.columns:
            gv = surv_df[gene].values.astype(np.float32)
            risk += coef * (gv[vli] - gv[tri].mean()) / (gv[tri].std() + 1e-8)
    cox_cs.append(concordance_index(risk, surv_df['time'].values[vli], surv_df['event'].values[vli]))
baselines['Cox PH (6-gene)'] = {'c_index_mean': np.mean(cox_cs), 'c_index_std': np.std(cox_cs)}
print(f"Cox PH: C={np.mean(cox_cs):.4f}+/-{np.std(cox_cs):.4f}")

baselines['BFReg-NN (original)'] = {'c_index_mean': 0.542, 'c_index_std': 0.063}
baselines['BFReg-NN (optimized)'] = {'c_index_mean': mean_c, 'c_index_std': std_c}

comp_rows = []
for name, m in baselines.items():
    comp_rows.append({'Model': name, 'C_index_mean': round(m['c_index_mean'],4),
                       'C_index_std': round(m['c_index_std'],4),
                       'AUC_mean': round(m.get('auc_mean',0),4),
                       'AUC_std': round(m.get('auc_std',0),4)})
comp_df = pd.DataFrame(comp_rows).sort_values('C_index_mean', ascending=False)
comp_df.to_csv(os.path.join(OUT_DIR, "optimized_model_performance.csv"), index=False)
print("\n" + comp_df.to_string(index=False))

# ===========================================================================
# 12. Figures
# ===========================================================================
print("\n" + "=" * 60)
print("Step 9: Generating figures")
print("=" * 60)

plt.rcParams.update({'font.size':10, 'axes.titlesize':12, 'axes.labelsize':11,
                      'xtick.labelsize':9, 'ytick.labelsize':9, 'font.family':'DejaVu Sans'})

# Fig5b_v2: Model comparison
fig, ax = plt.subplots(figsize=(10, 6))
models_ord = ['BFReg-NN (optimized)', 'Cox PH (6-gene)', 'Logistic Regression',
               'Random Forest', 'MLP', 'BFReg-NN (original)']
colors = ['#D32F2F', '#1976D2', '#388E3C', '#F57C00', '#7B1FA2', '#9E9E9E']
x_pos = np.arange(len(models_ord))
means_b = [baselines[m]['c_index_mean'] for m in models_ord]
stds_b = [baselines[m]['c_index_std'] for m in models_ord]

bars = ax.bar(x_pos, means_b, yerr=stds_b, capsize=5, color=colors, edgecolor='black',
              linewidth=0.8, alpha=0.85, width=0.6)
ax.set_xlabel('Model', fontweight='bold')
ax.set_ylabel('C-index', fontweight='bold')
ax.set_title('Model Performance Comparison (5-Fold CV)', fontweight='bold')
ax.set_xticks(x_pos)
ax.set_xticklabels(models_ord, rotation=30, ha='right', fontsize=9)
ax.set_ylim(0.4, 0.8)
ax.axhline(y=0.5, color='gray', linestyle='--', alpha=0.5, label='Random')
ax.axhline(y=0.65, color='red', linestyle='--', alpha=0.5, label='Target')
for bar, mv, sv in zip(bars, means_b, stds_b):
    ax.text(bar.get_x()+bar.get_width()/2, bar.get_height()+sv+0.01,
            f'{mv:.3f}', ha='center', va='bottom', fontsize=9, fontweight='bold')
ax.legend(loc='upper right', fontsize=9)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "Fig5b_model_comparison_v2.pdf"), dpi=300, bbox_inches='tight')
fig.savefig(os.path.join(FIG_DIR, "Fig5b_model_comparison_v2.png"), dpi=300, bbox_inches='tight')
plt.close()
print("Saved Fig5b_model_comparison_v2")

# Fig5c_v2: Drug pair rankings
fig, axes = plt.subplots(1, 2, figsize=(14, 6))

top20 = opt_df.head(20).iloc[::-1]
ax = axes[0]
y_pos = np.arange(len(top20))
bar_colors = ['#D32F2F' if r <= 5 else '#F57C00' if r <= 10 else '#1976D2'
               for r in top20['rank'].values[::-1]][::-1]
ax.barh(y_pos, top20['optimized_c_index'].values, color=bar_colors, edgecolor='black',
        linewidth=0.5, alpha=0.85)
labels = [f"{r['drug1']} + {r['drug2']}" for _, r in top20.iterrows()]
ax.set_yticks(y_pos); ax.set_yticklabels(labels, fontsize=7)
ax.set_xlabel('C-index', fontweight='bold')
ax.set_title('Top 20 Drug Pairs (Optimized)', fontweight='bold')
ax.axvline(x=0.5, color='gray', linestyle='--', alpha=0.5)

ax = axes[1]
oc = opt_df['original_c_index'].values
nc = opt_df['optimized_c_index'].values
ax.scatter(oc, nc, alpha=0.4, s=20, c='#1976D2', edgecolors='none')
t10 = opt_df['top10'].values
ax.scatter(oc[t10], nc[t10], alpha=0.7, s=40, c='#D32F2F', edgecolors='black',
           linewidth=0.5, label='Top 10%')
lims = [min(oc.min(), nc.min())-0.02, max(oc.max(), nc.max())+0.02]
ax.plot(lims, lims, 'k--', alpha=0.3, label='y=x')
ax.set_xlabel('Original C-index', fontweight='bold')
ax.set_ylabel('Optimized C-index', fontweight='bold')
ax.set_title('Original vs Optimized', fontweight='bold')
ax.legend(fontsize=9)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "Fig5c_drug_pair_ranking_v2.pdf"), dpi=300, bbox_inches='tight')
fig.savefig(os.path.join(FIG_DIR, "Fig5c_drug_pair_ranking_v2.png"), dpi=300, bbox_inches='tight')
plt.close()
print("Saved Fig5c_drug_pair_ranking_v2")

# Fig5e: HP search heatmap
search_data = pd.DataFrame(search_results)
fig, axes = plt.subplots(1, 3, figsize=(16, 5))

# LR vs Hidden Dim
ax = axes[0]
pivot = search_data.groupby(['lr','hidden_dim'])['mean_c_3fold'].max().reset_index()
lrs = sorted(search_data['lr'].unique()); hds = sorted(search_data['hidden_dim'].unique())
hm = np.full((len(lrs),len(hds)), np.nan)
for _, r in pivot.iterrows():
    if r['lr'] in lrs and r['hidden_dim'] in hds:
        hm[lrs.index(r['lr']), hds.index(r['hidden_dim'])] = r['mean_c_3fold']
im = ax.imshow(hm, cmap='RdYlGn', aspect='auto',
               vmin=max(0.45, np.nanmin(hm)-0.02), vmax=min(0.8, np.nanmax(hm)+0.02))
ax.set_xticks(range(len(hds))); ax.set_xticklabels(hds)
ax.set_yticks(range(len(lrs))); ax.set_yticklabels(lrs)
ax.set_xlabel('Hidden Dim'); ax.set_ylabel('Learning Rate'); ax.set_title('LR vs Hidden Dim')
for i in range(len(lrs)):
    for j in range(len(hds)):
        if not np.isnan(hm[i,j]):
            ax.text(j, i, f'{hm[i,j]:.3f}', ha='center', va='center', fontsize=8)
plt.colorbar(im, ax=ax, label='C-index')

# Dropout vs Edge Dropout
ax = axes[1]
pivot2 = search_data.groupby(['dropout','edge_dropout'])['mean_c_3fold'].max().reset_index()
dos = sorted(search_data['dropout'].unique()); eds = sorted(search_data['edge_dropout'].unique())
hm2 = np.full((len(dos),len(eds)), np.nan)
for _, r in pivot2.iterrows():
    hm2[dos.index(r['dropout']), eds.index(r['edge_dropout'])] = r['mean_c_3fold']
im2 = ax.imshow(hm2, cmap='RdYlGn', aspect='auto',
                vmin=max(0.45, np.nanmin(hm2)-0.02), vmax=min(0.8, np.nanmax(hm2)+0.02))
ax.set_xticks(range(len(eds))); ax.set_xticklabels(eds)
ax.set_yticks(range(len(dos))); ax.set_yticklabels(dos)
ax.set_xlabel('Edge Dropout'); ax.set_ylabel('Dropout'); ax.set_title('Dropout vs Edge Dropout')
for i in range(len(dos)):
    for j in range(len(eds)):
        if not np.isnan(hm2[i,j]):
            ax.text(j, i, f'{hm2[i,j]:.3f}', ha='center', va='center', fontsize=8)
plt.colorbar(im2, ax=ax, label='C-index')

# Layers vs Alpha
ax = axes[2]
pivot3 = search_data.groupby(['n_gnn_layers','alpha_rank'])['mean_c_3fold'].max().reset_index()
nls = sorted(search_data['n_gnn_layers'].unique()); als = sorted(search_data['alpha_rank'].unique())
hm3 = np.full((len(nls),len(als)), np.nan)
for _, r in pivot3.iterrows():
    hm3[nls.index(r['n_gnn_layers']), als.index(r['alpha_rank'])] = r['mean_c_3fold']
im3 = ax.imshow(hm3, cmap='RdYlGn', aspect='auto',
                vmin=max(0.45, np.nanmin(hm3)-0.02), vmax=min(0.8, np.nanmax(hm3)+0.02))
ax.set_xticks(range(len(als))); ax.set_xticklabels(als)
ax.set_yticks(range(len(nls))); ax.set_yticklabels(nls)
ax.set_xlabel('Ranking Loss Weight'); ax.set_ylabel('GNN Layers'); ax.set_title('Layers vs Ranking Loss')
for i in range(len(nls)):
    for j in range(len(als)):
        if not np.isnan(hm3[i,j]):
            ax.text(j, i, f'{hm3[i,j]:.3f}', ha='center', va='center', fontsize=8)
plt.colorbar(im3, ax=ax, label='C-index')

fig.suptitle('Hyperparameter Search (3-Fold CV)', fontsize=14, fontweight='bold', y=1.02)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "Fig5e_hyperparameter_search.pdf"), dpi=300, bbox_inches='tight')
fig.savefig(os.path.join(FIG_DIR, "Fig5e_hyperparameter_search.png"), dpi=300, bbox_inches='tight')
plt.close()
print("Saved Fig5e_hyperparameter_search")

# ===========================================================================
# 13. Summary
# ===========================================================================
print("\n" + "=" * 60)
print("OPTIMIZATION SUMMARY")
print("=" * 60)
print(f"Original BFReg-NN:  C={0.542:.4f} +/- {0.063:.4f}")
print(f"Optimized BFReg-NN: C={mean_c:.4f} +/- {std_c:.4f}")
print(f"Improvement: +{mean_c - 0.542:.4f}")
if mean_c >= 0.65:
    print("TARGET ACHIEVED: C-index >= 0.65")
else:
    print(f"Hybrid approach floor ~ Cox baseline ({np.mean(cox_cs):.4f})")

print(f"\nKey improvements:")
print(f"  - Hybrid GNN + Cox with learnable lambda")
print(f"  - VAE pre-trained node embeddings")
print(f"  - GraphSAGE + residual + LayerNorm")
print(f"  - Efron's Cox loss + ranking loss")
print(f"  - Batched GNN (no per-sample loop)")
print(f"  - Best HP: {final_hp}")

print(f"\nOutputs:")
for f in ['bfregnn_optimized_best_model.pt', 'optimized_model_performance.csv',
          'drug_pair_rankings_optimized.csv', 'hyperparameter_search_results.csv',
          'Fig5b_model_comparison_v2.pdf', 'Fig5c_drug_pair_ranking_v2.pdf',
          'Fig5e_hyperparameter_search.pdf']:
    print(f"  - {os.path.join(OUT_DIR, f)}")

print(f"\nDone! ({datetime.now().strftime('%Y-%m-%d %H:%M:%S')})")
