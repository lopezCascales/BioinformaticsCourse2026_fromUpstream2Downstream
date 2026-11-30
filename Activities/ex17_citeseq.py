"""Chapter 17 — CITE-seq: ADT normalisation (CLR both margins, dsb from empty droplets),
HTO demultiplexing, and why protein + RNA together resolve CD4 vs CD8 T cells.
Run: python ex17_citeseq.py
Requires: numpy, pandas, scikit-learn
"""
import warnings

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_rand_score
from sklearn.mixture import GaussianMixture

warnings.filterwarnings("ignore")
rng = np.random.default_rng(17)

# ---------------------------------------------------------------
# 0. Simulate cells (+ empty droplets) with RNA, ADT and HTO counts
# ---------------------------------------------------------------
types = ["CD4T", "CD8T", "B", "Mono"]
proteins = ["CD3", "CD4", "CD8", "CD19", "CD14", "CD16", "CD45RA", "HLA-DR", "IsoG1", "IsoG2b"]
positive = {"CD4T": ["CD3", "CD4", "CD45RA"], "CD8T": ["CD3", "CD8", "CD45RA"],
            "B": ["CD19", "HLA-DR", "CD45RA"], "Mono": ["CD14", "CD16", "HLA-DR", "CD4"]}   # monocytes are CD4-dim
ambient = pd.Series(rng.uniform(3, 15, len(proteins)), index=proteins)      # free antibody per protein
n_cells, n_empty, G = 2000, 6000, 800
ctype = rng.choice(types, n_cells, p=[0.35, 0.2, 0.2, 0.25])
tech = rng.lognormal(0, 0.4, n_cells)                                        # cell-specific technical factor

ADT = np.zeros((n_cells, len(proteins)))
for i, t in enumerate(ctype):
    mu = ambient * 2.0 * tech[i]                                             # non-specific binding inside a cell
    for p in positive[t]:
        mu[p] += rng.lognormal(np.log(300 if p != "CD4" or t != "Mono" else 60), 0.4) * tech[i]
    ADT[i] = rng.poisson(mu)
EMPTY = rng.poisson(np.tile(ambient.to_numpy(), (n_empty, 1)) * rng.lognormal(0, 0.3, (n_empty, 1)))

# RNA: CD4T and CD8T differ by only 3 weak genes (that's realistic: CD4/CD8A transcripts are sparse)
base = rng.lognormal(-0.5, 1, G)
rna_markers = {"CD4T": range(0, 3), "CD8T": range(3, 6), "B": range(10, 40), "Mono": range(40, 80)}
T_common = range(80, 110)
RNA = np.zeros((n_cells, G))
for i, t in enumerate(ctype):
    mu = base.copy()
    mu[list(rna_markers[t])] *= (2.0 if t in ("CD4T", "CD8T") else 8)
    if t in ("CD4T", "CD8T"):
        mu[list(T_common)] *= 8
    RNA[i] = rng.poisson(mu / mu.sum() * rng.lognormal(7.5, 0.3))

# HTOs: 3 hashed samples; 6% doublets (two hashtags), 4% negatives (poor staining)
sample = rng.integers(0, 3, n_cells)
HTO = rng.poisson(20, (n_cells, 3)).astype(float)
status = np.array(["singlet"] * n_cells, dtype=object)
for i in range(n_cells):
    r = rng.random()
    if r < 0.04:
        status[i] = "negative"; continue
    HTO[i, sample[i]] += rng.lognormal(np.log(400), 0.5)
    if r < 0.10:
        other = (sample[i] + rng.integers(1, 3)) % 3
        HTO[i, other] += rng.lognormal(np.log(400), 0.5); status[i] = "doublet"
HTO = rng.poisson(HTO)
print(f"{n_cells} cells, {n_empty} empty droplets, {len(proteins)} ADTs (2 isotypes), 3 HTOs\n")

# ---------------------------------------------------------------
# 1. Normalisations
# ---------------------------------------------------------------
def clr(x, margin):
    """Seurat's CLR: log1p(x / geometric-mean-like), margin 1 = per feature across cells, 2 = per cell."""
    x = np.asarray(x, float)
    if margin == 2:                                               # within each cell (row)
        gm = np.exp(np.log1p(x).mean(axis=1, keepdims=True))
    else:                                                         # each feature (column) across cells
        gm = np.exp(np.log1p(x).mean(axis=0, keepdims=True))
    return np.log1p(x / gm)

def dsb(cells, empty, isotype_idx, pseudocount=10):
    """dsb (Mulè et al. 2022), simplified:
    step 1: z-score each protein against EMPTY droplets (ambient background)
    step 2: per cell, technical component = mean of [background mean from a 2-component GMM, isotypes]
            and regress it out of every protein."""
    lc, le = np.log(cells + pseudocount), np.log(empty + pseudocount)
    z = (lc - le.mean(0)) / le.std(0)
    mu1 = np.empty(len(z))
    for i, row in enumerate(z):
        g = GaussianMixture(2, random_state=0).fit(row.reshape(-1, 1))
        mu1[i] = g.means_.min()
    techvar = np.column_stack([mu1, z[:, isotype_idx]]).mean(axis=1)
    beta = np.polyfit(techvar, z, 1)[0]                           # slope per protein
    return z - np.outer(techvar - techvar.mean(), beta), techvar

norms = {"log1p raw": np.log1p(ADT), "CLR margin=1 (per protein)": clr(ADT, 1),
         "CLR margin=2 (per cell)": clr(ADT, 2)}
dsb_vals, techvar = dsb(ADT, EMPTY, [proteins.index("IsoG1"), proteins.index("IsoG2b")])
norms["dsb"] = dsb_vals
print(f"dsb technical component correlates with the true cell technical factor: r = {np.corrcoef(techvar, np.log(tech))[0,1]:.2f}")

# separation of positive vs negative cells per protein: d' = (mean_pos - mean_neg) / pooled sd
def dprime(v, p):
    pos = np.array([p in positive[t] for t in ctype])
    a, b = v[pos], v[~pos]
    return (a.mean() - b.mean()) / np.sqrt((a.var() + b.var()) / 2)

print("\n1. Separation d' (positive vs negative cells) per protein:")
tab = pd.DataFrame({k: [dprime(v[:, j], p) for j, p in enumerate(proteins[:8])] for k, v in norms.items()},
                   index=proteins[:8]).round(2)
print(tab.to_string())
isB = np.array([t == "B" for t in ctype]); j = proteins.index("CD19")
print(f"   dsb units = SDs above EMPTY-droplet background: CD19 in non-B cells {dsb_vals[~isB, j].mean():.1f}, "
      f"in B cells {dsb_vals[isB, j].mean():.1f}\n"
      "   (cells hold more non-specific antibody than empty droplets, so negatives sit ~1-2, positives far above)")

# ---------------------------------------------------------------
# 2. HTO demultiplexing (HTODemux-like): CLR per HTO, threshold from the background cluster
# ---------------------------------------------------------------
h = clr(HTO, 1)
pos = np.zeros_like(h, bool)
for j in range(3):
    km = KMeans(2, n_init=10, random_state=0).fit(h[:, [j]])
    low = km.labels_ == np.argmin(km.cluster_centers_.ravel())
    thr = np.quantile(h[low, j], 0.99)                       # Seurat fits an NB to the low cluster; 99% quantile
    pos[:, j] = h[:, j] > thr
n_pos = pos.sum(1)
call = np.where(n_pos == 0, "negative", np.where(n_pos > 1, "doublet", "singlet"))
assigned = np.where(call == "singlet", pos.argmax(1), -1)
print(f"\n2. HTO demux: call accuracy {np.mean(call == status):.3f}; "
      f"singlets assigned to the right sample {np.mean(assigned[status == 'singlet'] == sample[status == 'singlet']):.3f}")
print(pd.crosstab(pd.Series(status, name="truth"), pd.Series(call, name="called")))

# ---------------------------------------------------------------
# 3. Clustering: RNA only vs ADT only vs RNA + ADT (weighted concatenation of PCs)
# ---------------------------------------------------------------
lr = np.log1p(RNA / RNA.sum(1, keepdims=True) * 1e4)
rna_pc = PCA(15, random_state=0).fit_transform((lr - lr.mean(0)) / (lr.std(0) + 1e-9))
adt_pc = PCA(5, random_state=0).fit_transform(dsb_vals[:, :8])
def scale(m): return m / np.sqrt((m ** 2).sum(1).mean())
joint = np.hstack([scale(rna_pc), scale(adt_pc)])
print("\n3. k-means (k=4) ARI vs true cell type:")
for name, emb in [("RNA only", rna_pc), ("ADT only (dsb)", adt_pc), ("RNA + ADT", joint)]:
    lab = KMeans(4, n_init=10, random_state=0).fit_predict(emb)
    t_mask = np.isin(ctype, ["CD4T", "CD8T"])
    print(f"   {name:<16} ARI all = {adjusted_rand_score(ctype, lab):.2f}   "
          f"ARI within T cells (CD4 vs CD8) = {adjusted_rand_score(ctype[t_mask], lab[t_mask]):.2f}")
print("   -> CD4/CD8 T cells barely differ in RNA; the protein layer separates them. Seurat WNN / totalVI do this properly.")

# ---------------------------------------------------------------
# YOUR TURN
# 1. Give B cells 3x the technical factor. Which normalisation is most affected? (CLR margin=2 vs dsb)
# 2. Remove the isotype controls from dsb (use only mu1). Does the technical correction still work?
# 3. Real data: dsb::DSBNormalizeProtein (R) or muon.prot.pp.dsb (Python) with raw (unfiltered) matrices.
# ---------------------------------------------------------------
