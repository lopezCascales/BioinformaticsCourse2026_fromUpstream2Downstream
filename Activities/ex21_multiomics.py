"""Chapter 21 — Multi-omics integration on simulated RNA + protein + methylation with KNOWN factors:
naive concatenation (one view dominates), block scaling (MFA), variance explained per view (MOFA-style),
CCA, late fusion (SNF-like) + spectral clustering, and missing views.
Run: python ex21_multiomics.py
Requires: numpy, pandas, scikit-learn; optional mofapy2
"""
import warnings

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans, SpectralClustering
from sklearn.cross_decomposition import CCA
from sklearn.metrics import adjusted_rand_score

warnings.filterwarnings("ignore")
rng = np.random.default_rng(21)

# ---------------------------------------------------------------
# 0. Latent factors -> three views
#    F1 subtype (shared by all three), F2 shared RNA+methylation, F3 RNA-only, F4 protein-only
# ---------------------------------------------------------------
n = 150
subtype = rng.integers(0, 2, n)
F = np.column_stack([np.where(subtype == 1, 1.0, -1.0) + rng.normal(0, 0.4, n),
                     rng.normal(0, 1, n), rng.normal(0, 1, n), rng.normal(0, 1, n)])
def view(p, loads, noise):
    W = np.zeros((4, p))
    for k, (frac, strength) in loads.items():
        idx = rng.choice(p, int(frac * p), replace=False)
        W[k, idx] = rng.normal(0, strength, idx.size)
    return F @ W + rng.normal(0, noise, (n, p))
rna = view(3000, {0: (0.05, 1.0), 1: (0.10, 1.0), 2: (0.30, 1.5)}, 1.0)        # many features, strong RNA-only factor
prot = view(100, {0: (0.30, 1.0), 3: (0.30, 1.0)}, 0.8)
meth_m = view(1000, {0: (0.10, 0.8), 1: (0.10, 0.8)}, 1.0)                     # M-values
meth_beta = 1 / (1 + 2 ** -meth_m)                                              # what arrays report (0-1)
views = {"RNA": rna, "Protein": prot, "Methylation": np.log2(meth_beta / (1 - meth_beta))}   # beta -> M
print("Views:", {k: v.shape for k, v in views.items()}, "\n")

def center(X): return X - X.mean(0)
def pca(X, k):
    U, S, Vt = np.linalg.svd(center(X), full_matrices=False)
    return U[:, :k] * S[:k], S
def r2_view(Xv, factors):
    """Fraction of a view's variance explained by the factors (regression of all features on factors)."""
    Xc = center(Xv); Fc = center(factors)
    B, *_ = np.linalg.lstsq(Fc, Xc, rcond=None)
    return 1 - ((Xc - Fc @ B) ** 2).sum() / (Xc ** 2).sum()
def corr_true(z):
    return [abs(np.corrcoef(z, F[:, k])[0, 1]) for k in range(4)]

# ---------------------------------------------------------------
# 1. Naive: z-score features, concatenate, PCA
# ---------------------------------------------------------------
Z = {k: (v - v.mean(0)) / v.std(0) for k, v in views.items()}
naive, _ = pca(np.hstack(list(Z.values())), 3)
print("1. Naive concatenation -> PCA:")
print("   |cor| of PC1-3 with true factors F1..F4:", [np.round(corr_true(naive[:, k]), 2).tolist() for k in range(3)])
print("   R² per view explained by PC1:", {k: round(float(r2_view(Z[k], naive[:, :1])), 3) for k in Z})
print("   -> PC1 = the RNA-only factor F3: RNA has 30x more features than protein, so it dominates.")

# ---------------------------------------------------------------
# 2. Block scaling (Multiple Factor Analysis): divide each view by its first singular value
# ---------------------------------------------------------------
blocks = {k: center(v) / np.linalg.svd(center(v), compute_uv=False)[0] for k, v in Z.items()}
mfa, _ = pca(np.hstack(list(blocks.values())), 3)
print("\n2. Block-scaled (MFA) -> PCA:")
print("   |cor| of factor 1 with F1..F4:", np.round(corr_true(mfa[:, 0]), 2).tolist())
print("   ARI k-means(k=2) on factor 1 vs subtype: naive "
      f"{adjusted_rand_score(subtype, KMeans(2, n_init=10, random_state=0).fit_predict(naive[:, :1])):.2f}, "
      f"MFA {adjusted_rand_score(subtype, KMeans(2, n_init=10, random_state=0).fit_predict(mfa[:, :1])):.2f}")

# ---------------------------------------------------------------
# 3. MOFA-style table: variance explained per factor (rows) and per view (columns)
# ---------------------------------------------------------------
tab = pd.DataFrame({k: [r2_view(Z[k], mfa[:, [j]]) for j in range(3)] for k in Z},
                   index=[f"Factor{j+1}" for j in range(3)]).round(3)
print("\n3. Variance explained (R²) per factor x view (read it like MOFA's plot_variance_explained):")
print(tab.to_string())
print("   shared factor = non-zero in several views; view-specific = one column only")

# ---------------------------------------------------------------
# 4. CCA between RNA and protein: the axis they share
# ---------------------------------------------------------------
rna_pc, _ = pca(Z["RNA"], 20)
tr = rng.permutation(n) < 100; te = ~tr                     # 100 train / 50 held-out samples
print("\n4. CCA RNA vs Protein (train on 100 samples, evaluate on 50 held-out):")
for label, Y in [("all 100 proteins", Z["Protein"]), ("top 10 protein PCs", pca(Z["Protein"], 10)[0])]:
    cca = CCA(n_components=1, max_iter=2000).fit(rna_pc[tr], Y[tr])
    u_tr, v_tr = cca.transform(rna_pc[tr], Y[tr]); u_te, v_te = cca.transform(rna_pc[te], Y[te])
    print(f"   {label:<20} canonical r train = {np.corrcoef(u_tr[:, 0], v_tr[:, 0])[0,1]:.2f}, "
          f"held-out = {np.corrcoef(u_te[:, 0], v_te[:, 0])[0,1]:.2f}, |cor| with F1 (held-out) = "
          f"{abs(np.corrcoef(u_te[:, 0], F[te, 0])[0,1]):.2f}")
print("   -> with p close to n, CCA finds a perfect correlation in ANY data (overfitting): reduce dimensions,\n"
      "      regularise (rCCA, sparse CCA, DIABLO) and always report held-out correlation.")

# ---------------------------------------------------------------
# 5. Late integration: per-view similarity networks, fused (SNF-like average), spectral clustering
# ---------------------------------------------------------------
def affinity(X, k=20):
    pcs, _ = pca(X, 10)
    D = np.linalg.norm(pcs[:, None] - pcs[None], axis=2)
    sigma = np.sort(D, 1)[:, k][:, None]
    W = np.exp(-D ** 2 / (sigma * sigma.T))
    return W / W.sum(1, keepdims=True)
A = {k: affinity(v) for k, v in Z.items()}
fused = sum(A.values()) / len(A)
for _ in range(10):                                   # simple cross-diffusion: each network learns from the others
    fused = 0.5 * fused + 0.5 * sum(a @ fused @ a.T for a in A.values()) / len(A)
fused = (fused + fused.T) / 2
print("\n5. Spectral clustering (k=2), ARI vs subtype:")
for name, W in list(A.items()) + [("FUSED", fused)]:
    lab = SpectralClustering(2, affinity="precomputed", random_state=0).fit_predict((W + W.T) / 2)
    print(f"   {name:<12} {adjusted_rand_score(subtype, lab):.2f}")

# ---------------------------------------------------------------
# 6. Missing views
# ---------------------------------------------------------------
has_prot = rng.random(n) > 0.25
print(f"\n6. 25% of samples lack protein: complete-case analysis keeps {has_prot.sum()}/{n} samples."
      "\n   MOFA2/MOFA+ handle missing views natively; SNF needs complete data (NEMO handles partial).")

try:
    from mofapy2.run.entry_point import entry_point     # noqa: F401
    print("   (mofapy2 installed: see the commented MOFA call in the chapter text)")
except ImportError:
    print("   (mofapy2 not installed: pip install mofapy2 to fit a real MOFA model)")

# ---------------------------------------------------------------
# YOUR TURN
# 1. Remove the block scaling but keep z-scoring: which factor wins? Then scale each view by 1/sqrt(n_features).
# 2. Give methylation raw beta values instead of M-values. What changes in variance explained?
# 3. Add a batch that affects all views for half the samples: does the 'shared' factor become batch?
# ---------------------------------------------------------------
