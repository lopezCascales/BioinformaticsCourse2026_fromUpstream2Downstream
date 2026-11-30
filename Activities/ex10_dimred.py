"""Chapter 10 — Dimensionality reduction: PCA by hand, preprocessing, number of PCs, t-SNE/UMAP checks.
Run: python ex10_dimred.py
Requires: numpy, scipy, scikit-learn; optional umap-learn
"""
import warnings

import numpy as np
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
from sklearn.manifold import TSNE, trustworthiness
from sklearn.neighbors import NearestNeighbors

warnings.filterwarnings("ignore")
rng = np.random.default_rng(10)
N, G = 300, 2000
group = np.repeat([0, 1, 2], 100)
gradient = rng.uniform(0, 1, N)                      # e.g. differentiation / time
libsize = rng.lognormal(0, 0.5, N)

base = rng.lognormal(2, 1.2, G)                      # gene means (a few very high)
logfc = np.zeros((3, G))
logfc[0, :60], logfc[1, 60:120], logfc[2, 120:180] = 1.5, 1.5, 1.5    # group marker genes
grad_genes = slice(180, 230)
mu = base * libsize[:, None] * np.exp(logfc[group])
mu[:, grad_genes] *= np.exp(2 * gradient[:, None])
counts = rng.negative_binomial(5, 5 / (5 + mu))
logx = np.log2(counts / counts.sum(1, keepdims=True) * 1e4 + 1)   # library-size normalise + log


def pca_svd(X, k=10):
    Xc = X - X.mean(0)
    U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
    return U[:, :k] * S[:k], Vt[:k].T, S**2 / (S**2).sum()


# ---------------------------------------------------------------
# 1. SVD by hand == library PCA
# ---------------------------------------------------------------
scores, loadings, var = pca_svd(logx)
sk = PCA(10, svd_solver="full").fit(logx)     # "auto" may pick an approximate randomized solver
assert np.allclose(var[:10], sk.explained_variance_ratio_)
assert np.allclose(np.abs(scores[:, 0]), np.abs(sk.transform(logx)[:, 0]))
print("1. Variance explained PC1-5 (%):", np.round(100 * var[:5], 1), " (SVD == sklearn, up to sign)")

# ---------------------------------------------------------------
# 2. Preprocessing: raw vs log vs log+scale
# ---------------------------------------------------------------
print("\n2. What drives PC1?")
for label, X in [("raw counts", counts.astype(float)), ("log-normalised", logx),
                 ("log + scaled", (logx - logx.mean(0)) / (logx.std(0) + 1e-9))]:
    sc, ld, v = pca_svd(X, 2)
    top = np.argsort(-np.abs(ld[:, 0]))[:20]
    in_markers = np.mean(top < 230)
    r_lib = abs(np.corrcoef(sc[:, 0], np.log(libsize))[0, 1])
    print(f"  {label:<15} PC1 var {100*v[0]:5.1f}%  top-20 loadings that are simulated signal genes: "
          f"{100*in_markers:3.0f}%   |cor(PC1, log libsize)| = {r_lib:.2f}")

# ---------------------------------------------------------------
# 3. Parallel analysis: keep PCs above permuted variance
# ---------------------------------------------------------------
_, _, var_real = pca_svd(logx, 20)
perm_var = []
for _ in range(5):
    Xp = np.column_stack([rng.permutation(logx[:, j]) for j in range(G)])
    perm_var.append(pca_svd(Xp, 20)[2][:20])
thr = np.percentile(perm_var, 95, axis=0)
n_keep = int(np.argmax(var_real[:20] <= thr)) if np.any(var_real[:20] <= thr) else 20
print(f"\n3. Parallel analysis keeps {n_keep} PCs. Simulated signal needs 3 (2 for 3 groups + 1 gradient);\n"
      "   extra PCs here carry technical structure (count mean-variance) -> check their loadings!")

# ---------------------------------------------------------------
# 4. Loadings: who drives PC1 / PC2?
# ---------------------------------------------------------------
for pc in (0, 1, 2):
    top = np.argsort(-np.abs(loadings[:, pc]))[:10]
    print(f"4. PC{pc+1} top genes (indices): {sorted(top.tolist())}")
print("   markers: group0 0-59, group1 60-119, group2 120-179, gradient 180-229")

# ---------------------------------------------------------------
# 5. t-SNE / UMAP and how to judge them
# ---------------------------------------------------------------
pcs = scores[:, :max(n_keep, 5)]
D_high = np.linalg.norm(pcs[:, None] - pcs[None], axis=2)[np.triu_indices(N, 1)]

def knn_preserved(A, B, k=15):
    ia = NearestNeighbors(n_neighbors=k + 1).fit(A).kneighbors(A, return_distance=False)[:, 1:]
    ib = NearestNeighbors(n_neighbors=k + 1).fit(B).kneighbors(B, return_distance=False)[:, 1:]
    return np.mean([len(set(a) & set(b)) / k for a, b in zip(ia, ib)])

def report(name, emb):
    d2 = np.linalg.norm(emb[:, None] - emb[None], axis=2)[np.triu_indices(N, 1)]
    print(f"  {name:<24} trustworthiness {trustworthiness(pcs, emb, n_neighbors=15):.3f}  "
          f"kNN kept {knn_preserved(pcs, emb):.2f}  Spearman(dist) {spearmanr(D_high, d2)[0]:.2f}")

print("\n5. Embedding quality (vs PC space):")
report("PCA 2D", pcs[:, :2])
for perp in (5, 30, 100):
    report(f"t-SNE perplexity={perp}", TSNE(perplexity=perp, init="pca", random_state=0).fit_transform(pcs))
try:
    import umap
    for nn in (5, 15, 100):
        report(f"UMAP n_neighbors={nn}", umap.UMAP(n_neighbors=nn, random_state=0).fit_transform(pcs))
except ImportError:
    print("  (umap-learn not installed)")
print("  -> t-SNE/UMAP keep local neighbours better; PCA keeps global distances better.")

# ---------------------------------------------------------------
# YOUR TURN
# 1. Plot PC1 vs PC2 coloured by group, and PC3 vs gradient. Which PC is the gradient?
# 2. Select the top 500 most variable genes before PCA. Does parallel analysis change?
# 3. Run t-SNE with 3 random seeds; do clusters keep their relative positions?
# 4. Remove the libsize normalisation and see PC1 correlate with depth.
# ---------------------------------------------------------------
