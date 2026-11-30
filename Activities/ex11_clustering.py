"""Chapter 11 — Clustering: k-means, hierarchical, GMM, density, graph (Leiden); choosing k; stability.
Run: python ex11_clustering.py
Requires: numpy, scikit-learn, scipy; optional igraph + leidenalg (graph clustering)
"""
import warnings

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from sklearn.cluster import DBSCAN, HDBSCAN, KMeans
from sklearn.metrics import adjusted_rand_score as ARI
from sklearn.metrics import normalized_mutual_info_score as NMI
from sklearn.metrics import silhouette_score
from sklearn.mixture import GaussianMixture
from sklearn.neighbors import kneighbors_graph

warnings.filterwarnings("ignore")
rng = np.random.default_rng(11)

# ---------------------------------------------------------------
# Data in a 10-D "PC space": 4 groups of unequal size and shape
# ---------------------------------------------------------------
def make_data():
    parts, labels = [], []
    specs = [(400, [0, 0], 1.0), (150, [6, 0], 0.6), (60, [3, 5], 0.4)]        # n, centre, sd
    for k, (n, c, sd) in enumerate(specs):
        x = rng.normal(0, sd, (n, 10)); x[:, :2] += c
        parts.append(x); labels += [k] * n
    t = rng.uniform(-4, 4, 200)                                                 # elongated group
    x = rng.normal(0, 0.3, (200, 10)); x[:, 0] += t; x[:, 1] += -6 + 0.3 * t
    parts.append(x); labels += [3] * 200
    return np.vstack(parts), np.array(labels)

X, truth = make_data()
print(f"{len(X)} cells, true group sizes {np.bincount(truth).tolist()}\n")

# ---------------------------------------------------------------
# 1. Choosing k for k-means: inertia (elbow) and silhouette
# ---------------------------------------------------------------
print("1. k-means: k, inertia, silhouette, ARI vs truth")
for k in range(2, 8):
    km = KMeans(k, n_init=10, random_state=0).fit(X)
    print(f"   k={k}  inertia={km.inertia_:9.0f}  silhouette={silhouette_score(X, km.labels_):.3f}  ARI={ARI(truth, km.labels_):.2f}")

# ---------------------------------------------------------------
# 2. Compare algorithms at their 'best' settings
# ---------------------------------------------------------------
print("\n2. Algorithms (ARI / NMI vs truth, n clusters found)")
results = {}
results["k-means k=4"] = KMeans(4, n_init=10, random_state=0).fit_predict(X)
for method in ("ward", "complete", "average", "single"):
    results[f"hclust {method}"] = fcluster(linkage(X, method), 4, "maxclust")
gmm_bic = {k: GaussianMixture(k, covariance_type="full", random_state=0).fit(X).bic(X) for k in range(2, 8)}
k_best = min(gmm_bic, key=gmm_bic.get)
results[f"GMM (BIC picks k={k_best})"] = GaussianMixture(k_best, random_state=0).fit_predict(X)
results["DBSCAN eps=1.2"] = DBSCAN(eps=1.2, min_samples=10).fit_predict(X)
results["HDBSCAN"] = HDBSCAN(min_cluster_size=30).fit_predict(X)

try:
    import igraph as ig
    import leidenalg

    def leiden(X, k=15, res=1.0, seed=0):
        A = kneighbors_graph(X, k, mode="connectivity", include_self=False)
        A = A.maximum(A.T)                                     # symmetrise the kNN graph
        src, dst = A.nonzero()
        g = ig.Graph(n=X.shape[0], edges=list(zip(src[src < dst], dst[src < dst])))
        part = leidenalg.find_partition(g, leidenalg.RBConfigurationVertexPartition,
                                        resolution_parameter=res, seed=seed)
        return np.array(part.membership)
    for res in (0.05, 0.2, 1.0):
        results[f"Leiden res={res}"] = leiden(X, res=res)
except ImportError:
    leiden = None
    print("   (igraph/leidenalg not installed: skipping graph clustering)")

for name, lab in results.items():
    n_cl = len(set(lab) - {-1})
    noise = f", {np.mean(lab == -1)*100:.0f}% noise" if (lab == -1).any() else ""
    print(f"   {name:<26} ARI={ARI(truth, lab):.2f}  NMI={NMI(truth, lab):.2f}  clusters={n_cl}{noise}")

# ---------------------------------------------------------------
# 3. Clusters appear even when there is NO structure
# ---------------------------------------------------------------
blob = rng.normal(0, 1, (800, 10))
print("\n3. A single homogeneous Gaussian blob:")
print(f"   k-means k=4 silhouette = {silhouette_score(blob, KMeans(4, n_init=10, random_state=0).fit_predict(blob)):.3f}"
      "  (low, but it still returns 4 clusters)")
if leiden:
    print(f"   Leiden res=1.0 finds {len(set(leiden(blob)))} 'clusters' in pure noise")

# ---------------------------------------------------------------
# 4. Stability: subsample 80% and compare labels (ARI between runs)
# ---------------------------------------------------------------
def stability(X, fit, n=10):
    full = fit(X)
    scores = []
    for _ in range(n):
        idx = rng.choice(len(X), int(0.8 * len(X)), replace=False)
        scores.append(ARI(full[idx], fit(X[idx])))
    return np.mean(scores), np.std(scores)

print("\n4. Stability (mean ARI between full data and 80% subsamples)")
for name, fit in [("k-means k=4 (real data)", lambda d: KMeans(4, n_init=10).fit_predict(d)),
                  ("k-means k=8 (real data)", lambda d: KMeans(8, n_init=10).fit_predict(d)),
                  ("k-means k=4 (noise blob)", None)]:
    data = blob if "blob" in name else X
    f = fit or (lambda d: KMeans(4, n_init=10).fit_predict(d))
    m, s = stability(data, f)
    print(f"   {name:<26} {m:.2f} ± {s:.2f}")
print("   -> real structure is stable; over-clustering and noise clusters are not.")

# ---------------------------------------------------------------
# YOUR TURN
# 1. Why does single linkage fail here ('chaining')? Make the elongated group longer
#    (t in -12..12): does k-means still recover it, or does it cut it into pieces? Why?
# 2. Scale the small cluster down to 20 cells: which methods still find it?
# 3. In scanpy: sc.pp.neighbors + sc.tl.leiden at several resolutions; use clustree-like
#    comparisons (ARI between resolutions) to choose one.
# ---------------------------------------------------------------
