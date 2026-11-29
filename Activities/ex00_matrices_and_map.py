"""Chapter 00 — Matrices and functional programming (Python)
Run: python ex00_matrices_and_map.py
Requires: numpy, pandas, scikit-learn
"""
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA

rng = np.random.default_rng(42)

# ---------------------------------------------------------------
# 1. A gene x sample matrix
# ---------------------------------------------------------------
n_genes, n_samples = 500, 8
group = np.array(["ctrl"] * 4 + ["treat"] * 4)

# negative binomial with mean mu and dispersion 'size' (like rnbinom in R)
mu, size = 100, 5
counts = rng.negative_binomial(size, size / (size + mu), (n_genes, n_samples))
counts[:50, group == "treat"] *= 4

counts = pd.DataFrame(counts,
                      index=[f"gene{i+1}" for i in range(n_genes)],
                      columns=[f"S{j+1}" for j in range(n_samples)])
print("Dimensions:", counts.shape)


# ---------------------------------------------------------------
# 2. Loop vs functional style
# ---------------------------------------------------------------
def summarise_sample(x):
    return {"lib_size": x.sum(), "detected": (x > 0).sum(), "median": x.median()}

res_loop = []
for col in counts.columns:
    res_loop.append(summarise_sample(counts[col]))

res_comp = [summarise_sample(counts[c]) for c in counts.columns]   # comprehension
res_apply = counts.apply(summarise_sample).tolist()                # pandas

assert res_loop == res_comp == res_apply
print("Loop, comprehension and apply give the same result ✔")

qc_table = pd.DataFrame(res_comp, index=counts.columns)
print(qc_table)

# ---------------------------------------------------------------
# 3. PCA
# ---------------------------------------------------------------
logc = np.log2(counts + 1)
pca = PCA(n_components=2)
pcs = pca.fit_transform(logc.T - logc.T.mean())      # samples in rows, centred
print("Variance explained PC1/PC2:", np.round(100 * pca.explained_variance_ratio_, 1), "%")
print(pd.DataFrame({"group": group, "PC1": np.round(pcs[:, 0], 2)}, index=counts.columns))

# ---------------------------------------------------------------
# YOUR TURN
# 1. Compute the coefficient of variation per gene without loops (hint: axis=1).
# 2. Do the PCA "by hand" with np.linalg.svd and compare with sklearn.
# 3. Plot PC1 vs PC2 with matplotlib, coloured by group.
# ---------------------------------------------------------------
