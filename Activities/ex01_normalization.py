"""Chapter 01 — Normalization implemented by hand (Python)
Run: python ex01_normalization.py
Requires: numpy, pandas
"""
import numpy as np
import pandas as pd

rng = np.random.default_rng(1)

# ---------------------------------------------------------------
# 1. Simulated data: depth, length and composition
# ---------------------------------------------------------------
n_genes = 1000
gene_len_kb = rng.uniform(0.5, 10, n_genes)
true_expr = rng.lognormal(3, 1, n_genes)

def simulate_sample(depth, expr):
    p = expr * gene_len_kb
    return rng.multinomial(int(depth), p / p.sum())

expr_B = true_expr.copy()
expr_B[:5] *= 200                       # 5 huge genes in B only

counts = pd.DataFrame({
    "A1": simulate_sample(5e6, true_expr),
    "A2": simulate_sample(10e6, true_expr),
    "B1": simulate_sample(5e6, expr_B),
    "B2": simulate_sample(20e6, expr_B),
}, index=[f"g{i+1}" for i in range(n_genes)])

# ---------------------------------------------------------------
# 2. Methods
# ---------------------------------------------------------------
def cpm(x):
    return x / x.sum() * 1e6

def rpkm(x, len_kb):
    return (x / (x.sum() / 1e6)).div(len_kb, axis=0)

def tpm(x, len_kb):
    rate = x.div(len_kb, axis=0)
    return rate / rate.sum() * 1e6

def deseq_size_factors(x):
    x = x[(x > 0).all(axis=1)]
    log_geo_mean = np.log(x).mean(axis=1)
    return np.exp(np.log(x).sub(log_geo_mean, axis=0).median())

CPM, RPKM, TPM = cpm(counts), rpkm(counts, gene_len_kb), tpm(counts, gene_len_kb)
sf = deseq_size_factors(counts)
DESEQ = counts / sf

# ---------------------------------------------------------------
# 3. Checks
# ---------------------------------------------------------------
print("TPM sum :", TPM.sum().round().tolist())
print("RPKM sum:", RPKM.sum().round().tolist(), " <- not constant\n")

lib = counts.sum()
print("Naive factors (lib size):", (lib / lib.mean()).round(2).tolist())
print("DESeq2 factors          :", (sf / sf.mean()).round(2).tolist())

unchanged = counts.index[5:]
def lfc(m):
    a = m.loc[unchanged, ["A1", "A2"]].mean(axis=1)
    b = m.loc[unchanged, ["B1", "B2"]].mean(axis=1)
    return np.median(np.log2((b + 1) / (a + 1)))

print("\nMedian log2FC in unchanged genes (ideal = 0):")
print(f"  CPM   : {lfc(CPM):.3f}  <- composition bias")
print(f"  DESeq2: {lfc(DESEQ):.3f}")

# ---------------------------------------------------------------
# 4. z-score vs min-max vs robust
# ---------------------------------------------------------------
x = np.append(rng.normal(10, 2, 50), 60)
zscore = (x - x.mean()) / x.std(ddof=1)
minmax = (x - x.min()) / (x.max() - x.min())
q1, q3 = np.percentile(x, [25, 75])
robust = (x - np.median(x)) / (q3 - q1)
print("\nRange of the 50 normal values after scaling:")
for name, v in [("z-score", zscore), ("min-max", minmax), ("robust", robust)]:
    print(f"  {name}: {v[:50].min():.2f} .. {v[:50].max():.2f}")
# sklearn equivalents: StandardScaler, MinMaxScaler, RobustScaler

# ---------------------------------------------------------------
# YOUR TURN
# 1. Implement a simplified TMM (see the R script).
# 2. Use pydeseq2 (pip install pydeseq2) and compare its size factors with yours.
# 3. Apply np.log1p and np.sqrt to a column and check skewness with scipy.stats.skew.
# ---------------------------------------------------------------
