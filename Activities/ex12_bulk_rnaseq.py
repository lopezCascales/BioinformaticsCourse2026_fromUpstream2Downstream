"""Chapter 12 — Bulk RNA-seq differential expression end-to-end with PyDESeq2, on simulated counts
with KNOWN truth, so you can measure what the decisions do.
Run: python ex12_bulk_rnaseq.py
Requires: numpy, pandas, scipy, statsmodels, pydeseq2 (pip install pydeseq2)
"""
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

warnings.filterwarnings("ignore")
rng = np.random.default_rng(12)

# ---------------------------------------------------------------
# 0. Simulate: 2 conditions x 2 batches x 3 replicates, 10% DE genes
# ---------------------------------------------------------------
G = 5000
meta = pd.DataFrame({"condition": np.repeat(["ctrl", "treat"], 6),
                     "batch": np.tile(np.repeat(["b1", "b2"], 3), 2)},
                    index=[f"S{i+1:02d}" for i in range(12)])
base = rng.lognormal(4, 1.8, G)                                 # mean expression (wide range)
true_lfc = np.zeros(G)
de = rng.choice(G, 500, replace=False)
true_lfc[de] = rng.choice([-1, 1], 500) * rng.uniform(0.5, 2.5, 500)
batch_lfc = rng.normal(0, 0.5, G)
disp = 0.04 + 2 / base                                           # dispersion trend: higher for low counts
size_f = rng.uniform(0.6, 1.6, 12)
log2mu = (np.log2(base)[None, :] + true_lfc[None, :] * (meta.condition == "treat").to_numpy()[:, None]
          + batch_lfc[None, :] * (meta.batch == "b2").to_numpy()[:, None])
mu = size_f[:, None] * 2 ** log2mu
counts = rng.negative_binomial(1 / disp, 1 / (1 + disp * mu))
counts = pd.DataFrame(counts, index=meta.index, columns=[f"g{j}" for j in range(G)])   # samples x genes
truth = pd.Series(true_lfc != 0, index=counts.columns)

# ---------------------------------------------------------------
# 1. Pre-filter low counts (>= 10 counts in >= 3 samples = smallest group size)
# ---------------------------------------------------------------
keep = (counts >= 10).sum(0) >= 3
counts_f = counts.loc[:, keep]
print(f"1. Genes kept after pre-filtering: {keep.sum()} / {G}")


def run(design):
    dds = DeseqDataSet(counts=counts_f, metadata=meta, design=design, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["condition", "treat", "ctrl"], quiet=True)
    st.summary()
    return dds, st


def score(res, label):
    sig = res.padj < 0.05
    t = truth[res.index]
    tp, fp = (sig & t).sum(), (sig & ~t).sum()
    print(f"   {label:<28} significant={sig.sum():4d}  TP={tp:4d}  FP={fp:3d}  "
          f"observed FDR={fp / max(sig.sum(), 1):.3f}  power={tp / t.sum():.2f}")

# ---------------------------------------------------------------
# 2. Design with vs without batch
# ---------------------------------------------------------------
print("\n2. Design formula matters:")
dds, st = run("~batch + condition")
res = st.results_df.copy()
score(res, "~ batch + condition")
_, st_nb = run("~condition")
score(st_nb.results_df, "~ condition (batch ignored)")

# ---------------------------------------------------------------
# 3. Diagnostics: size factors, dispersion trend, p-value histogram
# ---------------------------------------------------------------
sf = dds.obs["size_factors"]
print(f"\n3. Size factors vs truth: r = {np.corrcoef(sf, size_f)[0, 1]:.3f}")
disp_fit = dds.var["dispersions"]
low, high = base[keep.to_numpy()] < 50, base[keep.to_numpy()] > 1000
print(f"   median final dispersion: low-count genes {disp_fit[low].median():.3f}, high-count {disp_fit[high].median():.3f}"
      "  (variance > Poisson, larger for low counts)")
hist, edges = np.histogram(res.pvalue.dropna(), bins=10, range=(0, 1))
print("   p-value histogram (10 bins):", hist.tolist(), " <- spike near 0 + flat = healthy")
print(f"   genes with padj = NaN (independent filtering / outliers): {res.padj.isna().sum()}")

# ---------------------------------------------------------------
# 4. LFC shrinkage: noisy estimates for low-count genes get pulled to 0
# ---------------------------------------------------------------
raw_lfc = res.log2FoldChange.copy()
st.lfc_shrink(coeff="condition[T.treat]")
shr = st.results_df.log2FoldChange
tl = pd.Series(true_lfc, index=counts.columns)[res.index]
lowmask = res.baseMean < 30
for label, est in (("MLE (unshrunken)", raw_lfc), ("apeglm-like shrunken", shr)):
    print(f"4. {label:<22} RMSE vs true LFC: all genes {np.sqrt(((est - tl) ** 2).mean()):.3f}, "
          f"low-count genes {np.sqrt(((est[lowmask] - tl[lowmask]) ** 2).mean()):.3f}")
print("   -> use shrunken LFC for ranking/plots; p-values come from the Wald test, not the shrinkage.")

# ---------------------------------------------------------------
# 5. What DESeq2 does for ONE gene: an NB GLM with an offset
# ---------------------------------------------------------------
g = res.index[np.argmax(res.baseMean.to_numpy() * (res.padj < 0.01).to_numpy())]
X = sm.add_constant(pd.get_dummies(meta[["batch", "condition"]], drop_first=True).astype(float))
alpha = disp_fit[g]
glm = sm.GLM(counts_f[g].to_numpy(), X, family=sm.families.NegativeBinomial(alpha=alpha),
             offset=np.log(sf.to_numpy())).fit()
print(f"\n5. Gene {g}: NB GLM (statsmodels, same dispersion) log2FC = {glm.params['condition_treat'] / np.log(2):.3f}"
      f"  vs PyDESeq2 MLE = {raw_lfc[g]:.3f}   (true {true_lfc[int(g[1:])]:.3f})")

# ---------------------------------------------------------------
# 6. VST for PCA (what you look at BEFORE trusting DE)
# ---------------------------------------------------------------
dds.vst(use_design=False)
V = pd.DataFrame(dds.layers["vst_counts"], index=meta.index, columns=counts_f.columns)
top = V.var().sort_values(ascending=False).index[:500]
Xc = V[top] - V[top].mean()
U, S, _ = np.linalg.svd(Xc, full_matrices=False)
pc = pd.DataFrame(U[:, :2] * S[:2], index=meta.index, columns=["PC1", "PC2"]).join(meta)
print("\n6. PCA on VST (top 500 variable genes): mean PC by group")
print(pc.groupby(["condition", "batch"])[["PC1", "PC2"]].mean().round(1))

# volcano summary
up = ((res.padj < 0.05) & (res.log2FoldChange > 1)).sum(); down = ((res.padj < 0.05) & (res.log2FoldChange < -1)).sum()
print(f"\nVolcano summary (padj<0.05, |LFC|>1): {up} up, {down} down")
res.to_csv("deseq2_results.csv")             # used by chapters 13-14
print("Wrote deseq2_results.csv (input for chapters 13 and 14)")

# ---------------------------------------------------------------
# YOUR TURN
# 1. Use only 2 replicates per group (drop S03, S06, S09, S12). What happens to power and FDR?
# 2. Feed TPM-like values (counts / length * 1e6, rounded) instead of counts. What breaks?
# 3. Test lfc_null=1 with alt_hypothesis="greaterAbs" (DeseqStats) instead of filtering |LFC|>1 after.
# 4. Plot a volcano (log2FoldChange vs -log10 padj) and an MA plot (st.plot_MA()).
# ---------------------------------------------------------------
