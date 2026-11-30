"""Chapter 16 — Single-cell analysis with scanpy/AnnData on simulated data with KNOWN truth:
QC (MAD), doublets, normalisation, HVG, PCA, Leiden, markers, annotation, and the key lesson:
cell-level DE between conditions = pseudoreplication; pseudobulk per donor controls the FDR.
Run: python ex16_scanpy.py
Requires: numpy, pandas, scipy, scanpy, anndata, pydeseq2, scikit-learn
"""
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from sklearn.metrics import adjusted_rand_score

warnings.filterwarnings("ignore")
sc.settings.verbosity = 0
rng = np.random.default_rng(16)

# ---------------------------------------------------------------
# 0. Simulate 6 donors (3 ctrl, 3 stim) x 4 cell types; donor effects; stim effect only in Mono
# ---------------------------------------------------------------
G = 2000
genes = [f"MT-{i}" for i in range(13)] + [f"GENE{i}" for i in range(G - 13)]
types = ["T", "B", "Mono", "NK"]
markers = {t: np.arange(13 + 30 * k, 13 + 30 * (k + 1)) for k, t in enumerate(types)}
stim_genes = np.arange(500, 540)                                     # DE in Mono only
base = rng.lognormal(-1, 1.2, G); base[:13] = 2.0                    # MT genes moderately high
donors = [f"D{i}" for i in range(1, 7)]
cond = dict(zip(donors, ["ctrl"] * 3 + ["stim"] * 3))
donor_eff = {d: rng.lognormal(0, 0.35, G) for d in donors}           # donor-to-donor variability

def cell_profile(t, d):
    mu = base.copy()
    mu[markers[t]] *= 12
    mu *= donor_eff[d]
    if t == "Mono" and cond[d] == "stim":
        mu[stim_genes] *= 2.5
    return mu

X, obs = [], []
for d in donors:
    props = rng.dirichlet([20, 8, 12, 5])
    for t, n in zip(types, rng.multinomial(600, props)):
        for _ in range(n):
            mu = cell_profile(t, d)
            lib = rng.lognormal(8, 0.35)
            lowq = rng.random() < 0.05
            m = mu.copy()
            if lowq:                                                   # damaged cell: high MT, low counts
                m[:13] *= 15; lib *= 0.25
            x = rng.poisson(m / m.sum() * lib)
            X.append(x); obs.append((d, cond[d], t, lowq, False))
n_dbl = int(0.04 * len(X))                                             # heterotypic doublets
for _ in range(n_dbl):
    i, j = rng.choice(len(X), 2, replace=False)
    X.append(X[i] + X[j]); obs.append((obs[i][0], obs[i][1], "doublet", False, True))

adata = ad.AnnData(sparse.csr_matrix(np.array(X, dtype=np.float32)),
                   obs=pd.DataFrame(obs, columns=["donor", "condition", "true_type", "low_quality", "is_doublet"],
                                    index=[f"cell{i}" for i in range(len(X))]),
                   var=pd.DataFrame(index=genes))
adata.layers["counts"] = adata.X.copy()
adata.obs = adata.obs.astype({"donor": "category", "condition": "category", "true_type": "category"})
print(f"0. AnnData: {adata.n_obs} cells x {adata.n_vars} genes; layers {list(adata.layers.keys())}")

# ---------------------------------------------------------------
# 1. QC with MAD thresholds per donor
# ---------------------------------------------------------------
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, log1p=True)

def mad_outlier(x, nmads, side):
    med = np.median(x); mad = np.median(np.abs(x - med)) * 1.4826
    return (x < med - nmads * mad) if side == "low" else (x > med + nmads * mad)

out = np.zeros(adata.n_obs, bool)
for d, idx in adata.obs.groupby("donor", observed=True).indices.items():
    o = adata.obs.iloc[idx]
    out[idx] = (mad_outlier(o.log1p_total_counts.to_numpy(), 3, "low") |
                mad_outlier(o.log1p_n_genes_by_counts.to_numpy(), 3, "low") |
                mad_outlier(o.pct_counts_mt.to_numpy(), 3, "high"))
lq = adata.obs.low_quality.to_numpy()
print(f"1. MAD QC flags {out.sum()} cells: recall of damaged cells {np.mean(out[lq]):.2f}, "
      f"healthy cells wrongly removed {np.mean(out[~lq & ~adata.obs.is_doublet.to_numpy()]):.3f}")

# ---------------------------------------------------------------
# 2. Doublets with scrublet (per donor = per 'lane')
# ---------------------------------------------------------------
sc.pp.scrublet(adata, batch_key="donor", random_state=0)
pred, truth = adata.obs.predicted_doublet.to_numpy(), adata.obs.is_doublet.to_numpy()
print(f"2. scrublet: {pred.sum()} predicted doublets; recall {np.mean(pred[truth]):.2f}, "
      f"precision {np.mean(truth[pred]) if pred.any() else 0:.2f}")
adata = adata[~out & ~pred].copy()

# ---------------------------------------------------------------
# 3. Normalise, log, HVG, PCA, neighbours, Leiden, UMAP
# ---------------------------------------------------------------
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.raw = adata.copy()                                  # full-gene log-normalised snapshot
sc.pp.highly_variable_genes(adata, n_top_genes=500, batch_key="donor")
hv = adata[:, adata.var.highly_variable].copy()
sc.pp.scale(hv, max_value=10)
sc.pp.pca(hv, n_comps=20)
sc.pp.neighbors(hv, n_neighbors=15, n_pcs=15)
sc.tl.leiden(hv, resolution=0.3, flavor="igraph", n_iterations=2, random_state=0)
sc.tl.umap(hv, random_state=0)
adata.obs["leiden"] = hv.obs.leiden
adata.obsm["X_umap"] = hv.obsm["X_umap"]
print(f"3. HVGs that are true markers: {adata.var.highly_variable.iloc[np.concatenate(list(markers.values()))].mean():.2f}; "
      f"Leiden clusters {adata.obs.leiden.nunique()}; ARI vs true type {adjusted_rand_score(adata.obs.true_type, adata.obs.leiden):.2f}")

ct = pd.crosstab(adata.obs.leiden, adata.obs.donor, normalize="index")
print(f"   clusters dominated (>60%) by ONE donor: {(ct.max(axis=1) > 0.6).sum()} of {len(ct)}"
      "  -> donor effects split cell types: a sign you need integration (chapter 02) before clustering")

# ---------------------------------------------------------------
# 4. Markers and annotation by marker-set scores
# ---------------------------------------------------------------
sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon", use_raw=True)
for t in types:
    sc.tl.score_genes(adata, [genes[i] for i in markers[t]], score_name=f"score_{t}", use_raw=True)
cl_type = adata.obs.groupby("leiden", observed=True)[[f"score_{t}" for t in types]].mean().idxmax(axis=1).str[6:]
adata.obs["cell_type"] = adata.obs.leiden.map(cl_type).astype("category")
acc = np.mean(adata.obs.cell_type.astype(str) == adata.obs.true_type.astype(str))
print(f"4. Annotation from marker scores: accuracy {acc:.3f}; cluster -> type {cl_type.to_dict()}")

# ---------------------------------------------------------------
# 5. DE stim vs ctrl in Monocytes: cell-level vs pseudobulk
# ---------------------------------------------------------------
mono = adata[adata.obs.cell_type == "Mono"].copy()
sc.tl.rank_genes_groups(mono, "condition", groups=["stim"], reference="ctrl", method="wilcoxon", use_raw=True)
cl = sc.get.rank_genes_groups_df(mono, group="stim").set_index("names")
is_de = pd.Series(False, index=genes); is_de.iloc[stim_genes] = True
sig_cell = cl.pvals_adj < 0.05
print(f"\n5a. Cell-level Wilcoxon (n = {mono.n_obs} cells as 'replicates'): {sig_cell.sum()} significant, "
      f"true {is_de[sig_cell[sig_cell].index].sum()}, FALSE {(~is_de[sig_cell[sig_cell].index]).sum()}")

pb = sc.get.aggregate(mono, by="donor", func="sum", layer="counts")
pb_counts = pd.DataFrame(pb.layers["sum"], index=pb.obs_names, columns=pb.var_names).round().astype(int)
pb_meta = pd.DataFrame({"condition": [cond[d] for d in pb_counts.index]}, index=pb_counts.index)
pb_counts = pb_counts.loc[:, (pb_counts >= 10).sum(0) >= 3]
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
dds = DeseqDataSet(counts=pb_counts, metadata=pb_meta, design="~condition", quiet=True); dds.deseq2()
st = DeseqStats(dds, contrast=["condition", "stim", "ctrl"], quiet=True); st.summary()
r = st.results_df; sig_pb = r.padj < 0.05
print(f"5b. Pseudobulk DESeq2 (n = 6 donors): {sig_pb.sum()} significant, true {is_de[r.index[sig_pb]].sum()}, "
      f"FALSE {(~is_de[r.index[sig_pb]]).sum()}")
print("    -> cells from the same donor are not independent; donor-to-donor variation makes cell-level tests overconfident.")

# ---------------------------------------------------------------
# 6. Composition: per-donor proportions (not cell counts)
# ---------------------------------------------------------------
prop = pd.crosstab(adata.obs.donor, adata.obs.cell_type, normalize="index").round(3)
prop["condition"] = [cond[d] for d in prop.index]
print("\n6. Cell-type proportions per donor (test these with propeller/scCODA, donors as replicates):")
print(prop)

# ---------------------------------------------------------------
# 7. Save / reload AnnData (backed mode reads X lazily)
# ---------------------------------------------------------------
adata.write_h5ad("pbmc_sim.h5ad", compression="gzip")
b = ad.read_h5ad("pbmc_sim.h5ad", backed="r")
print(f"\n7. Reloaded backed: {b.n_obs} x {b.n_vars}, obs columns {list(b.obs.columns)[:6]}..., layers {list(b.layers.keys())}")
b.file.close()

# ---------------------------------------------------------------
# YOUR TURN
# 1. Change resolution to 1.0. How many clusters? Do the extra clusters have their own markers?
# 2. Make donor_eff stronger (sigma 0.6): what happens to cell-level false positives? To pseudobulk?
# 3. Integrate donors with sc.external.pp.harmony_integrate (pip install harmonypy) and compare ARI.
# 4. Annotate with CellTypist or a reference (scANVI / SingleR in R) instead of marker scores.
# ---------------------------------------------------------------
