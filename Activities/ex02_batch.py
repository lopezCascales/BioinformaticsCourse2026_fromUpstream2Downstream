"""Chapter 02 — Batch effects: detect, model, correct, and the confounded trap.
Run: python ex02_batch.py
Requires: numpy, pandas, scipy, scikit-learn, statsmodels; optional scanpy/anndata
"""
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import silhouette_score
from statsmodels.stats.multitest import multipletests

rng = np.random.default_rng(2)
G, N_DE = 1000, 100


def simulate(batch, cond):
    """log2-expression, genes x samples. Gene-specific batch shift + condition effect."""
    base = rng.normal(8, 2, G)[:, None]
    batch_shift = rng.normal(0, 1.2, G)[:, None]        # gene-specific batch effect
    de = np.zeros((G, 1)); de[:N_DE] = 1.5              # first 100 genes truly change
    noise = rng.normal(0, 0.5, (G, len(batch)))
    return base + batch_shift * batch + de * cond + noise


def pcs(Y, k=5):
    Xc = (Y - Y.mean(axis=1, keepdims=True)).T            # samples x genes, centred
    U, S, _ = np.linalg.svd(Xc, full_matrices=False)
    return U[:, :k] * S[:k], S**2 / (S**2).sum()


def r2(pc, labels):
    """Fraction of a PC's variance explained by a grouping (eta squared)."""
    df = pd.DataFrame({"pc": pc, "g": labels})
    between = df.groupby("g")["pc"].transform("mean")
    return ((between - pc.mean())**2).sum() / ((pc - pc.mean())**2).sum()


def lm_test(Y, D, coef):
    """Per-gene OLS (vectorised). Returns t and p for column `coef` of design D."""
    n, p = D.shape
    XtX_inv = np.linalg.inv(D.T @ D)
    B = Y @ D @ XtX_inv                                     # genes x p
    resid = Y - B @ D.T
    s2 = (resid**2).sum(axis=1) / (n - p)
    se = np.sqrt(s2 * XtX_inv[coef, coef])
    t = B[:, coef] / se
    return t, 2 * stats.t.sf(np.abs(t), n - p), B


def summarise(p, label):
    sig = multipletests(p, method="fdr_bh")[0]
    tp, fp = sig[:N_DE].sum(), sig[N_DE:].sum()
    print(f"  {label:<28} TP={tp:3d}/{N_DE}  FP={fp:3d}")


# ---------------------------------------------------------------
# 1. Balanced design
# ---------------------------------------------------------------
batch = np.array([0] * 6 + [1] * 6)
cond = np.array([0, 0, 0, 1, 1, 1] * 2)
print("Design (rows=condition, cols=batch):\n", pd.crosstab(cond, batch), "\n")
Y = simulate(batch, cond)

P, var = pcs(Y)
print(f"PC1 explains {100*var[0]:.0f}% of variance")
print(f"  R² PC1 ~ batch     = {r2(P[:, 0], batch):.2f}")
print(f"  R² PC1 ~ condition = {r2(P[:, 0], cond):.2f}")
print(f"Silhouette by batch (PC1-3): {silhouette_score(P[:, :3], batch):.2f}  (1 = separated, 0 = mixed)\n")

# ---------------------------------------------------------------
# 2. Ignore batch vs model batch
# ---------------------------------------------------------------
print("DE at FDR 5%:")
_, p_naive = stats.ttest_ind(Y[:, cond == 1], Y[:, cond == 0], axis=1)
summarise(p_naive, "t-test ignoring batch")
D = np.column_stack([np.ones(12), batch, cond])             # ~ batch + condition
_, p_lm, B = lm_test(Y, D, coef=2)
summarise(p_lm, "linear model ~batch+cond")

# ---------------------------------------------------------------
# 3. Correct for visualisation (removeBatchEffect logic)
# ---------------------------------------------------------------
Y_corr = Y - np.outer(B[:, 1], batch)                       # subtract batch coefficient only
Pc, _ = pcs(Y_corr)
print(f"\nAfter correction: silhouette by batch = {silhouette_score(Pc[:, :3], batch):.2f}, "
      f"R² PC1 ~ condition = {r2(Pc[:, 0], cond):.2f}")

try:
    import anndata as ad
    import scanpy as sc
    adata = ad.AnnData(Y.T.copy(), obs=pd.DataFrame(
        {"batch": batch.astype(str), "condition": cond.astype(str)},
        index=[f"s{i}" for i in range(12)]))
    try:
        sc.pp.combat(adata, batch="batch", covariates=["condition"])   # scanpy >= 1.12
    except TypeError:
        sc.pp.combat(adata, key="batch", covariates=["condition"])     # older scanpy
    Pk, _ = pcs(np.asarray(adata.X).T)
    print(f"scanpy ComBat:    silhouette by batch = {silhouette_score(Pk[:, :3], batch):.2f}")
except ImportError:
    print("(scanpy not installed: skipping ComBat)")

# ---------------------------------------------------------------
# 4. Confounded design: batch == condition
# ---------------------------------------------------------------
print("\nConfounded design (batch == condition):")
batch_c = cond_c = np.array([0] * 6 + [1] * 6)
Yc = simulate(batch_c, cond_c)
Dc = np.column_stack([np.ones(12), batch_c, cond_c])
print(f"  design rank = {np.linalg.matrix_rank(Dc)} of {Dc.shape[1]} columns -> not estimable")
_, p_conf = stats.ttest_ind(Yc[:, cond_c == 1], Yc[:, cond_c == 0], axis=1)
summarise(p_conf, "t-test (batch+biology mixed)")
Yc_corr = Yc - Yc[:, batch_c == 1].mean(1, keepdims=True) * batch_c \
             + Yc[:, batch_c == 0].mean(1, keepdims=True) * batch_c   # centre each batch
_, p_after = stats.ttest_ind(Yc_corr[:, cond_c == 1], Yc_corr[:, cond_c == 0], axis=1)
summarise(p_after, "after 'correcting' batch")
print("  -> about half of the unchanged genes look 'DE' (batch looks like biology);\n"
      "     after correction the true signal is gone too. Only a new design fixes this.")

# ---------------------------------------------------------------
# YOUR TURN
# 1. Make the design partially confounded (batch 1: 5 ctrl + 1 treat; batch 2: 1 ctrl + 5 treat).
#    Is the model still full rank? How much power do you lose?
# 2. Add a batch effect on the variance too (multiply noise by 2 in batch 1).
#    Which method copes: mean-centring or ComBat?
# 3. Simulate counts and run pydeseq2 with design="~batch + condition".
# ---------------------------------------------------------------
