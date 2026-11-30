"""Chapter 14 — GSEA from scratch (weighted running-sum enrichment score, gene-set permutation, NES),
compared with gseapy.prerank; and a case where GSEA finds what ORA misses.
Run: python ex14_gsea.py
Requires: numpy, pandas, scipy, statsmodels; optional gseapy
"""
import warnings

import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")
rng = np.random.default_rng(14)

# ---------------------------------------------------------------
# 0. A ranked list: Wald stat for 10,000 genes (as from DESeq2, chapter 12)
# ---------------------------------------------------------------
G = 10000
genes = np.array([f"G{i:05d}" for i in range(G)])
stat = rng.normal(0, 1, G)
sets = {f"NULL_{i:03d}": rng.choice(genes, rng.integers(20, 300), replace=False) for i in range(200)}
sets["STRONG_UP"] = rng.choice(genes, 80, replace=False)          # few genes, big shift
sets["BROAD_DOWN"] = rng.choice(genes, 200, replace=False)        # many genes, small coordinated shift
idx = {g: i for i, g in enumerate(genes)}
stat[[idx[g] for g in sets["STRONG_UP"][:30]]] += 4.0
stat[[idx[g] for g in sets["BROAD_DOWN"]]] -= 0.6
rnk = pd.Series(stat, index=genes).sort_values(ascending=False)


# ---------------------------------------------------------------
# 1. Enrichment score (Subramanian 2005, weight p = 1)
# ---------------------------------------------------------------
def running_sum(ranked_stats, in_set, p=1.0):
    w = np.abs(ranked_stats) ** p
    hit = np.where(in_set, w / w[in_set].sum(), 0.0)
    miss = np.where(~in_set, 1.0 / (~in_set).sum(), 0.0)
    return np.cumsum(hit - miss)


def es(ranked_stats, in_set, p=1.0):
    rs = running_sum(ranked_stats, in_set, p)
    return rs[np.argmax(np.abs(rs))]


r_vals = rnk.to_numpy(); r_genes = rnk.index.to_numpy()
membership = {k: np.isin(r_genes, v) for k, v in sets.items()}

# ---------------------------------------------------------------
# 2. Gene-set permutation null -> nominal p, NES, and the GSEA FDR (pooled null NES)
#    Nominal p is limited by the number of permutations (min ~ 1/n_perm per sign), so BH on
#    nominal p is too coarse. GSEA's FDR compares each observed NES with the NULL NES of ALL sets.
# ---------------------------------------------------------------
def gsea(n_perm=1000):
    rows, null_nes_all = [], []
    for name, m in membership.items():
        obs = es(r_vals, m)
        n = m.sum()
        null = np.empty(n_perm)
        for b in range(n_perm):
            perm = np.zeros(G, bool); perm[rng.choice(G, n, replace=False)] = True
            null[b] = es(r_vals, perm)
        pos_mean, neg_mean = null[null >= 0].mean(), np.abs(null[null < 0]).mean()
        same = null[null >= 0] if obs >= 0 else null[null < 0]
        p = (np.sum(np.abs(same) >= abs(obs)) + 1) / (len(same) + 1)
        nes = obs / (pos_mean if obs >= 0 else neg_mean)
        null_nes_all.append(np.where(null >= 0, null / pos_mean, null / neg_mean))
        rs = running_sum(r_vals, m)
        peak = np.argmax(np.abs(rs))
        lead = r_genes[: peak + 1][m[: peak + 1]] if obs > 0 else r_genes[peak:][m[peak:]]
        rows.append(dict(term=name, size=n, ES=round(obs, 3), NES=round(nes, 2), pvalue=p, leading_edge=len(lead)))
    res = pd.DataFrame(rows)
    res["padj_BH_nominal"] = multipletests(res.pvalue, method="fdr_bh")[1]
    null_nes = np.concatenate(null_nes_all)
    obs_nes = res.NES.to_numpy()
    fdr = []
    for x in obs_nes:
        if x >= 0:
            num = np.mean(null_nes[null_nes >= 0] >= x); den = np.mean(obs_nes[obs_nes >= 0] >= x)
        else:
            num = np.mean(null_nes[null_nes < 0] <= x); den = np.mean(obs_nes[obs_nes < 0] <= x)
        fdr.append(min(1.0, num / den))
    res["FDR_gsea"] = fdr
    return res.sort_values("pvalue")

res = gsea()
print("1-2. My GSEA (gene-set permutation, 1000 perms):")
print(res.head(5).to_string(index=False))

# ---------------------------------------------------------------
# 3. ORA on the same data: threshold |stat| > 2.58 (~p < 0.01)
# ---------------------------------------------------------------
hits = set(rnk.index[np.abs(rnk) > 2.58])
N, n = G, len(hits)
for name in ("STRONG_UP", "BROAD_DOWN"):
    S = set(sets[name]); K = len(S); k = len(S & hits)
    print(f"\n3. ORA {name:<10} overlap {k}/{K} (expected {K*n/N:.1f}) p = {hypergeom.sf(k-1, N, K, n):.2e}"
          f"   | GSEA FDR = {res.set_index('term').loc[name, 'FDR_gsea']:.2e}")
print("   -> BROAD_DOWN: a small coordinated shift of 200 genes. Few pass the cut-off, so ORA misses it;")
print("      GSEA uses the whole ranking and finds it.")

# ---------------------------------------------------------------
# 4. Compare with gseapy.prerank
# ---------------------------------------------------------------
try:
    import gseapy as gp
    pre = gp.prerank(rnk=rnk, gene_sets={k: list(v) for k, v in sets.items()}, permutation_num=1000,
                     min_size=10, max_size=500, seed=14, threads=2, outdir=None, verbose=False)
    g = pre.res2d.set_index("Term")
    m = res.set_index("term").join(g[["NES", "FDR q-val"]].astype(float), rsuffix="_gseapy")
    print(f"\n4. gseapy.prerank vs mine: NES correlation = {np.corrcoef(m.NES, m.NES_gseapy)[0,1]:.3f}")
    print(m.loc[["STRONG_UP", "BROAD_DOWN"], ["NES", "NES_gseapy", "padj_BH_nominal", "FDR_gsea", "FDR q-val"]])
    print(f"   null sets with FDR < 0.25 (GSEA's exploratory cut-off): mine {(m.FDR_gsea[m.index.str.startswith('NULL')] < 0.25).sum()},"
          f" gseapy {(m['FDR q-val'][m.index.str.startswith('NULL')] < 0.25).sum()}")
except Exception as e:                                                       # noqa: BLE001
    print("\n4. (gseapy not available:", type(e).__name__, ")")

# ---------------------------------------------------------------
# YOUR TURN
# 1. Set p = 0 (classic KS, unweighted). Which set gains/loses significance? Why?
# 2. Rank by log2FoldChange instead of stat (take ../12_bulk_rnaseq/deseq2_results.csv). Compare.
# 3. Single-sample scores: gseapy.ssgsea / GSVA (R) give one score per sample per set.
# ---------------------------------------------------------------
