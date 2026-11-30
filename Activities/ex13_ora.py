"""Chapter 13 — Over-representation analysis (ORA) from scratch, and why the BACKGROUND matters.
Run: python ex13_ora.py
Requires: numpy, pandas, scipy, statsmodels; optional gseapy (offline enrich with a dict of gene sets)
"""
import warnings

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, hypergeom
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")
rng = np.random.default_rng(13)

# ---------------------------------------------------------------
# 0. Universe: 20,000 genes in the genome; 12,000 expressed (= tested) in this tissue
# ---------------------------------------------------------------
genome = np.array([f"G{i:05d}" for i in range(20000)])
expressed = rng.random(20000) < 0.5
gene_len = rng.lognormal(10, 0.8, 20000)

sets = {}
for s in range(300):                                     # null sets: random members
    sets[f"NULL_{s:03d}"] = rng.choice(genome, rng.integers(15, 400), replace=False)
for s in range(20):                                      # 'tissue' sets: all members expressed here, no DE signal
    sets[f"TISSUE_{s:02d}"] = rng.choice(genome[expressed], 400, replace=False)
true_sets = [f"TRUE_{s}" for s in range(5)]
for name in true_sets:                                    # truly enriched among DE genes
    sets[name] = rng.choice(genome[expressed], 120, replace=False)

# DE genes: 1500 expressed genes; members of the TRUE sets are 4x more likely to be DE
w = np.where(expressed, 1.0, 0.0)
true_members = np.isin(genome, np.concatenate([sets[n] for n in true_sets]))
w[true_members & expressed] *= 4
de = set(rng.choice(genome, 1500, replace=False, p=w / w.sum()))
print(f"Genome {len(genome)}, expressed/tested {expressed.sum()}, DE genes {len(de)}, gene sets {len(sets)}\n")


# ---------------------------------------------------------------
# 1. ORA by hand: hypergeometric upper tail = one-sided Fisher exact test
# ---------------------------------------------------------------
def ora(de_genes, universe, gene_sets, min_size=10, max_size=500):
    universe = set(universe)
    de_genes = set(de_genes) & universe
    N, n = len(universe), len(de_genes)
    rows = []
    for name, members in gene_sets.items():
        S = set(members) & universe                       # restrict the set to the universe!
        K = len(S)
        if not (min_size <= K <= max_size):
            continue
        k = len(S & de_genes)
        p = hypergeom.sf(k - 1, N, K, n)                  # P(X >= k)
        rows.append(dict(term=name, set_size=K, overlap=k, expected=round(K * n / N, 1),
                         fold=round(k / (K * n / N), 2) if K else np.nan, pvalue=p))
    res = pd.DataFrame(rows)
    res["padj"] = multipletests(res.pvalue, method="fdr_bh")[1]
    return res.sort_values("pvalue").reset_index(drop=True)

# check: hypergeometric == Fisher exact (one-sided)
S = set(sets["TRUE_0"]); U = set(genome[expressed]); D = de & U
k, K, n, N = len(S & D), len(S & U), len(D), len(U)
table = [[k, K - k], [n - k, N - K - n + k]]
assert np.isclose(hypergeom.sf(k - 1, N, K, n), fisher_exact(table, alternative="greater")[1])
print(f"1. TRUE_0: overlap {k} of {K}, expected {K*n/N:.1f}; hypergeometric p == Fisher p ✓  2x2 table {table}")

# ---------------------------------------------------------------
# 2. Background: genome vs expressed genes
# ---------------------------------------------------------------
print("\n2. Significant terms (padj < 0.05) by background:")
for label, universe in [("whole genome (WRONG)", genome), ("expressed/tested genes", genome[expressed])]:
    r = ora(de, universe, sets)
    sig = r[r.padj < 0.05]
    kinds = sig.term.str.split("_").str[0].value_counts().to_dict()
    print(f"   {label:<26} {len(sig):3d} significant  {kinds}")
print("   -> with the genome as background, 'tissue' sets look enriched only because their genes are")
print("      expressed (they COULD be detected). The true sets are found with both backgrounds.")

res = ora(de, genome[expressed], sets)
print("\n   Top 6 (correct background):")
print(res.head(6)[["term", "set_size", "overlap", "expected", "fold", "pvalue", "padj"]].to_string(index=False))

# ---------------------------------------------------------------
# 3. Up and down separately (direction matters)
# ---------------------------------------------------------------
de_list = sorted(de)
up = set(de_list[: len(de_list) // 2]); down = de - up                  # pretend half up, half down
r_up, r_dn = ora(up, genome[expressed], sets), ora(down, genome[expressed], sets)
print(f"\n3. Running up/down separately: TRUE sets significant in up {sum(r_up.query('padj<0.05').term.str.startswith('TRUE'))}, "
      f"down {sum(r_dn.query('padj<0.05').term.str.startswith('TRUE'))} (power splits; mixing directions can hide biology)")

# ---------------------------------------------------------------
# 4. Redundancy: overlapping terms (Jaccard) — report representatives
# ---------------------------------------------------------------
sets["TRUE_0_child"] = rng.choice(sets["TRUE_0"], 60, replace=False)       # a GO-like child term
r = ora(de, genome[expressed], sets)
top = r[r.padj < 0.05].term.tolist()
jac = lambda a, b: len(set(sets[a]) & set(sets[b])) / len(set(sets[a]) | set(sets[b]))
pairs = [(a, b, round(jac(a, b), 2)) for i, a in enumerate(top) for b in top[i + 1:] if jac(a, b) > 0.3]
print(f"\n4. Redundant significant pairs (Jaccard > 0.3): {pairs}")

# ---------------------------------------------------------------
# 5. Same analysis with gseapy (offline, dict of gene sets, explicit background)
# ---------------------------------------------------------------
try:
    import gseapy as gp
    enr = gp.enrich(gene_list=sorted(de & set(genome[expressed])),
                    gene_sets={k: list(v) for k, v in sets.items()},
                    background=list(genome[expressed]), outdir=None, verbose=False)
    g = enr.results.set_index("Term")
    mine = r.set_index("term")
    common = mine.index.intersection(g.index)
    rho = np.corrcoef(-np.log10(mine.loc[common, "pvalue"]), -np.log10(g.loc[common, "P-value"]))[0, 1]
    print(f"\n5. gseapy.enrich vs my ORA: {len(common)} terms, correlation of -log10 p = {rho:.4f}")
except Exception as e:                                                 # noqa: BLE001
    print("\n5. (gseapy not available:", type(e).__name__, ")")

# ---------------------------------------------------------------
# YOUR TURN
# 1. Gene-length bias: make P(DE) proportional to gene_len and add sets of long genes.
#    Do they become 'enriched'? (goseq corrects this with a probability weighting function.)
# 2. Change min_size to 5 and max_size to 2000: what happens to the top hits and the number of tests?
# 3. Run the same DE list in an app you know (g:Profiler, Enrichr, POKEMONeHub) and compare.
# ---------------------------------------------------------------
