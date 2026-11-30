"""Chapter 18 — DNA methylation from bisulfite sequencing, simulated end to end:
C->T conversion and Bismark-style calls, conversion efficiency, beta vs M-values, DMP testing
(pooled Fisher = pseudoreplication vs quasi-binomial GLM with replicates), and DMR calling.
Run: python ex18_methylation.py
Requires: numpy, pandas, scipy, statsmodels
"""
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")
rng = np.random.default_rng(18)

# ---------------------------------------------------------------
# 1. What bisulfite does to a read (and how Bismark reports it)
# ---------------------------------------------------------------
ref = "ATCGGACGTTCAGCGATTCCGTACGCTCA"
methylated_cpg = {2, 14}                        # 0-based C positions of methylated CpGs

def bisulfite(seq, meth, conversion=1.0):
    out, calls = [], []
    for i, b in enumerate(seq):
        cpg = b == "C" and i + 1 < len(seq) and seq[i + 1] == "G"
        if b != "C":
            out.append(b); calls.append(".")
        elif cpg and i in meth:
            out.append("C"); calls.append("Z")   # methylated CpG stays C
        else:
            conv = rng.random() < conversion
            out.append("T" if conv else "C")
            calls.append(("z" if conv else "Z") if cpg else ("h" if conv else "H"))
    return "".join(out), "".join(calls)

read, xm = bisulfite(ref, methylated_cpg)
print("1. reference:", ref, "\n   bisulfite :", read, "\n   XM tag    :", xm,
      "\n   (Z/z = methylated/unmethylated CpG, H/h = CHH; Bismark also uses X/x for CHG)")

# ---------------------------------------------------------------
# 2. Simulate CpG-level counts for 8 samples (4 ctrl, 4 case) over 3,000 CpGs, 3 true DMRs
# ---------------------------------------------------------------
n_cpg = 6000
pos = np.sort(rng.choice(200_000, n_cpg, replace=False))
island = (pos > 50_000) & (pos < 52_000)
beta0 = np.where(island, 0.05, rng.beta(8, 2, n_cpg))                 # islands unmethylated, body high
dmrs = [(20_000, 21_000), (51_000, 51_800), (150_000, 150_600)]
delta = np.zeros(n_cpg)
for s, e in dmrs:
    m = (pos >= s) & (pos <= e)
    delta[m] = np.where(beta0[m] < 0.5, 0.35, -0.35)
groups = np.array([0] * 4 + [1] * 4)
meth = np.zeros((n_cpg, 8), int); cov = np.zeros((n_cpg, 8), int)
for j, g in enumerate(groups):
    b = np.clip(beta0 + delta * g, 0.01, 0.99)
    b_sample = rng.beta(b * 20, (1 - b) * 20)                          # biological variation between samples
    cov[:, j] = rng.poisson(25 * rng.uniform(0.8, 1.2), n_cpg)
    meth[:, j] = rng.binomial(cov[:, j], b_sample)
truth = delta != 0
print(f"\n2. {n_cpg} CpGs x 8 samples; true DMR CpGs: {truth.sum()}")

# ---------------------------------------------------------------
# 3. Conversion efficiency from non-CpG cytosines (should be > 99%)
# ---------------------------------------------------------------
chh_total = rng.poisson(200_000, 8)
chh_unconverted = rng.binomial(chh_total, [0.003] * 7 + [0.03])       # sample 8 badly converted
eff = 1 - chh_unconverted / chh_total
print("\n3. Bisulfite conversion efficiency per sample:", np.round(100 * eff, 2).tolist(),
      "\n   -> sample 8 < 99%: unconverted C look 'methylated' -> exclude or flag (spike-in lambda DNA works the same way)")

# ---------------------------------------------------------------
# 4. Beta and M-values, coverage filter
# ---------------------------------------------------------------
keep = (cov >= 10).all(axis=1)
beta = (meth + 0.5) / (cov + 1)
M = np.log2(beta / (1 - beta))
print(f"\n4. CpGs with coverage >= 10 in all samples: {keep.sum()} / {n_cpg}")
for name, v in (("beta", beta[keep]), ("M-value", M[keep])):
    mb = beta[keep].mean(1); var = v.var(1)
    low, mid = (mb < 0.1) | (mb > 0.9), (mb > 0.4) & (mb < 0.6)          # extreme vs intermediate methylation
    print(f"   {name:<8} variance at extreme vs mid levels: {var[low].mean():.4f} vs {var[mid].mean():.4f}")
print("   -> beta compresses variance near 0/1; the logit (M) expands it again. Neither is homoscedastic:\n"
      "      count models (binomial/beta-binomial: DSS, methylKit) avoid the issue for sequencing;\n"
      "      for arrays the convention is statistics on M-values (Du et al. 2010) and reporting beta.")

# ---------------------------------------------------------------
# 5. DMP testing: pooled Fisher (ignores replicates) vs quasi-binomial GLM (samples = replicates)
# ---------------------------------------------------------------
idx = np.flatnonzero(keep)
p_fisher, p_glm, d_beta = [], [], []
X = sm.add_constant(groups.astype(float))
for i in idx:
    a, b = meth[i, groups == 1].sum(), cov[i, groups == 1].sum()
    c, d = meth[i, groups == 0].sum(), cov[i, groups == 0].sum()
    p_fisher.append(fisher_exact([[a, b - a], [c, d - c]])[1])
    # quasi-binomial: proportion + var_weights = coverage, dispersion from Pearson X2, t distribution (6 df).
    # NOTE: with a 2-column (successes, failures) endog, statsmodels' X2 scale ignores the number of trials
    # and comes out ~1/coverage -> wildly anti-conservative p-values. Always check p-values under the null!
    fit = sm.GLM(meth[i] / cov[i], X, family=sm.families.Binomial(), var_weights=cov[i]).fit(scale="X2", use_t=True)
    p_glm.append(fit.pvalues[1])
    d_beta.append(beta[i, groups == 1].mean() - beta[i, groups == 0].mean())
d_beta = np.array(d_beta)
print("\n5. DMPs at FDR 5% and |delta beta| > 0.1:")
for name, p in (("pooled Fisher (pseudoreplication)", p_fisher), ("quasi-binomial GLM", p_glm)):
    sig = (multipletests(p, method="fdr_bh")[1] < 0.05) & (np.abs(d_beta) > 0.1)
    t = truth[idx]
    print(f"   {name:<35} significant {sig.sum():4d}  TP {np.sum(sig & t):4d}  FP {np.sum(sig & ~t):4d}")

print("   -> pooled Fisher treats reads from different people as independent: many FPs.\n"
      "      The replicate-aware GLM is calibrated but underpowered per CpG with 4 vs 4 -> borrow strength (step 6).")

# ---------------------------------------------------------------
# 6. DMRs: test 500 bp windows (sum counts of the CpGs inside, per sample) -- the idea behind
#    dmrseq/bumphunter/DSS smoothing: neighbouring CpGs share information
# ---------------------------------------------------------------
win = pos // 500
rows = []
for w in np.unique(win[keep]):
    m = keep & (win == w)
    if m.sum() < 3:
        continue
    mm, cc = meth[m].sum(0), cov[m].sum(0)
    fit = sm.GLM(mm / cc, X, family=sm.families.Binomial(), var_weights=cc).fit(scale="X2", use_t=True)
    db = (mm / cc)[groups == 1].mean() - (mm / cc)[groups == 0].mean()
    rows.append((int(w * 500), int(w * 500 + 500), int(m.sum()), fit.pvalues[1], db))
W = pd.DataFrame(rows, columns=["start", "end", "n_cpg", "p", "delta_beta"])
W["padj"] = multipletests(W.p, method="fdr_bh")[1]
sig = W[(W.padj < 0.05) & (W.delta_beta.abs() > 0.1)]
hit = lambda r: any(r.start < e and s < r.end for s, e in dmrs)
print(f"\n6. Window test: {len(W)} windows, {len(sig)} significant; "
      f"{sum(hit(r) for r in sig.itertuples())} overlap a true DMR, {sum(not hit(r) for r in sig.itertuples())} false")
print(sig.round({"p": 8, "padj": 6, "delta_beta": 2}).to_string(index=False))
print("   true DMRs:", dmrs)

# ---------------------------------------------------------------
# YOUR TURN
# 1. Drop sample 8 (bad conversion) only after you add 3% to its methylation calls: how many new FPs?
# 2. Replace the quasi-binomial GLM by a beta-binomial (DSS/methylKit idea) or limma on M-values.
# 3. Arrays (EPIC): beta = M/(M+U+100) from intensities; normalise with minfi/SeSAMe (noob, BMIQ).
# ---------------------------------------------------------------
