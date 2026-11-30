"""Chapter 08 — Same library, different sequencers: poly-G tails (2-colour), GC bias, homopolymer indels
(flow-based), variant concordance, and cross-platform RNA-seq as a batch effect.
Run: python ex08_sequencers.py
Requires: numpy, pandas, scipy
"""
import numpy as np
import pandas as pd
from scipy import stats

rng = np.random.default_rng(8)

# ---------------------------------------------------------------
# 1. Poly-G: on 2-colour chemistry (NovaSeq/NextSeq) 'no signal' is called G
# ---------------------------------------------------------------
def read_2colour(insert_len, read_len=150):
    frag = "".join(rng.choice(list("ACGT"), insert_len))
    if insert_len >= read_len:
        return frag[:read_len]
    adapter = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
    s = (frag + adapter)[:read_len]
    return s + "G" * (read_len - len(s))          # after the adapter the cluster has no template -> G

def polyg_trim(s, min_run=10):
    i = len(s)
    while i > 0 and s[i - 1] == "G":
        i -= 1
    return s[:i] if len(s) - i >= min_run else s

reads = [read_2colour(max(30, int(rng.normal(250, 90)))) for _ in range(5000)]
has_pg = np.mean([r.endswith("G" * 10) for r in reads])
trimmed = [polyg_trim(r) for r in reads]
print(f"1. 2-colour reads ending in >=10 G: {100*has_pg:.1f}%  -> after poly-G trimming: "
      f"{100*np.mean([t.endswith('G'*10) for t in trimmed]):.1f}%   (fastp trims poly-G automatically for NovaSeq/NextSeq)")

# ---------------------------------------------------------------
# 2. GC bias: coverage by GC bin, per platform (normalised to the median)
# ---------------------------------------------------------------
gc = rng.uniform(0.2, 0.8, 20000)                                   # GC of 20k 1-kb bins
bias = {"Platform A (PCR-free, flat)": lambda g: np.ones_like(g),
        "Platform B (PCR, drops at extremes)": lambda g: np.exp(-((g - 0.48) ** 2) / 0.02),
        "Platform C (flow-based)": lambda g: np.exp(-((g - 0.42) ** 2) / 0.04)}
print("\n2. Relative coverage by GC bin (1.0 = median):")
bins = pd.cut(gc, [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8])
cov_tab = {}
for name, f in bias.items():
    cov = rng.poisson(30 * f(gc))
    cov_tab[name] = (pd.Series(cov).groupby(bins, observed=True).mean() / np.median(cov)).round(2)
print(pd.DataFrame(cov_tab).to_string())
print("   -> GC-rich first exons (CpG islands) can drop below 20x on biased platforms (chapter 06 coverage QC).")

# ---------------------------------------------------------------
# 3. Variant concordance between platforms, by context
# ---------------------------------------------------------------
n = 20000
truth_type = rng.choice(["SNV", "indel_nonHP", "indel_HP"], n, p=[0.85, 0.10, 0.05])
sens = {"A": {"SNV": 0.995, "indel_nonHP": 0.97, "indel_HP": 0.93},
        "C": {"SNV": 0.993, "indel_nonHP": 0.95, "indel_HP": 0.75}}
fp_rate = {"A": {"SNV": 0.002, "indel_nonHP": 0.01, "indel_HP": 0.03},
           "C": {"SNV": 0.003, "indel_nonHP": 0.02, "indel_HP": 0.15}}
calls = {}
for plat in "AC":
    tp = {i for i in range(n) if rng.random() < sens[plat][truth_type[i]]}
    fps = {f"{plat}_fp{j}_{t}" for t in sens[plat] for j in range(int(fp_rate[plat][t] * (truth_type == t).sum()))}
    calls[plat] = tp | fps
print("\n3. Concordance between platforms A and C:")
for t in ["SNV", "indel_nonHP", "indel_HP"]:
    a = {c for c in calls["A"] if (isinstance(c, int) and truth_type[c] == t) or (isinstance(c, str) and c.endswith(t))}
    c_ = {c for c in calls["C"] if (isinstance(c, int) and truth_type[c] == t) or (isinstance(c, str) and c.endswith(t))}
    print(f"   {t:<12} A={len(a):6d} C={len(c_):6d} shared={len(a & c_):6d}  Jaccard={len(a & c_)/len(a | c_):.3f}")
print("   -> homopolymer indels are where platforms disagree most; benchmark each platform on GIAB per context.")

# ---------------------------------------------------------------
# 4. RNA-seq: same samples on two platforms = a batch effect (model it)
# ---------------------------------------------------------------
G, S = 2000, 8
cond = np.array([0, 0, 0, 0, 1, 1, 1, 1])
base = rng.normal(6, 2, G)
de = np.zeros(G); de[:150] = 1.2
plat_shift = rng.normal(0, 0.4, G) + 0.8 * (rng.random(G) < 0.05)   # gene-specific (length/GC) shifts
X = {p: base[:, None] + de[:, None] * cond + (plat_shift[:, None] if p == "C" else 0) + rng.normal(0, 0.4, (G, S))
     for p in "AC"}
combined = np.hstack([X["A"], X["C"]])
platform = np.array([0] * S + [1] * S); cond2 = np.concatenate([cond, cond])
U, Sv, _ = np.linalg.svd((combined - combined.mean(1, keepdims=True)).T, full_matrices=False)
pc1 = U[:, 0] * Sv[0]
r_plat = stats.pearsonr(pc1, platform)[0]; r_cond = stats.pearsonr(pc1, cond2)[0]
print(f"\n4. Combined RNA-seq from 2 platforms: |cor(PC1, platform)| = {abs(r_plat):.2f}, |cor(PC1, condition)| = {abs(r_cond):.2f}")
same_sample_r = np.mean([stats.spearmanr(X['A'][:, j], X['C'][:, j])[0] for j in range(S)])
print(f"   same sample, two platforms: Spearman r = {same_sample_r:.3f} (high correlation does NOT mean no batch effect)")
print("   -> include ~ platform + condition in the design, never compare condition A-only vs C-only.")

# ---------------------------------------------------------------
# YOUR TURN
# 1. Index hopping: on patterned flow cells ~0.1-2% of reads get the wrong sample index with single
#    indexes. Why do unique dual indexes (UDIs) fix it?
# 2. Optical duplicates: what is different on patterned (NovaSeq) vs non-patterned flow cells?
#    (Picard MarkDuplicates OPTICAL_DUPLICATE_PIXEL_DISTANCE=2500 for patterned.)
# 3. Confound platform with condition (all ctrl on A, all case on C): can any design rescue it?
# ---------------------------------------------------------------
