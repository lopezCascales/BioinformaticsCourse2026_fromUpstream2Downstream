"""Chapter 24 — Exome CNV calling from read depth, step by step (ExomeDepth/CNVkit logic).
Run: python ex24_cnv.py
Requires: numpy, pandas

Simulated: 600 exons on one chromosome, 20 reference samples + 1 test sample.
Truth in the test sample: heterozygous DELETION of exons 200-207 (CN=1) and
DUPLICATION of exons 450-461 (CN=3).
"""
import numpy as np
import pandas as pd

rng = np.random.default_rng(24)
E, N_REF = 600, 20
exon_len = rng.integers(100, 400, E)
gc = np.clip(rng.normal(0.5, 0.08, E), 0.3, 0.75)
capture = rng.lognormal(0, 0.35, E)                         # exon-specific capture efficiency
TRUE_CN = np.full(E, 2); TRUE_CN[200:208] = 1; TRUE_CN[450:462] = 3


def sample_depth(depth, gc_strength, cn=None):
    cn = TRUE_CN * 0 + 2 if cn is None else cn
    gc_bias = np.exp(-gc_strength * (gc - 0.5) ** 2 / 0.01)  # GC-rich/poor exons lose coverage
    mu = depth * capture * exon_len / 50 * gc_bias * cn / 2
    return rng.negative_binomial(300, 300 / (300 + mu))           # overdispersed counts


refs = np.column_stack([sample_depth(rng.uniform(60, 140), rng.uniform(0.1, 0.6)) for _ in range(N_REF)])
test = sample_depth(90, 0.5, TRUE_CN)

# ---------------------------------------------------------------
# 1. Normalise: library size, then GC (per sample, binned median)
# ---------------------------------------------------------------
def gc_correct(x):
    bins = pd.qcut(gc, 10, labels=False)
    med = pd.Series(x).groupby(bins).transform("median").to_numpy()
    return x / med * np.median(x)

def normalise(x):
    x = x / x.sum() * 1e6
    return gc_correct(x)

R = np.column_stack([normalise(refs[:, j]) for j in range(N_REF)])
T = normalise(test)

# ---------------------------------------------------------------
# 2. Choose the most similar reference samples (ExomeDepth idea)
# ---------------------------------------------------------------
cor = np.array([np.corrcoef(np.log1p(T), np.log1p(R[:, j]))[0, 1] for j in range(N_REF)])
best = np.argsort(cor)[::-1][:10]
ref_med = np.median(R[:, best], axis=1)
ref_sd = np.std(np.log2(R[:, best] / ref_med[:, None]), axis=1)
print(f"Reference samples chosen (top-10 correlation): {sorted(best.tolist())}, r = {cor[best].min():.3f}–{cor[best].max():.3f}")

log2r = np.log2(T / ref_med)
z = log2r / np.maximum(ref_sd, 0.05)

# ---------------------------------------------------------------
# 3. Call: >= 3 consecutive exons beyond threshold, merged into segments
# ---------------------------------------------------------------
def call_segments(log2r, z, min_exons=3):
    state = np.where((z < -3) & (log2r < -0.6), -1, np.where((z > 3) & (log2r > 0.4), 1, 0))
    segs, start = [], None
    for i in range(len(state) + 1):
        s = state[i] if i < len(state) else 0
        if start is not None and (s != state[start]):
            if i - start >= min_exons:
                mean_r = log2r[start:i].mean()
                segs.append(dict(type="DEL" if state[start] < 0 else "DUP",
                                 first_exon=start, last_exon=i - 1, n_exons=i - start,
                                 mean_log2r=round(mean_r, 2),
                                 copy_number=int(round(2 * 2 ** mean_r))))
            start = None
        if start is None and s != 0:
            start = i
    return pd.DataFrame(segs)

calls = call_segments(log2r, z)
print("\nCalls:\n", calls.to_string(index=False))
print("Expected log2 ratios: CN1 -> -1.00, CN3 -> +0.58, CN4 -> +1.00")

# ---------------------------------------------------------------
# 4. Circular binary segmentation (simplified CBS, Olshen et al. 2004)
#    A single breakpoint can't isolate a short segment in the middle of a chromosome:
#    CBS tests every PAIR (i, j): is segment [i, j) different from the rest?
# ---------------------------------------------------------------
def cbs(x, lo=0, hi=None, min_size=3, t_crit=8.0, out=None):
    hi = len(x) if hi is None else hi
    out = [] if out is None else out
    seg = x[lo:hi]; n = len(seg)
    if n < 2 * min_size:
        out.append((int(lo), int(hi - 1), round(float(seg.mean()), 2))); return out
    cs = np.concatenate([[0], np.cumsum(seg)]); total = cs[-1]
    sd = np.median(np.abs(np.diff(seg))) / 0.6745 / np.sqrt(2) + 1e-9   # robust noise estimate
    best = (0, None, None)
    for i in range(0, n - min_size + 1):
        j = np.arange(i + min_size, n + 1)
        n_in = j - i; n_out = n - n_in
        valid = n_out >= 1
        if not valid.any():
            continue
        j, n_in, n_out = j[valid], n_in[valid], n_out[valid]
        m_in = (cs[j] - cs[i]) / n_in
        m_out = (total - (cs[j] - cs[i])) / n_out
        t = np.abs(m_in - m_out) / (sd * np.sqrt(1 / n_in + 1 / n_out))
        k = np.argmax(t)
        if t[k] > best[0]:
            best = (t[k], i, j[k])
    t_max, i, j = best
    if i is None or t_max < t_crit:
        out.append((int(lo), int(hi - 1), round(float(seg.mean()), 2))); return out
    for a, b in [(0, i), (i, j), (j, n)]:
        if b - a > 0:
            cbs(x, lo + a, lo + b, min_size, t_crit, out)
    return out

segs = [s for s in cbs(log2r) if abs(s[2]) > 0.35]
print("\nCBS segments with |mean log2R| > 0.35 (first exon, last exon, mean):", segs)
print("  -> CBS recovers the duplication as ONE segment; the run-length caller split it in two.")

# ---------------------------------------------------------------
# 5. B-allele frequency supports the deletion (no hets inside a het deletion)
# ---------------------------------------------------------------
snp_exon = np.sort(rng.choice(E, 450, replace=False))
baf = rng.choice([0.0, 0.5, 1.0], snp_exon.size, p=[0.4, 0.3, 0.3]) + rng.normal(0, 0.04, snp_exon.size)
in_del = (snp_exon >= 200) & (snp_exon <= 207)
baf[in_del] = rng.choice([0.0, 1.0], in_del.sum()) + rng.normal(0, 0.03, in_del.sum())
in_dup = (snp_exon >= 450) & (snp_exon <= 461)
baf[in_dup & (np.abs(baf - 0.5) < 0.2)] = rng.choice([1/3, 2/3], (in_dup & (np.abs(baf - 0.5) < 0.2)).sum())
for label, m in [("outside CNVs", ~in_del & ~in_dup), ("deletion", in_del), ("duplication", in_dup)]:
    hets = np.sum((baf[m] > 0.15) & (baf[m] < 0.85))
    print(f"SNPs in {label:<13}: {m.sum():3d}, heterozygous-looking: {hets}  "
          f"(BAF values of hets: {np.round(np.sort(baf[m][(baf[m] > 0.15) & (baf[m] < 0.85)]), 2)[:6]})")

# ---------------------------------------------------------------
# YOUR TURN
# 1. Remove GC correction (normalise -> library size only). How many false calls appear?
# 2. Use all 20 references instead of the top 10. Does noise go up or down? Why?
# 3. Make the deletion only 1 exon long. Can min_exons=3 still find it? What's the trade-off?
# 4. Classify the deletion with the ClinGen CNV points (see chapter text):
#    it removes 8 exons of a haploinsufficient gene (HI score 3) -> section 2A/2C.
# ---------------------------------------------------------------
