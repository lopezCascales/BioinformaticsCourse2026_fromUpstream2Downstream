"""Chapter 20 — TF ChIP-seq from simulated single-end reads: strand cross-correlation (fragment length,
NSC/RSC), MACS-like peaks WITH vs WITHOUT input (an amplified region), FRiP, deepTools plotFingerprint,
motif enrichment and distance to TSS.
Run: python ex20_chipseq.py
Requires: numpy, pandas, scipy, statsmodels, pysam; optional deepTools
"""
import os
import shutil
import subprocess

import numpy as np
import pandas as pd
import pysam
from scipy.stats import binomtest, poisson
from statsmodels.stats.multitest import multipletests

rng = np.random.default_rng(20)
os.makedirs("data", exist_ok=True)
L, RL, FRAG = 2_000_000, 50, 200
MOTIF = "TGACTCA"                                                  # AP-1-like
genome = np.array(rng.choice(list("ACGT"), L))
sites = np.sort(rng.choice(np.arange(5000, L - 5000), 400, replace=False))
for c in sites:
    genome[c - 3:c + 4] = list(MOTIF)                              # bound sites carry the motif
tss = np.sort(np.concatenate([sites[:150] + rng.integers(-800, 800, 150),       # many sites near promoters
                              rng.choice(np.arange(5000, L - 5000), 300, replace=False)]))
amp = (1_000_000, 1_100_000)                                       # 3x amplified region (in ChIP AND input)

def reads_from(n_bg, with_sites):
    starts, strands = [], []
    def add(frag_start):
        if rng.random() < 0.5:
            starts.append(frag_start); strands.append("+")
        else:
            starts.append(frag_start + FRAG - RL); strands.append("-")    # - strand read at the fragment's 3' end
    for _ in range(n_bg):
        s = int(rng.integers(0, L - FRAG))
        for _ in range(3 if amp[0] <= s < amp[1] else 1):
            add(s)
    if with_sites:
        for c in sites:
            for _ in range(rng.poisson(rng.uniform(20, 80))):
                add(int(c - FRAG / 2 + rng.normal(0, 25)))
    return np.array(starts), np.array(strands)

chip = reads_from(150_000, True); inp = reads_from(150_000, False)
print(f"ChIP reads {len(chip[0]):,}, input reads {len(inp[0]):,}; {len(sites)} true sites; amplified region {amp}")

# ---------------------------------------------------------------
# 1. Strand cross-correlation (phantompeakqualtools idea)
# ---------------------------------------------------------------
def cross_corr(starts, strands, max_shift=400):
    plus = np.bincount(starts[strands == "+"], minlength=L + RL)
    minus = np.bincount(starts[strands == "-"] + RL, minlength=L + RL)    # 5' end of - strand reads
    return np.array([np.corrcoef(plus[: L - d], minus[d: L])[0, 1] for d in range(0, max_shift + 1, 5)])

cc = cross_corr(*chip); shifts = np.arange(0, 401, 5)
frag_est = shifts[np.argmax(cc[10:]) + 10]
read_peak = cc[shifts == RL][0]; cmin = cc.min()
nsc, rsc = cc.max() / cmin, (cc.max() - cmin) / (read_peak - cmin)
print(f"\n1. Cross-correlation: fragment length estimate {frag_est} bp (true {FRAG}); NSC = {nsc:.2f}, RSC = {rsc:.2f}")
print("   (ENCODE: NSC > 1.05 and RSC > 0.8 for a good TF ChIP; the 'phantom' peak at the read length is mappability.")
print("    This simulated genome is perfectly mappable, so the phantom peak is tiny and NSC/RSC are inflated.)")

# ---------------------------------------------------------------
# 2. Write BAMs and run deepTools plotFingerprint (ChIP vs input)
# ---------------------------------------------------------------
def write_bam(path, starts, strands):
    header = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": "chrSim", "LN": L}]}
    with pysam.AlignmentFile(path + ".tmp", "wb", header=header) as bam:
        for k, (s, st) in enumerate(zip(starts, strands)):
            a = pysam.AlignedSegment(); a.query_name = f"r{k}"; a.query_sequence = "A" * RL
            a.query_qualities = pysam.qualitystring_to_array("I" * RL); a.reference_id = 0
            a.reference_start = int(s); a.flag = 16 if st == "-" else 0; a.mapping_quality = 60; a.cigarstring = f"{RL}M"
            bam.write(a)
    pysam.sort("-o", path, path + ".tmp"); pysam.index(path); os.remove(path + ".tmp")
write_bam("data/chip.bam", *chip); write_bam("data/input.bam", *inp)
if shutil.which("plotFingerprint"):
    subprocess.run("plotFingerprint -b data/chip.bam data/input.bam --labels ChIP Input --JSDsample data/input.bam "
                   "--outQualityMetrics data/fingerprint_metrics.tsv -plot data/fingerprint.png -p 2 "
                   "--numberOfSamples 50000 --extendReads 200", shell=True, check=True, capture_output=True)
    print("\n2. deepTools plotFingerprint quality metrics:")
    print(pd.read_csv("data/fingerprint_metrics.tsv", sep="\t").iloc[:, :8].to_string(index=False))
    print("   (ChIP: lower AUC / higher 'X-intercept' and JS distance vs input = enrichment; input ~ the diagonal)")
else:
    print("\n2. (deepTools not installed: skipping plotFingerprint)")

# ---------------------------------------------------------------
# 3. MACS-like peak calling: shift reads by d/2, Poisson with local lambda, with vs without input
# ---------------------------------------------------------------
def centres(starts, strands, d):
    return np.where(strands == "+", starts + d // 2, starts + RL - d // 2)

B = 100
c_chip = np.bincount(centres(*chip, frag_est) // B, minlength=L // B + 1)
c_inp = np.bincount(centres(*inp, frag_est) // B, minlength=L // B + 1) * (len(chip[0]) / len(inp[0]))
def smooth(x, w): return np.convolve(x, np.ones(w) / w, mode="same")

def call(use_input):
    lam_bg = c_chip.mean()
    lam = np.full(c_chip.size, lam_bg)
    if use_input:
        lam = np.maximum.reduce([lam, smooth(c_inp, 10), smooth(c_inp, 50), smooth(c_inp, 100)])   # 1k/5k/10k
    else:
        lam = np.maximum.reduce([lam, smooth(c_chip, 50), smooth(c_chip, 100)])
    win = smooth(c_chip, 2) * 2                                    # 200 bp windows
    q = multipletests(poisson.sf(np.round(win) - 1, lam * 2), method="fdr_bh")[1]
    sig = np.flatnonzero(q < 0.01)
    peaks = []
    for b in sig:
        if peaks and b <= peaks[-1][1] + 1:
            peaks[-1][1] = b
        else:
            peaks.append([b, b])
    P = pd.DataFrame([(s * B, (e + 1) * B) for s, e in peaks], columns=["start", "end"])
    P["summit"] = [int((np.argmax(c_chip[s // B:e // B]) + s // B) * B + B // 2) for s, e in zip(P.start, P.end)]
    return P

print("\n3. Peaks (q < 0.01):")
for use_input in (False, True):
    P = call(use_input)
    tp = np.array([((P.start <= c) & (P.end >= c)).any() for c in sites])
    in_amp = ((P.start < amp[1]) & (P.end > amp[0])).sum()
    sites_amp = ((sites >= amp[0]) & (sites < amp[1])).sum()
    true_peak = np.array([((sites >= s) & (sites <= e)).any() for s, e in zip(P.start, P.end)])
    print(f"   {'with input' if use_input else 'no input  '}: {len(P):4d} peaks, sites recovered {100*tp.mean():.0f}%, "
          f"peaks without a true site {np.sum(~true_peak):3d}, peaks in amplified region {in_amp} (true sites there: {sites_amp})")
P = call(True)
reads_c = centres(*chip, frag_est)
frip = sum(((reads_c >= s) & (reads_c < e)).sum() for s, e in zip(P.start, P.end)) / reads_c.size
print(f"   FRiP (with input) = {frip:.3f}  (ENCODE TF ChIP: >= 0.01)")

# ---------------------------------------------------------------
# 4. Motif enrichment at summits (+/-50 bp) vs random background windows
# ---------------------------------------------------------------
rc = MOTIF.translate(str.maketrans("ACGT", "TGCA"))[::-1]
def has_motif(c):
    s = "".join(genome[max(0, c - 50):c + 50]); return MOTIF in s or rc in s
fg = np.mean([has_motif(c) for c in P.summit])
bg_pos = rng.integers(100, L - 100, 5000); bg = np.mean([has_motif(c) for c in bg_pos])
k = int(round(fg * len(P)))
print(f"\n4. Motif {MOTIF} within 50 bp of summit: peaks {100*fg:.0f}% vs background {100*bg:.1f}% "
      f"(binomial p = {binomtest(k, len(P), bg, alternative='greater').pvalue:.1e})  -> HOMER/MEME do this de novo")

# ---------------------------------------------------------------
# 5. Distance to the nearest TSS
# ---------------------------------------------------------------
idx = np.clip(np.searchsorted(tss, P.summit), 1, len(tss) - 1)
dist = np.minimum(np.abs(P.summit - tss[idx - 1]), np.abs(P.summit - tss[idx]))
print(f"5. Peaks within 1 kb of a TSS: {100*np.mean(dist <= 1000):.0f}%  (ChIPseeker annotatePeak / GREAT in practice)")

# ---------------------------------------------------------------
# YOUR TURN
# 1. Make the input 10x shallower than the ChIP. What happens to peaks in the amplified region? (MACS uses
#    max(lambda_bg, lambda_1k, lambda_5k, lambda_10k) to protect against sparse controls.)
# 2. Broad histone mark (H3K27me3): spread signal over 5-50 kb domains. Do narrow-peak settings work? (--broad)
# 3. CUT&RUN: almost no background and IgG ~ empty. Try calling without control and with a stringent q (SEACR idea).
# ---------------------------------------------------------------
