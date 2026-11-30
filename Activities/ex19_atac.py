"""Chapter 19 — ATAC-seq from a simulated paired-end BAM: fragment sizes, chrM, Tn5 shift, TSS enrichment,
MACS-like peak calling, blacklist, FRiP, and the same BAM through deepTools.
Run: python ex19_atac.py
Requires: numpy, pandas, scipy, statsmodels, pysam; optional deepTools (alignmentSieve, bamCoverage, computeMatrix)
"""
import gzip
import os
import shutil
import subprocess

import numpy as np
import pandas as pd
import pysam
from scipy.stats import poisson
from statsmodels.stats.multitest import multipletests

rng = np.random.default_rng(19)
os.makedirs("data", exist_ok=True)
L, LM = 2_000_000, 16_569
tss = np.sort(rng.choice(np.arange(20_000, L - 20_000), 300, replace=False))
strand = rng.choice(["+", "-"], 300)
open_tss = rng.random(300) < 0.7                                # 70% of promoters open
enh = np.sort(rng.choice(np.arange(20_000, L - 20_000), 500, replace=False))
blacklist = (1_500_000, 1_503_000)                               # artefact: high signal in every sample
open_sites = np.concatenate([tss[open_tss], enh])

# ---------------------------------------------------------------
# 0. Simulate fragments (start, length) and write a sorted, indexed paired-end BAM
# ---------------------------------------------------------------
frags = []
for c in open_sites:                                            # nucleosome-free fragments at open sites
    for _ in range(rng.poisson(60)):
        ln = int(rng.normal(70, 20)); ln = max(ln, 30)
        frags.append(("chrSim", int(c + rng.normal(0, 60) - ln / 2), ln))
nuc = rng.choice([1, 2, 3], 150_000, p=[0.6, 0.3, 0.1])          # nucleosomal background (periodic)
for n_nuc in nuc:
    ln = int(rng.normal(n_nuc * 185 + 10, 25))
    frags.append(("chrSim", int(rng.integers(0, L - 1000)), max(ln, 120)))
for _ in range(30_000):                                          # sub-nucleosomal background
    frags.append(("chrSim", int(rng.integers(0, L - 300)), max(int(rng.normal(80, 25)), 30)))
for _ in range(4000):                                            # blacklist artefact
    frags.append(("chrSim", int(rng.integers(*blacklist)), max(int(rng.normal(90, 30)), 30)))
for _ in range(60_000):                                          # mitochondrial reads (no chromatin)
    frags.append(("chrM", int(rng.integers(0, LM - 500)), max(int(rng.normal(120, 60)), 30)))

header = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": "chrSim", "LN": L}, {"SN": "chrM", "LN": LM}]}
RL = 50
with pysam.AlignmentFile("data/atac.unsorted.bam", "wb", header=header) as bam:
    for k, (chrom, s, ln) in enumerate(frags):
        tid = 0 if chrom == "chrSim" else 1
        ln = max(ln, RL)                                         # a mate can't be longer than its fragment
        s = min(max(0, s), (L if tid == 0 else LM) - ln - 1)
        for mate in (1, 2):
            a = pysam.AlignedSegment()
            a.query_name = f"f{k}"; a.query_sequence = "A" * RL; a.query_qualities = pysam.qualitystring_to_array("I" * RL)
            a.reference_id = a.next_reference_id = tid
            a.reference_start = s if mate == 1 else s + ln - RL
            a.next_reference_start = s + ln - RL if mate == 1 else s
            a.flag = 1 | 2 | (64 | 32 if mate == 1 else 128 | 16)
            a.mapping_quality = 60; a.cigarstring = f"{RL}M"
            a.template_length = ln if mate == 1 else -ln
            bam.write(a)
pysam.sort("-o", "data/atac.bam", "data/atac.unsorted.bam"); pysam.index("data/atac.bam"); os.remove("data/atac.unsorted.bam")
with open("data/tss.bed", "w") as fh:
    for t, s in zip(tss, strand):
        fh.write(f"chrSim\t{t}\t{t+1}\tTSS\t0\t{s}\n")
print(f"0. Wrote data/atac.bam ({len(frags):,} fragments) and data/tss.bed")

# ---------------------------------------------------------------
# 1. QC: chrM fraction and fragment-size distribution
# ---------------------------------------------------------------
tl, n_m, ins = [], 0, []
with pysam.AlignmentFile("data/atac.bam") as bam:
    for a in bam:
        if not a.is_read1:
            continue
        if a.reference_name == "chrM":
            n_m += 1; continue
        tl.append(abs(a.template_length))
        # 2. Tn5 shift: +4 on the + strand read start, -5 on the - strand read end (fragment ends)
        ins.append(a.reference_start + 4)
        ins.append(a.reference_start + abs(a.template_length) - 5)
tl = np.array(tl); ins = np.array(ins)
print(f"\n1. chrM reads: {100*n_m/(n_m+len(tl)):.1f}% (high chrM wastes depth; Omni-ATAC reduces it)")
for name, lo, hi in [("NFR (<100 bp)", 0, 100), ("mono-nucleosome (180-247)", 180, 247), ("di-nucleosome (315-473)", 315, 473)]:
    print(f"   {name:<26} {100*np.mean((tl >= lo) & (tl < hi)):5.1f}% of fragments")
hist, edges = np.histogram(tl, bins=np.arange(0, 700, 25))
print("   fragment length histogram (25 bp bins):", hist.tolist(), "\n   -> periodic peaks every ~185 bp = nucleosome ladder")

# ---------------------------------------------------------------
# 3. TSS enrichment (ENCODE-style): insertions +/-2 kb around TSS, normalised to the flanks
# ---------------------------------------------------------------
ins_sorted = np.sort(ins)
prof = np.zeros(4001)
for t, s in zip(tss, strand):
    lo, hi = np.searchsorted(ins_sorted, t - 2000), np.searchsorted(ins_sorted, t + 2001)
    rel = ins_sorted[lo:hi] - t
    if s == "-":
        rel = -rel
    np.add.at(prof, rel + 2000, 1)
smooth = np.convolve(prof, np.ones(50) / 50, mode="same")
flank = np.mean(np.r_[prof[:100], prof[-100:]])
tss_enr = smooth[1900:2101].max() / flank
print(f"\n3. TSS enrichment score = {tss_enr:.1f}  (ENCODE: <5 concerning, >7 ideal for GRCh38/RefSeq TSS)")
print("   -> this simulated library has a lot of background: it would FAIL TSS enrichment (see YOUR TURN 1)")

# ---------------------------------------------------------------
# 4. MACS-like peak calling on insertion counts (no control in ATAC): local lambda, Poisson, BH, merge
# ---------------------------------------------------------------
bin_size = 200
counts = np.bincount(ins_sorted // bin_size, minlength=L // bin_size + 1)
genome_lambda = counts.mean()
def local_mean(x, w):
    k = np.ones(w) / w
    return np.convolve(x, k, mode="same")
lam = np.maximum.reduce([np.full(counts.size, genome_lambda), local_mean(counts, 5), local_mean(counts, 50)])
p = poisson.sf(counts - 1, lam)
q = multipletests(p, method="fdr_bh")[1]
sig = np.flatnonzero(q < 0.01)
peaks, cur = [], [sig[0]]
for b in sig[1:]:
    if b == cur[-1] + 1:
        cur.append(b)
    else:
        peaks.append((cur[0] * bin_size, (cur[-1] + 1) * bin_size)); cur = [b]
peaks.append((cur[0] * bin_size, (cur[-1] + 1) * bin_size))
peaks = pd.DataFrame(peaks, columns=["start", "end"])
in_bl = (peaks.start < blacklist[1]) & (peaks.end > blacklist[0])
print(f"\n4. Peaks called: {len(peaks)} (of which {in_bl.sum()} in the blacklist -> removed)")
peaks = peaks[~in_bl]
found = np.array([((peaks.start <= c) & (peaks.end >= c)).any() for c in open_sites])
frip = sum(np.sum((ins_sorted >= s) & (ins_sorted < e)) for s, e in zip(peaks.start, peaks.end)) / ins_sorted.size
print(f"   true open sites recovered: {100*found.mean():.0f}%;  FRiP = {frip:.2f}  (ENCODE ATAC: >0.2, ideally >0.3)")
print("   real data: macs3 callpeak -f BAMPE (fragments) or --nomodel --shift -75 --extsize 150 on Tn5 sites")

# ---------------------------------------------------------------
# 5. Same BAM through deepTools 4.x (Tn5-shifted coverage and a TSS profile)
# ---------------------------------------------------------------
if shutil.which("bamCoverage") and shutil.which("alignmentSieve"):
    run = lambda cmd: subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)
    run("alignmentSieve -b data/atac.bam -o data/atac.shifted.bam --ATACshift --minMappingQuality 30 "
        "--filterMetrics data/sieve.txt -p 2")
    pysam.sort("-o", "data/atac.shifted.sorted.bam", "data/atac.shifted.bam"); pysam.index("data/atac.shifted.sorted.bam")
    run("bamCoverage -b data/atac.shifted.sorted.bam -o data/atac.cpm.bw --normalizeUsing CPM --binSize 10 "
        "--blackListFileName /dev/null -p 2 2>/dev/null || bamCoverage -b data/atac.shifted.sorted.bam "
        "-o data/atac.cpm.bw --normalizeUsing CPM --binSize 10 -p 2")
    run("computeMatrix reference-point -S data/atac.cpm.bw -R data/tss.bed -a 2000 -b 2000 --binSize 50 "
        "--referencePoint TSS -o data/tss_matrix.gz -p 2")
    with gzip.open("data/tss_matrix.gz", "rt") as fh:
        rows = [list(map(float, l.split("\t")[6:])) for l in fh if not l.startswith("@")]
    m = np.nanmean(np.array(rows), axis=0)
    print(f"\n5. deepTools: CPM bigWig + computeMatrix around {len(rows)} TSSs; "
          f"centre/flank signal ratio = {m[len(m)//2-1:len(m)//2+1].mean() / np.mean(np.r_[m[:2], m[-2:]]):.1f}")
    print("   (plotHeatmap -m data/tss_matrix.gz -o tss_heatmap.png draws the classic heatmap)")
else:
    print("\n5. (deepTools not installed: pip install deeptools)")

# ---------------------------------------------------------------
# YOUR TURN
# 1. Make a GOOD library: 200 NFR fragments per open site (instead of 60) and half the nucleosomal
#    background. Recompute TSS enrichment and FRiP: do they pass ENCODE thresholds now?
# 1b. Raise chrM to 60% of reads: how many usable fragments remain? What does Omni-ATAC change?
# 2. Call peaks only on NFR fragments (<100 bp): do enhancer peaks get sharper?
# 3. Use the 150 bp-centred insertion counts in peaks to compare two conditions with DESeq2 (DiffBind logic).
# ---------------------------------------------------------------
