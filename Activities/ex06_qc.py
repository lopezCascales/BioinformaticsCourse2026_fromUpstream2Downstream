"""Chapter 06 — Read QC, trimming, alignment QC and a sex check.
Run: python ex06_qc.py
Requires: numpy, pandas, pysam
"""
import gzip
import os
from collections import Counter

import numpy as np
import pandas as pd
import pysam

rng = np.random.default_rng(6)
os.makedirs("data", exist_ok=True)
ADAPTER = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"   # Illumina TruSeq read-1 adapter
READ_LEN, N_PAIRS, REF_LEN = 150, 4000, 20000
COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(COMP)[::-1]


# ---------------------------------------------------------------
# 0. Simulate reference + paired reads
# ---------------------------------------------------------------
ref = "".join(rng.choice(list("ACGT"), REF_LEN, p=[0.29, 0.21, 0.21, 0.29]))
with open("data/ref.fa", "w") as fh:
    fh.write(">chrSim\n" + "\n".join(ref[i:i + 60] for i in range(0, REF_LEN, 60)) + "\n")


def qualities():
    """Quality decays towards the 3' end (typical Illumina)."""
    q = np.clip(rng.normal(37 - np.linspace(0, 20, READ_LEN), 3), 2, 41).astype(int)
    return q


def add_errors(seq, q):
    seq = list(seq)
    for i, qi in enumerate(q):
        if rng.random() < 10 ** (-qi / 10):
            seq[i] = rng.choice([b for b in "ACGT" if b != seq[i]])
    return "".join(seq)


pairs = []
for i in range(N_PAIRS):
    insert = int(rng.normal(320, 60)) if rng.random() > 0.12 else int(rng.integers(60, 140))
    insert = max(insert, 40)
    start = int(rng.integers(0, REF_LEN - insert))
    frag = ref[start:start + insert]
    r1 = (frag + ADAPTER + "A" * READ_LEN)[:READ_LEN]           # read-through if insert < 150
    r2 = (revcomp(frag) + ADAPTER + "A" * READ_LEN)[:READ_LEN]
    q1, q2 = qualities(), qualities()
    pairs.append((f"read{i}", add_errors(r1, q1), q1, add_errors(r2, q2), q2, start, insert))
pairs += [pairs[j][:1] + pairs[j][1:] for j in rng.integers(0, N_PAIRS, 200)]   # PCR duplicates

for mate, si, qi in [("R1", 1, 2), ("R2", 3, 4)]:
    with gzip.open(f"data/{mate}.fastq.gz", "wt") as fh:
        for k, p in enumerate(pairs):
            fh.write(f"@{p[0]}_{k}/{mate[-1]}\n{p[si]}\n+\n{''.join(chr(x + 33) for x in p[qi])}\n")
print(f"Wrote {len(pairs)} pairs to data/R1.fastq.gz and data/R2.fastq.gz")


# ---------------------------------------------------------------
# 1. FastQC-style metrics on R1
# ---------------------------------------------------------------
def read_fastq(path):
    with gzip.open(path, "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                return
            s, _, q = fh.readline().strip(), fh.readline(), fh.readline().strip()
            yield h.strip(), s, q


def qc_report(records, label):
    seqs = [s for _, s, _ in records]
    quals = [np.frombuffer(q.encode(), np.uint8) - 33 for _, _, q in records]
    lengths = np.array([len(s) for s in seqs])
    per_pos = pd.DataFrame(quals).mean().to_numpy()            # NaN-safe for trimmed reads
    gc = np.array([(s.count("G") + s.count("C")) / max(len(s), 1) for s in seqs])
    adapter = np.mean([ADAPTER[:12] in s for s in seqs])
    dup = 1 - len(set(seqs)) / len(seqs)
    print(f"\n[{label}] reads={len(seqs)}  length {lengths.min()}-{lengths.max()} (mean {lengths.mean():.0f})")
    print("  mean Q at positions 1/50/100/150:",
          " / ".join(f"{per_pos[i]:.1f}" if i < len(per_pos) else "-" for i in (0, 49, 99, 149)))
    print(f"  reads with adapter: {100*adapter:.1f}%   GC: {100*gc.mean():.1f}% ± {100*gc.std():.1f}")
    print(f"  duplicated sequences: {100*dup:.1f}%")


r1 = list(read_fastq("data/R1.fastq.gz"))
qc_report(r1, "raw R1")


# ---------------------------------------------------------------
# 2. Trimming: adapter clip -> sliding-window Q20 -> min length 36
# ---------------------------------------------------------------
def trim(seq, qual, window=4, min_q=20, min_len=36):
    pos = seq.find(ADAPTER[:12])
    if pos >= 0:
        seq, qual = seq[:pos], qual[:pos]
    q = np.frombuffer(qual.encode(), np.uint8) - 33
    for i in range(0, max(len(q) - window + 1, 0)):
        if q[i:i + window].mean() < min_q:
            seq, qual = seq[:i], qual[:i]
            break
    return (seq, qual) if len(seq) >= min_len else None


trimmed = [(h, *t) for h, s, q in r1 if (t := trim(s, q))]
qc_report(trimmed, "trimmed R1")
print(f"  reads discarded (too short): {len(r1) - len(trimmed)}")

# ---------------------------------------------------------------
# 3. Alignment QC with pysam (we 'align' at the true position)
# ---------------------------------------------------------------
header = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": "chrSim", "LN": REF_LEN}]}
with pysam.AlignmentFile("data/sim.unsorted.bam", "wb", header=header) as bam:
    for k, (name, s1, q1, s2, q2, start, insert) in enumerate(pairs):
        unmapped = rng.random() < 0.02
        L = min(insert, READ_LEN)
        for mate, seq, q in ((1, s1, q1), (2, s2, q2)):
            a = pysam.AlignedSegment()
            a.query_name = f"{name}_{k}"
            a.query_sequence = seq[:L]
            a.query_qualities = pysam.qualitystring_to_array("".join(chr(x + 33) for x in q[:L]))
            a.flag = 1 | (64 if mate == 1 else 128)
            if unmapped:
                a.flag |= 4 | 8
                a.reference_id = a.next_reference_id = -1
            else:
                a.flag |= 2 | (32 if mate == 1 else 16)
                a.reference_id = a.next_reference_id = 0
                a.reference_start = start if mate == 1 else start + insert - L
                a.next_reference_start = start + insert - L if mate == 1 else start
                a.mapping_quality = 60
                a.cigartuples = [(0, L)]
                a.template_length = insert if mate == 1 else -insert
            bam.write(a)
pysam.sort("-o", "data/sim.bam", "data/sim.unsorted.bam")
pysam.index("data/sim.bam")

print("\n[samtools flagstat]")
print("\n".join(pysam.flagstat("data/sim.bam").splitlines()[:8]))

with pysam.AlignmentFile("data/sim.bam") as bam:
    tlen = [a.template_length for a in bam.fetch("chrSim") if a.is_read1 and a.template_length > 0]
    depth = np.array(bam.count_coverage("chrSim", 0, REF_LEN, quality_threshold=0)).sum(axis=0)
print(f"\nInsert size median {np.median(tlen):.0f} bp; % inserts < 150 bp: {100*np.mean(np.array(tlen) < 150):.1f}%")
print(f"Mean depth {depth.mean():.1f}x; % bases >= 20x: {100*np.mean(depth >= 20):.1f}%")

# ---------------------------------------------------------------
# 4. Sex check from normalised chrX / chrY depth
# ---------------------------------------------------------------
declared = ["F", "M", "F", "M", "F", "M"]
truth = ["F", "M", "F", "M", "M", "M"]                          # sample 5 is mislabelled
rows = []
for i, sex in enumerate(truth):
    auto = rng.normal(30, 2)
    x = auto * (1.0 if sex == "F" else 0.5) * rng.normal(1, 0.04)
    y = auto * (0.0 if sex == "F" else 0.5) * rng.normal(1, 0.05) + rng.normal(0.3, 0.1)  # mismapping noise
    rows.append({"sample": f"P{i+1}", "declared": declared[i], "X_ratio": x / auto, "Y_ratio": y / auto})
sexdf = pd.DataFrame(rows)
sexdf["inferred"] = np.where((sexdf.X_ratio < 0.75) & (sexdf.Y_ratio > 0.2), "M", "F")
sexdf["FLAG"] = np.where(sexdf.inferred != sexdf.declared, "<-- MISMATCH", "")
print("\n", sexdf.round(2).to_string(index=False))

# ---------------------------------------------------------------
# YOUR TURN
# 1. Plot mean quality per position before and after trimming.
# 2. Compare your trimming with fastp: fastp -i data/R1.fastq.gz -I data/R2.fastq.gz ...
# 3. Mark duplicates: samtools collate/fixmate/sort/markdup on data/sim.bam; is it ~5%?
# 4. Add a 46,XXY sample to the sex check. Which ratio pattern would it show?
# ---------------------------------------------------------------
