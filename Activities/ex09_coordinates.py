"""Chapter 09 — Coordinates, CIGAR, strand, overlaps, indel normalisation, chr names.
Run: python ex09_coordinates.py
Requires: numpy, pandas, pysam
"""
import re

import numpy as np
import pandas as pd
import pysam

# ---------------------------------------------------------------
# 1. Same base, three notations
# ---------------------------------------------------------------
def sam_pos_to_bed(pos1, length):
    return pos1 - 1, pos1 - 1 + length          # 0-based half-open

def bed_to_region(chrom, s, e):
    return f"{chrom}:{s + 1}-{e}"               # samtools/IGV region strings are 1-based

header = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "chr1", "LN": 1000}]})
a = pysam.AlignedSegment(header)
a.query_name, a.query_sequence, a.cigarstring = "r1", "A" * 20, "20M"
a.reference_id, a.reference_start = 0, 99       # pysam is 0-based
print("SAM line :", a.to_string().split("\t")[:6], "  <- POS printed as 100 (1-based)")
print("pysam    : reference_start =", a.reference_start, ", reference_end =", a.reference_end)
print("BED      :", sam_pos_to_bed(100, 20), "  region:", bed_to_region("chr1", *sam_pos_to_bed(100, 20)))

# ---------------------------------------------------------------
# 2. CIGAR -> reference span
# ---------------------------------------------------------------
CONSUMES_REF = set("MDN=X")

def ref_end_1based(pos1, cigar):
    span = sum(int(n) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar) if op in CONSUMES_REF)
    return pos1 + span - 1

print("\nCIGAR checks (pos=100):")
for cig in ["50M", "5S20M2I10M3D15M", "10M1000N40M", "3H47M"]:
    qlen = sum(int(n) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cig) if op in "MIS=X")
    b = pysam.AlignedSegment(header)
    b.query_name, b.query_sequence, b.cigarstring = "r", "A" * qlen, cig
    b.reference_id, b.reference_start = 0, 99
    mine = ref_end_1based(100, cig)
    print(f"  {cig:<18} my last base = {mine:<5} pysam reference_end (0-based excl.) = {b.reference_end}"
          f"  -> {'OK' if mine == b.reference_end else 'MISMATCH'}")

# ---------------------------------------------------------------
# 3. Strand-aware TSS and promoters (BED, 0-based)
# ---------------------------------------------------------------
genes = pd.DataFrame({
    "chrom": ["chr1"] * 4, "start": [1000, 5000, 300, 9000], "end": [3000, 8000, 900, 12000],
    "name": ["geneA", "geneB", "geneC", "geneD"], "strand": ["+", "-", "+", "-"]})
genes["tss"] = np.where(genes.strand == "+", genes.start, genes.end - 1)   # 0-based base of TSS
up, down = 2000, 500
genes["prom_start"] = np.where(genes.strand == "+", genes.tss - up, genes.tss - down + 1)
genes["prom_end"] = np.where(genes.strand == "+", genes.tss + down, genes.tss + up + 1)
genes["prom_start"] = genes["prom_start"].clip(lower=0)
print("\n", genes[["name", "strand", "start", "end", "tss", "prom_start", "prom_end"]].to_string(index=False))

# ---------------------------------------------------------------
# 4. Overlaps: brute force vs sorted sweep
# ---------------------------------------------------------------
def overlaps_half_open(a, b):
    return a[0] < b[1] and b[0] < a[1]

def overlaps_closed(a, b):
    return a[0] <= b[1] and b[0] <= a[1]

print("\n[10,20) vs [20,30) half-open overlap:", overlaps_half_open((10, 20), (20, 30)))
print("[10,20] vs [20,30] closed overlap    :", overlaps_closed((10, 20), (20, 30)))

rng = np.random.default_rng(9)
peaks = np.sort(rng.integers(0, 2_000_000, 20000))
peaks = np.column_stack([peaks, peaks + rng.integers(100, 1000, peaks.size)])
feats = np.sort(rng.integers(0, 2_000_000, 2000))
feats = np.column_stack([feats, feats + rng.integers(1000, 20000, feats.size)])

def brute(feats, peaks):
    return sum(overlaps_half_open(f, p) for f in feats for p in peaks)

def sweep(feats, peaks):
    """Peaks sorted by start. For each feature, binary-search candidates. O((n+m) log m)."""
    max_len = (peaks[:, 1] - peaks[:, 0]).max()
    starts = peaks[:, 0]
    total = 0
    for s, e in feats:
        lo = np.searchsorted(starts, s - max_len, "left")   # peaks starting too early can't reach s
        hi = np.searchsorted(starts, e, "left")             # peaks starting at/after e don't overlap
        cand = peaks[lo:hi]
        total += int(np.sum(cand[:, 1] > s))
    return total

import time
t = time.perf_counter(); n_sweep = sweep(feats, peaks); t_sweep = time.perf_counter() - t
sub = feats[:100]
t = time.perf_counter(); n_brute_sub = brute(sub, peaks); t_brute = time.perf_counter() - t
assert n_brute_sub == sweep(sub, peaks)
print(f"\nOverlapping (feature, peak) pairs: {n_sweep}")
print(f"  sweep, all 2000 features: {t_sweep*1000:.0f} ms | brute force, only 100 features: {t_brute*1000:.0f} ms")

# ---------------------------------------------------------------
# 5. Indel normalisation (left-align + trim), like `bcftools norm`
# ---------------------------------------------------------------
REF = "NCTGGAAAATCAGTCAGTCAGTTTA"       # 1-based: index 1 = 'C' (index 0 is a pad)

def normalise(pos, ref, alt, genome=REF):
    assert genome[pos:pos + len(ref)] == ref, f"REF {ref} does not match genome at {pos}"
    # trim shared suffix, then shared prefix (keep >= 1 base)
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    # left-align: while last bases equal, shift left using the base before pos
    while ref[-1] == alt[-1] and pos > 1:
        prev = genome[pos - 1]
        ref, alt, pos = prev + ref[:-1], prev + alt[:-1], pos - 1
    return pos, ref, alt

print("\nThree spellings of deleting one 'A' from GAAAA (positions 4-8):")
for v in [(4, "GA", "G"), (7, "AA", "A"), (6, "AAAT", "AAT")]:
    print(f"  {v} -> {normalise(*v)}")
print("One 'TCAG' unit deleted from a tandem repeat:")
for v in [(8, "ATCAG", "A"), (12, "GTCAG", "G"), (16, "GTCAG", "G")]:
    print(f"  {v} -> {normalise(*v)}")

# ---------------------------------------------------------------
# 6. Chromosome names and genome build
# ---------------------------------------------------------------
def to_ucsc(c):
    c = str(c)
    if c in ("MT", "M", "chrMT"):
        return "chrM"
    return c if c.startswith("chr") else "chr" + c

print("\nRenamed:", [to_ucsc(c) for c in ["1", "X", "MT", "chr2"]])
CHR1 = {249250621: "hg19/GRCh37", 248956422: "hg38/GRCh38", 248387328: "T2T-CHM13"}
for length in (249250621, 248956422):
    print(f"chr1 length {length:,} -> {CHR1.get(length, 'unknown')}")

# ---------------------------------------------------------------
# YOUR TURN
# 1. Write gff_to_bed() and test it on a single-base feature (start == end in GFF).
# 2. Extend sweep() to return the pairs, not just the count; compare with pyranges/pybedtools.
# 3. Normalise (12, "AGTCAGTC", "AGTC") by hand first, then check with normalise().
# 4. Real data: bcftools norm -f ref.fa -m -any in.vcf.gz | bcftools view -H | head
# ---------------------------------------------------------------
