"""Problem 9 (≈30 min) — Parse SAM text (no libraries): decode FLAGs, filter reads, count reads per exon.
Keep: mapped, primary (not secondary 256, not supplementary 2048), not duplicate (1024),
not QC-fail (512), MAPQ >= 20. A read counts for an exon if its reference span (from CIGAR) overlaps it.
Run: python p9_sam_flags.py
"""
import re

FLAGS = {1: "paired", 2: "proper_pair", 4: "unmapped", 8: "mate_unmapped", 16: "reverse",
         32: "mate_reverse", 64: "read1", 128: "read2", 256: "secondary", 512: "qc_fail",
         1024: "duplicate", 2048: "supplementary"}
EXCLUDE = 4 | 256 | 512 | 1024 | 2048          # = 3844, same as samtools view -F 3844

SAM = """\
@HD\tVN:1.6\tSO:coordinate
@SQ\tSN:chr1\tLN:10000
r1\t99\tchr1\t100\t60\t50M\t=\t300\t250\tA\t*
r2\t147\tchr1\t300\t60\t50M\t=\t100\t-250\tA\t*
r3\t1123\tchr1\t120\t60\t50M\t=\t320\t250\tA\t*
r4\t355\tchr1\t130\t0\t50M\t=\t330\t250\tA\t*
r5\t2145\tchr1\t140\t60\t20S30M\t=\t330\t250\tA\t*
r6\t99\tchr1\t180\t10\t50M\t=\t400\t270\tA\t*
r7\t4\t*\t0\t0\t*\t*\t0\t0\tA\t*
r8\t99\tchr1\t480\t60\t10M500N40M\t=\t1200\t770\tA\t*
r9\t611\tchr1\t150\t60\t50M\t=\t350\t250\tA\t*
"""
EXONS = [("chr1", 100, 199, "ex1"), ("chr1", 300, 399, "ex2"), ("chr1", 1000, 1099, "ex3")]   # 1-based closed


def decode(flag):
    return [name for bit, name in FLAGS.items() if flag & bit]


def ref_span(pos, cigar):
    n = sum(int(k) for k, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar) if op in "MDN=X")
    return pos, pos + n - 1


def blocks(pos, cigar):
    """Aligned blocks (skip N = introns), so spliced reads don't 'cover' the intron."""
    out, cur = [], pos
    for k, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        k = int(k)
        if op in "M=XD":
            out.append((cur, cur + k - 1)); cur += k
        elif op == "N":
            cur += k
    return out


def count(sam, exons, min_mapq=20):
    counts = {e[3]: 0 for e in exons}
    reasons = {}
    for line in sam.splitlines():
        if line.startswith("@") or not line.strip():
            continue
        f = line.split("\t")
        name, flag, chrom, pos, mapq, cigar = f[0], int(f[1]), f[2], int(f[3]), int(f[4]), f[5]
        if flag & EXCLUDE:
            reasons[name] = "+".join(d for d in decode(flag) if d in ("unmapped", "secondary", "qc_fail",
                                                                     "duplicate", "supplementary"))
            continue
        if mapq < min_mapq:
            reasons[name] = f"MAPQ {mapq}"
            continue
        for s, e in blocks(pos, cigar):
            for c, es, ee, ename in exons:
                if c == chrom and s <= ee and es <= e:
                    counts[ename] += 1
    return counts, reasons


counts, reasons = count(SAM, EXONS)
print("reads per exon:", counts)
print("excluded:", reasons)
print("decode(1123) =", decode(1123))

# ---------------------------------------------------------------- tests
assert decode(99) == ["paired", "proper_pair", "mate_reverse", "read1"]
assert ref_span(480, "10M500N40M") == (480, 1029)
assert blocks(480, "10M500N40M") == [(480, 489), (990, 1029)]
assert counts == {"ex1": 1, "ex2": 1, "ex3": 1}      # r1 (ex1), r2 (ex2), r8 2nd block (ex3)
assert set(reasons) == {"r3", "r4", "r5", "r6", "r7", "r9"}
assert reasons["r3"] == "duplicate" and reasons["r6"] == "MAPQ 10"
print("all tests passed")
# Note: r8's first block (480-489) is in no exon, but its second block reaches ex3.
# Counting fragments vs reads (pairs counted once?) is a question to ASK — featureCounts -p does fragments.
