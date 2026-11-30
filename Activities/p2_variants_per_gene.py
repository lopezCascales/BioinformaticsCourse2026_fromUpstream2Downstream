"""Problem 2 (≈30 min) — Count PASS variants per panel gene; list variants outside the panel.
Inputs (written by this script into data/): panel.bed (0-based) and calls.vcf (1-based).
Edge cases on purpose: chr naming mismatch ('7' vs 'chr7'), a variant exactly at a BED end,
a variant at a BED start, a non-PASS call, a multi-allelic site, a header-only VCF.
Run: python p2_variants_per_gene.py
"""
import bisect
import os
from collections import defaultdict

os.makedirs("data", exist_ok=True)
open("data/panel.bed", "w").write(
    "chr7\t100\t200\tCFTR\nchr7\t300\t400\tCFTR\nchr13\t1000\t1100\tBRCA2\nchr17\t50\t60\tBRCA1\n")
open("data/calls.vcf", "w").write(
    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    "7\t101\t.\tA\tG\t50\tPASS\t.\n"          # BED start 100 -> 1-based 101 is INSIDE
    "chr7\t200\t.\tC\tT\t50\tPASS\t.\n"        # 1-based 200 = last base of [100,200) -> INSIDE
    "chr7\t201\t.\tC\tT\t50\tPASS\t.\n"        # just outside
    "chr7\t350\t.\tG\tA,C\t50\tPASS\t.\n"      # multi-allelic: count as 1 site, 2 alleles
    "chr13\t1050\t.\tT\tC\t10\tLowQual\t.\n"   # not PASS
    "chr17\t55\t.\tG\tT\t50\tPASS\t.\n")


def norm_chrom(c):
    return c if c.startswith("chr") else "chr" + c


def load_bed(path):
    by_chrom = defaultdict(list)
    for line in open(path):
        c, s, e, g = line.split()[:4]
        by_chrom[norm_chrom(c)].append((int(s), int(e), g))
    for c in by_chrom:
        by_chrom[c].sort()
    starts = {c: [iv[0] for iv in ivs] for c, ivs in by_chrom.items()}
    return by_chrom, starts


def gene_at(bed, starts, chrom, pos1):
    """Return gene for a 1-based position, or None. Assumes non-overlapping targets."""
    p0 = pos1 - 1                                    # 1-based -> 0-based base index
    ivs = bed.get(chrom, [])
    i = bisect.bisect_right(starts.get(chrom, []), p0) - 1
    if i >= 0 and ivs[i][0] <= p0 < ivs[i][1]:
        return ivs[i][2]
    return None


def count(vcf_path, bed_path):
    bed, starts = load_bed(bed_path)
    per_gene = {g: 0 for ivs in bed.values() for _, _, g in ivs}
    outside, skipped = [], 0
    for line in open(vcf_path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        chrom, pos, filt = norm_chrom(f[0]), int(f[1]), f[6]
        if filt not in ("PASS", "."):
            skipped += 1
            continue
        g = gene_at(bed, starts, chrom, pos)
        if g:
            per_gene[g] += 1
        else:
            outside.append(f"{chrom}:{pos}")
    return per_gene, outside, skipped


per_gene, outside, skipped = count("data/calls.vcf", "data/panel.bed")
print("PASS variants per gene:", per_gene)
print("outside panel:", outside, "| non-PASS skipped:", skipped)

# ---------------------------------------------------------------- tests
assert per_gene == {"CFTR": 3, "BRCA2": 0, "BRCA1": 1}
assert outside == ["chr7:201"] and skipped == 1
open("data/empty.vcf", "w").write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
assert count("data/empty.vcf", "data/panel.bed")[0] == {"CFTR": 0, "BRCA2": 0, "BRCA1": 0}
print("all tests passed")
# Talking points: genes with zero variants must still appear; overlapping targets (use an
# interval tree / bedtools); scale: millions of variants -> sort both and sweep, or tabix queries.
