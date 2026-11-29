"""Exercise 3 — BED (0-based, half-open) vs GFF/GTF (1-based, closed).
Run: python ex3_coordinates.py

Rule:  BED start = GFF start - 1 ;  BED end = GFF end
       BED length = end - start ;  GFF length = end - start + 1
"""


def gff_to_bed(start, end):
    return start - 1, end


def bed_to_gff(start, end):
    return start + 1, end


def read_gff(path):
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        yield f[8].split("ID=")[1].split(";")[0], f[0], int(f[3]), int(f[4])


def read_bed(path):
    for line in open(path):
        f = line.split("\t")
        yield f[3], f[0], int(f[1]), int(f[2])


bed = {name: (c, s, e) for name, c, s, e in read_bed("data/features.bed")}
for name, chrom, s, e in read_gff("data/features.gff3"):
    bs, be = gff_to_bed(s, e)
    match = bed[name] == (chrom, bs, be)
    print(f"{name}: GFF {chrom}:{s}-{e} (len {e - s + 1}) -> BED {bs}-{be} "
          f"(len {be - bs})  matches features.bed: {match}")
    assert bed_to_gff(bs, be) == (s, e)

# A SNV at position 100 (1-based) is "99  100" in BED: length 1, not 0.
# YOUR TURN
# 1. Write overlaps(a, b) for two BED intervals. Do [10,20) and [20,30) overlap?
# 2. And in GFF, [10,20] and [20,30]? Explain the difference in one sentence.
# 3. Which convention do VCF (POS) and SAM (POS) use? Check it in hts-specs.
