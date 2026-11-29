"""Exercise 4 — Quick VCF summary: SNV vs indel, multi-allelic sites, Ti/Tv.
Run: python ex4_vcf.py data/variants.vcf
"""
import sys
from collections import Counter

TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}


def classify(ref, alt):
    if len(ref) == len(alt) == 1:
        return "SNV"
    if len(ref) == len(alt):
        return "MNV"
    return "insertion" if len(alt) > len(ref) else "deletion"


def main(path, only_pass=True):
    kinds, ti, tv, multi = Counter(), 0, 0, 0
    for line in open(path):
        if line.startswith("#"):
            continue
        chrom, pos, _id, ref, alts, qual, filt = line.rstrip("\n").split("\t")[:7]
        if only_pass and filt != "PASS":
            continue
        alts = alts.split(",")
        if len(alts) > 1:
            multi += 1
        for alt in alts:
            k = classify(ref, alt)
            kinds[k] += 1
            if k == "SNV":
                if (ref, alt) in TRANSITIONS:
                    ti += 1
                else:
                    tv += 1
    print(dict(kinds), f"multi_allelic={multi}")
    print(f"Ti={ti} Tv={tv} Ti/Tv={ti / tv:.2f}" if tv else "Tv=0")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "data/variants.vcf")

# FOR THE INTERVIEW: expected Ti/Tv is ~2.0–2.1 for human whole genome
# and ~3.0 for exome. A value near 0.5 suggests many false positives.
# YOUR TURN
# 1. Also count the variants that are NOT PASS, broken down by filter.
# 2. Normalise an indel to its minimal representation ("AT -> A" already is; make one that isn't).
