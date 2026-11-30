"""Problem 4 (≈25 min) — Exonic length per gene from a GTF (merge overlapping exons of all transcripts).
GTF is 1-based closed. Overlapping AND book-ended exons ([10,20] and [21,30]) are merged
(they cover contiguous bases). Output: gene_id, n_exons, merged_length.
Run: python p4_exon_union.py
"""
import re
from collections import defaultdict

GTF = """\
chr1\tsrc\tgene\t100\t500\t.\t+\t.\tgene_id "G1"; gene_name "ALPHA";
chr1\tsrc\texon\t100\t200\t.\t+\t.\tgene_id "G1"; transcript_id "T1";
chr1\tsrc\texon\t300\t400\t.\t+\t.\tgene_id "G1"; transcript_id "T1";
chr1\tsrc\texon\t150\t250\t.\t+\t.\tgene_id "G1"; transcript_id "T2";
chr1\tsrc\texon\t401\t500\t.\t+\t.\tgene_id "G1"; transcript_id "T2";
chr2\tsrc\texon\t10\t10\t.\t-\t.\tgene_id "G2"; transcript_id "T3";
chr2\tsrc\texon\t50\t60\t.\t-\t.\tgene_id "G2"; transcript_id "T3";
# a comment line
"""


def parse_attrs(s):
    return dict(re.findall(r'(\S+) "([^"]*)"', s))


def merge(intervals):
    """Merge 1-based closed intervals, including book-ended ones."""
    out = []
    for s, e in sorted(intervals):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def exonic_length(gtf_lines):
    exons = defaultdict(list)
    for line in gtf_lines:
        if not line.strip() or line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if f[2] != "exon":
            continue
        exons[parse_attrs(f[8])["gene_id"]].append((int(f[3]), int(f[4])))
    return {g: (len(iv), sum(e - s + 1 for s, e in merge(iv))) for g, iv in exons.items()}


res = exonic_length(GTF.splitlines())
print("gene -> (n exon records, merged exonic length):", res)

# ---------------------------------------------------------------- tests
assert merge([(10, 20), (21, 30)]) == [[10, 30]]            # book-ended -> merged
assert merge([(10, 20), (22, 30)]) == [[10, 20], [22, 30]]  # 1-base gap -> not merged
assert merge([(5, 100), (10, 20)]) == [[5, 100]]            # contained
# G1: [100,250] + [300,500] = 151 + 201 = 352;  G2: 1 + 11 = 12
assert res == {"G1": (4, 352), "G2": (2, 12)}
print("all tests passed")
# Talking points: same interval in BED would merge [9,20) and [20,30) with s <= prev_end (no +1);
# group by gene AND chromosome (PAR genes); real GTF: gzip, millions of lines -> stream, don't load.
