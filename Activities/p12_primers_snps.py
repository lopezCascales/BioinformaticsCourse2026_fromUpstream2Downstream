"""Problem 12 (≈35 min) — Locate a PCR primer pair (<= 1 mismatch) on a reference, report the
amplicon, and flag known SNPs under the primers (allele dropout risk, worst at the 3' end).
Coordinates: report 1-based closed (like a lab report), work 0-based internally.
Run: python p12_primers_snps.py
"""
import random

COMP = str.maketrans("ACGT", "TGCA")
revcomp = lambda s: s.translate(COMP)[::-1]


def hits(ref, primer, max_mm=1):
    """All 0-based starts where primer matches ref on + strand with <= max_mm mismatches."""
    k, out = len(primer), []
    for i in range(len(ref) - k + 1):
        mm = 0
        for a, b in zip(ref[i:i + k], primer):
            mm += a != b
            if mm > max_mm:
                break
        else:
            out.append((i, mm))
    return out


def find_amplicon(ref, fwd, rev, max_mm=1, max_len=2000):
    f_hits = hits(ref, fwd, max_mm)
    r_hits = hits(ref, revcomp(rev), max_mm)          # reverse primer binds the + strand as its revcomp
    products = []
    for fs, fmm in f_hits:
        for rs, rmm in r_hits:
            end = rs + len(rev)
            if fs < rs and 0 < end - fs <= max_len:
                products.append(dict(start1=fs + 1, end1=end, size=end - fs, fwd_mm=fmm, rev_mm=rmm,
                                     fwd_site=(fs, fs + len(fwd)), rev_site=(rs, end)))
    return products


def snps_under_primers(product, snps, fwd_len, rev_len):
    flags = []
    for pos1, rsid in snps:
        p0 = pos1 - 1
        for name, (s, e), plen in (("forward", product["fwd_site"], fwd_len), ("reverse", product["rev_site"], rev_len)):
            if s <= p0 < e:
                # distance from the primer's 3' end: forward primer 3' end is at e-1, reverse at s
                d3 = (e - 1 - p0) if name == "forward" else (p0 - s)
                flags.append(f"{rsid} at {pos1} under {name} primer, {d3} bp from 3' end"
                             + ("  <-- HIGH RISK" if d3 < 5 else ""))
    return flags


rng = random.Random(12)
ref = "".join(rng.choice("ACGT") for _ in range(3000))
fwd = ref[400:422]                                  # 22-mer
rev = revcomp(ref[700:721])                         # 21-mer on the - strand
fwd_with_mm = fwd[:10] + ("A" if fwd[10] != "A" else "C") + fwd[11:]
snps = [(419, "rs111"), (705, "rs222"), (550, "rs333")]

prods = find_amplicon(ref, fwd_with_mm, rev)
for p in prods:
    print({k: v for k, v in p.items() if not k.endswith("site")})
    for f in snps_under_primers(p, snps, len(fwd), len(rev)):
        print("  ", f)

# ---------------------------------------------------------------- tests
assert hits("AAACGTAAA", "CGT") == [(3, 0)]
assert hits("TTCGATT", "CGT") == [(2, 1)]          # CGA: one mismatch
assert len(prods) == 1 and prods[0]["start1"] == 401 and prods[0]["end1"] == 721 and prods[0]["size"] == 321
assert prods[0]["fwd_mm"] == 1 and prods[0]["rev_mm"] == 0
fl = snps_under_primers(prods[0], snps, len(fwd), len(rev))
assert len(fl) == 2 and "rs111" in fl[0] and "HIGH RISK" in fl[0] and "rs333" not in " ".join(fl)
print("all tests passed")
# Talking points: search both strands; multiple products = non-specific primers (use BLAST/Primer-BLAST,
# in-silico PCR); check SNPs with gnomAD/dbSNP before ordering primers (SNPCheck); O(n*k) is fine here,
# for genomes use an index (BWA/bowtie2 for short sequences).
