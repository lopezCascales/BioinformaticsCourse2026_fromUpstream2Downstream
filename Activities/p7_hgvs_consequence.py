"""Problem 7 (≈40 min) — Genomic position -> HGVS c. notation -> protein consequence.
Given a transcript (exons in genomic 1-based coordinates, strand, CDS start/end) and an SNV on
the genome (+ strand), report c. notation (exonic, intronic c.N+d / c.N-d, UTR c.-N / c.*N),
consequence (synonymous, missense, nonsense, start_lost, stop_lost, splice_donor/acceptor,
intron, UTR) and HGVS p. (3-letter).
The script builds a synthetic gene on each strand so everything is testable.
Run: python p7_hgvs_consequence.py
"""
import itertools
import random

BASES = "TCAG"
AA1 = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {"".join(c): a for c, a in zip(itertools.product(BASES, repeat=3), AA1)}
THREE = dict(A="Ala", R="Arg", N="Asn", D="Asp", C="Cys", Q="Gln", E="Glu", G="Gly", H="His", I="Ile",
             L="Leu", K="Lys", M="Met", F="Phe", P="Pro", S="Ser", T="Thr", W="Trp", Y="Tyr", V="Val",
             **{"*": "Ter"})
COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(COMP)[::-1]


# ---------------------------------------------------------------- synthetic gene
def make_gene(strand, seed=7):
    rng = random.Random(seed)
    rand = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    sense = [c for c, a in CODON.items() if a != "*"]
    cds = "ATG" + "".join(rng.choice(sense) for _ in range(38)) + "TAA"          # 120 nt
    exon_tx = [rand(20) + cds[:40], cds[40:90], cds[90:] + rand(25)]            # 5'UTR 20, 3'UTR 25
    introns = ["GT" + rand(56) + "AG", "GT" + rand(76) + "AG"]
    tx = exon_tx[0] + introns[0] + exon_tx[1] + introns[1] + exon_tx[2]
    flank = 100
    genome = "N" + rand(flank) + (tx if strand == "+" else revcomp(tx)) + rand(flank)   # index 0 = pad
    # exon coordinates in transcript order, then convert to genomic 1-based
    tx_exons, p = [], 0
    for k, e in enumerate(exon_tx):
        tx_exons.append((p, p + len(e) - 1)); p += len(e) + (len(introns[k]) if k < 2 else 0)
    L = len(tx)
    if strand == "+":
        exons = [(flank + 1 + s, flank + 1 + e) for s, e in tx_exons]
        cds_lo, cds_hi = exons[0][0] + 20, exons[2][0] + 30 - 1
    else:
        exons = sorted((flank + L - e, flank + L - s) for s, e in tx_exons)
        cds_hi = exons[2][1] - 20                       # last (highest) exon is exon 1 on - strand
        cds_lo = exons[0][1] - 30 + 1
    return genome, exons, cds_lo, cds_hi, cds


# ---------------------------------------------------------------- mapping
def tx_positions(exons, strand):
    order = exons if strand == "+" else sorted(exons, reverse=True)
    pos = []
    for s, e in order:
        pos += list(range(s, e + 1)) if strand == "+" else list(range(e, s - 1, -1))
    return pos, order


def c_of_exonic(idx, i_first, i_last):
    v = idx - i_first + 1
    if v < 1:
        return f"c.{v - 1}"
    if idx > i_last:
        return f"c.*{idx - i_last}"
    return f"c.{v}"


def c_notation(g, exons, strand, cds_lo, cds_hi):
    pos, order = tx_positions(exons, strand)
    index = {p: i for i, p in enumerate(pos)}
    i_first = index[cds_lo if strand == "+" else cds_hi]
    i_last = index[cds_hi if strand == "+" else cds_lo]
    if g in index:
        return c_of_exonic(index[g], i_first, i_last), None
    for k in range(len(order) - 1):
        if strand == "+":
            end_prev, start_next = order[k][1], order[k + 1][0]
            if end_prev < g < start_next:
                d1, d2 = g - end_prev, start_next - g
                break
        else:
            end_prev, start_next = order[k][0], order[k + 1][1]
            if start_next < g < end_prev:
                d1, d2 = end_prev - g, g - start_next
                break
    else:
        raise ValueError(f"{g} is outside the transcript")
    if d1 <= d2:
        return c_of_exonic(index[end_prev], i_first, i_last) + f"+{d1}", ("donor" if d1 <= 2 else None)
    return c_of_exonic(index[start_next], i_first, i_last) + f"-{d2}", ("acceptor" if d2 <= 2 else None)


# ---------------------------------------------------------------- consequence
def consequence(g, ref, alt, genome, exons, strand, cds_lo, cds_hi, cds):
    if genome[g] != ref:
        raise ValueError(f"REF mismatch at {g}: genome has {genome[g]}, VCF says {ref}")
    c, splice = c_notation(g, exons, strand, cds_lo, cds_hi)
    t_ref = ref if strand == "+" else ref.translate(COMP)        # bases on the transcript strand
    t_alt = alt if strand == "+" else alt.translate(COMP)
    hgvs_c = f"{c}{t_ref}>{t_alt}"
    if splice:
        return hgvs_c, f"splice_{splice}_variant", "p.?"
    if "+" in c[2:] or "-" in c[2:]:
        return hgvs_c, "intron_variant", "p.(=)"
    if c.startswith("c.-") or c.startswith("c.*"):
        return hgvs_c, ("5_prime_UTR_variant" if c.startswith("c.-") else "3_prime_UTR_variant"), "p.(=)"
    n = int(c[2:])
    k = (n - 1) // 3
    codon = cds[3 * k:3 * k + 3]
    assert codon[(n - 1) % 3] == t_ref, "CDS and genome disagree"
    mut = codon[:(n - 1) % 3] + t_alt + codon[(n - 1) % 3 + 1:]
    a_ref, a_alt = CODON[codon], CODON[mut]
    p = f"p.({THREE[a_ref]}{k + 1}"
    if k == 0 and a_ref == "M" and a_alt != "M":
        return hgvs_c, "start_lost", "p.(Met1?)"
    if a_ref == a_alt:
        return hgvs_c, "synonymous_variant", p + "=)"
    if a_alt == "*":
        return hgvs_c, "stop_gained", p + "Ter)"
    if a_ref == "*":
        return hgvs_c, "stop_lost", p + f"{THREE[a_alt]}ext*?)"
    return hgvs_c, "missense_variant", p + f"{THREE[a_alt]})"


# ---------------------------------------------------------------- tests + demo
for strand in "+-":
    genome, exons, lo, hi, cds = make_gene(strand)
    first = lo if strand == "+" else hi
    step = 1 if strand == "+" else -1
    # c.1 is the A of ATG on the transcript strand
    assert c_notation(first, exons, strand, lo, hi)[0] == "c.1"
    assert genome[first] == ("A" if strand == "+" else "T")
    assert c_notation(first - step, exons, strand, lo, hi)[0] == "c.-1"
    # exon 1 (transcript order) = 20 nt 5'UTR + 40 nt CDS -> its last base is c.40
    ex1_end = exons[0][1] if strand == "+" else exons[2][0]
    assert c_notation(ex1_end, exons, strand, lo, hi)[0] == "c.40"
    assert c_notation(ex1_end + step, exons, strand, lo, hi) == ("c.40+1", "donor")
    ex2_start = exons[1][0] if strand == "+" else exons[1][1]
    assert c_notation(ex2_start - step, exons, strand, lo, hi) == ("c.41-1", "acceptor")
    last_cds = hi if strand == "+" else lo
    assert c_notation(last_cds, exons, strand, lo, hi)[0] == "c.120"
    assert c_notation(last_cds + step, exons, strand, lo, hi)[0] == "c.*1"
    # start codon A>G -> start_lost
    alt = "G" if strand == "+" else "C"
    assert consequence(first, genome[first], alt, genome, exons, strand, lo, hi, cds)[1] == "start_lost"
    # find a codon where a single change creates a stop (nonsense)
    pos, _ = tx_positions(exons, strand)
    i0 = pos.index(first)
    found = False
    for n in range(4, 118):
        k, off = (n - 1) // 3, (n - 1) % 3
        for b in "ACGT":
            codon = cds[3 * k:3 * k + 3]
            if b != codon[off] and CODON[codon[:off] + b + codon[off + 1:]] == "*":
                g = pos[i0 + n - 1]
                gb = b if strand == "+" else b.translate(COMP)
                res = consequence(g, genome[g], gb, genome, exons, strand, lo, hi, cds)
                assert res[1] == "stop_gained" and res[2].endswith("Ter)")
                print(f"strand {strand}: example nonsense {res}")
                found = True
                break
        if found:
            break
    try:
        consequence(first, "C" if genome[first] != "C" else "G", "A", genome, exons, strand, lo, hi, cds)
        raise AssertionError("REF mismatch not detected")
    except ValueError:
        pass
    mid_intron = (exons[0][1] + exons[1][0]) // 2
    print(f"strand {strand}: mid-intron {mid_intron} ->", c_notation(mid_intron, exons, strand, lo, hi)[0])
print("all tests passed")
# Talking points: always validate REF against the genome; transcript choice (MANE Select) changes c.;
# indels need 3' shifting in HGVS (opposite of VCF left-alignment!); use VEP / VariantValidator in practice.
