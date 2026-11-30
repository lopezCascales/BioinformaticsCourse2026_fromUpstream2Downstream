"""Problem 1 (≈25 min) — Longest ORF in all six reading frames.
Input: a DNA sequence. Output: the longest ORF (ATG ... stop) on either strand:
strand, frame, 1-based start/end on the forward strand, and its protein.
Run: python p1_orfs.py
"""
import itertools

BASES = "TCAG"
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {"".join(c): a for c, a in zip(itertools.product(BASES, repeat=3), AA)}
COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(s):
    return s.translate(COMP)[::-1]


def translate(s):
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def orfs_in_frame(seq, frame):
    """Yield (start, end) 0-based half-open on `seq` for ATG..stop in this frame."""
    start = None
    for i in range(frame, len(seq) - 2, 3):
        codon = seq[i:i + 3]
        if start is None and codon == "ATG":
            start = i
        elif start is not None and CODON.get(codon) == "*":
            yield start, i + 3
            start = None


def longest_orf(seq, min_aa=1):
    seq = seq.upper().replace("\n", "")
    n, best = len(seq), None
    for strand, s in (("+", seq), ("-", revcomp(seq))):
        for frame in range(3):
            for a, b in orfs_in_frame(s, frame):
                # convert to forward-strand 1-based coordinates
                fwd = (a + 1, b) if strand == "+" else (n - b + 1, n - a)
                cand = (b - a, strand, frame, fwd, translate(s[a:b]))
                if (b - a) // 3 - 1 >= min_aa and (best is None or cand[0] > best[0]):
                    best = cand
    return best


# ---------------------------------------------------------------- tests
assert revcomp("ATGC") == "GCAT"
assert translate("ATGGCCTAA") == "MA*"
assert longest_orf("CCATGAAATAGCC")[1:] == ("+", 2, (3, 11), "MK*")
# ORF on the reverse strand: revcomp of ATGTTTGGGTGA
rc = revcomp("ATGTTTGGGTGA")
assert longest_orf("AA" + rc + "AA")[1] == "-"
assert longest_orf("CCCCCC") is None                       # no ORF
assert longest_orf("ATGAAA") is None                       # no stop codon -> not an ORF here

seq = "TTATGCGTACGTAGCATGAAACCCGGGTTTTAGAATGCCCTGACATTTTCATGCTTTAA"
print("Longest ORF:", longest_orf(seq))
print("all tests passed")

# Talking points: open ORFs without a stop codon (report or not?), alternative start codons,
# nested ORFs (we keep the first ATG), N bases (translated as X), complexity O(n).
