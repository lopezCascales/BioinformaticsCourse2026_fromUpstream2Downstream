"""Problem 3 (≈30 min) — Demultiplex reads by index, allowing 1 mismatch.
1. Validate the sample sheet: duplicated indexes, and pairs of indexes at Hamming distance <= 2
   (then a 1-mismatch read could be ambiguous).
2. Assign each read index to a sample: exact match, else unique 1-mismatch match, else 'undetermined'.
Run: python p3_demultiplex.py
"""
from collections import Counter
from itertools import combinations


def hamming(a, b):
    if len(a) != len(b):
        raise ValueError(f"index lengths differ: {a} {b}")
    return sum(x != y for x, y in zip(a, b))


def validate(sheet):
    problems = []
    counts = Counter(sheet.values())
    problems += [f"duplicated index {i}" for i, n in counts.items() if n > 1]
    for (s1, i1), (s2, i2) in combinations(sheet.items(), 2):
        if i1 != i2 and hamming(i1, i2) <= 2:
            problems.append(f"{s1}/{s2} indexes too similar (distance {hamming(i1, i2)})")
    return problems


def build_lookup(sheet, max_mm=1):
    """Precompute every index within max_mm mismatches -> sample (hash lookup, O(1) per read)."""
    lookup, ambiguous = {}, set()
    for sample, idx in sheet.items():
        variants = {idx}
        if max_mm:
            variants |= {idx[:k] + b + idx[k + 1:] for k in range(len(idx)) for b in "ACGTN" if b != idx[k]}
        for v in variants:
            if v in lookup and lookup[v] != sample:
                ambiguous.add(v)
            lookup.setdefault(v, sample)
    for v in ambiguous:
        lookup.pop(v)
    return lookup


def demultiplex(read_indexes, sheet):
    lookup = build_lookup(sheet)
    return Counter(lookup.get(r, "undetermined") for r in read_indexes)


sheet = {"P001": "ACGTACGT", "P002": "TGCATGCA", "P003": "GGGGCCCC", "P004": "ACGTACGA"}
print("sample sheet problems:", validate(sheet))
good_sheet = {k: v for k, v in sheet.items() if k != "P004"}
reads = ["ACGTACGT"] * 5 + ["ACGTACGG"] * 2 + ["TGCATGCA"] * 3 + ["TGCATGCN"] + ["AAAAAAAA"] * 2
print("counts:", dict(demultiplex(reads, good_sheet)))

# ---------------------------------------------------------------- tests
assert hamming("ACGT", "ACGA") == 1
assert validate({"a": "AAAA", "b": "AAAA"}) == ["duplicated index AAAA"]
assert any("P001/P004" in p for p in validate(sheet))
c = demultiplex(reads, good_sheet)
assert c["P001"] == 7 and c["P002"] == 4 and c["undetermined"] == 2
# with P004 present, ACGTACGG is 1 mismatch from both P001 and P004 -> must be undetermined
assert demultiplex(["ACGTACGG"], sheet)["undetermined"] == 1
print("all tests passed")
# Talking points: precomputing neighbours turns O(reads x samples) into O(reads);
# dual indexes (i7+i5); index hopping on patterned flow cells; use bcl-convert in practice.
