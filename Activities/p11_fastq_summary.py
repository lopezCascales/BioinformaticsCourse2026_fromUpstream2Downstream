"""Problem 11 (≈30 min) — Summarise many FASTQ(.gz) files: reads, bases, mean length, read N50,
mean quality, % bases >= Q30, GC%. Stream the files (never load them whole). Detect truncated files.
Run: python p11_fastq_summary.py
"""
import gzip
import os
import random


def n50(lengths):
    """Length L such that reads >= L contain at least half of all bases."""
    if not lengths:
        return 0
    s = sorted(lengths, reverse=True)
    half, acc = sum(s) / 2, 0
    for L in s:
        acc += L
        if acc >= half:
            return L


def summarise(path):
    opener = gzip.open if path.endswith(".gz") else open
    lengths, qsum, q30, gc, nlines = [], 0, 0, 0, 0
    with opener(path, "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            s, plus, q = fh.readline().rstrip(), fh.readline(), fh.readline().rstrip()
            nlines += 4
            if not h.startswith("@") or not plus.startswith("+") or len(s) != len(q):
                raise ValueError(f"{path}: malformed or truncated record near line {nlines - 3}")
            lengths.append(len(s))
            qs = [ord(c) - 33 for c in q]
            qsum += sum(qs); q30 += sum(x >= 30 for x in qs)
            gc += s.count("G") + s.count("C")
    bases = sum(lengths)
    return dict(file=os.path.basename(path), reads=len(lengths), bases=bases,
                mean_len=round(bases / len(lengths), 1), n50=n50(lengths),
                mean_q=round(qsum / bases, 1), pct_q30=round(100 * q30 / bases, 1), gc=round(100 * gc / bases, 1))


# ---------------------------------------------------------------- simulate 3 files
rng = random.Random(11)
os.makedirs("data", exist_ok=True)
def write(path, n, lenf, qf):
    with gzip.open(path, "wt") as fh:
        for i in range(n):
            L = lenf()
            fh.write(f"@r{i}\n{''.join(rng.choice('ACGT') for _ in range(L))}\n+\n"
                     f"{''.join(chr(33 + qf()) for _ in range(L))}\n")
write("data/illumina.fastq.gz", 2000, lambda: 150, lambda: min(41, max(2, int(rng.gauss(35, 4)))))
write("data/nanopore.fastq.gz", 200, lambda: int(rng.lognormvariate(8.5, 0.6)), lambda: max(2, int(rng.gauss(18, 4))))
write("data/broken.fastq.gz", 10, lambda: 100, lambda: 30)
with gzip.open("data/broken.fastq.gz", "at") as fh:
    fh.write("@truncated\nACGT\n+\n")              # missing quality line

for f in sorted(os.listdir("data")):
    if f.endswith((".fastq.gz", ".fq.gz")):
        try:
            print(summarise(os.path.join("data", f)))
        except ValueError as e:
            print("ERROR", e)

# ---------------------------------------------------------------- tests
assert n50([2, 3, 4, 5, 6, 7, 8, 9, 10]) == 8      # total 54, half 27: 10+9+8 = 27
assert n50([100]) == 100 and n50([]) == 0
assert n50([1, 1, 1, 1, 100]) == 100
print("all tests passed")
# Talking points: N50 is about bases, not reads; Q30% is per base; mean Q of a read should be
# computed on error probabilities (10^(-Q/10)) if you want the expected error rate (chapter 04).
