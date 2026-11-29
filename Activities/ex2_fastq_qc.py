"""Exercise 2 — Validate a FASTQ file and compute mean quality (Phred+33).
Run: python ex2_fastq_qc.py data/reads.fastq

Errors planted in data/reads.fastq:
  r2: quality string shorter than the sequence
  r4: truncated record (file ends mid-record)
"""
import sys


def phred33(qual):
    return [ord(c) - 33 for c in qual]


def read_fastq(path):
    with open(path) as fh:
        lines = [l.rstrip("\n") for l in fh]
    for i in range(0, len(lines), 4):
        rec = lines[i:i + 4]
        n = i // 4 + 1
        if len(rec) < 4:
            yield n, None, f"truncated record ({len(rec)} of 4 lines)"
            continue
        head, seq, plus, qual = rec
        if not head.startswith("@") or not plus.startswith("+"):
            yield n, None, "missing '@' header or '+' separator"
        elif len(seq) != len(qual):
            yield n, None, f"seq length ({len(seq)}) != qual length ({len(qual)})"
        else:
            yield n, (head[1:], seq, qual), None


def main(path):
    ok = bad = 0
    for n, rec, err in read_fastq(path):
        if err:
            bad += 1
            print(f"record {n}: ERROR {err}", file=sys.stderr)
            continue
        ok += 1
        rid, seq, qual = rec
        q = phred33(qual)
        print(f"{rid}\tlen={len(seq)}\tmeanQ={sum(q)/len(q):.1f}\tminQ={min(q)}")
    print(f"\nvalid={ok}  invalid={bad}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "data/reads.fastq")

# FOR THE INTERVIEW: Q = -10·log10(P_error).  Q20 = 1 % error, Q30 = 0.1 %.
# 'I' = Q40, '#' = Q2 in Phred+33.
# YOUR TURN
# 1. Trim 3' ends with Q < 20 (simple trimming) and print the final length.
# 2. Compute the mean error probability of a read (it is NOT 10^(-meanQ/10)!).
