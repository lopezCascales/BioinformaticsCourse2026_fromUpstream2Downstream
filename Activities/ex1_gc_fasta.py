"""Exercise 1 — GC content per FASTA record, robust to broken input.
Run:  python ex1_gc_fasta.py data/broken.fasta
      python ex1_gc_fasta.py data/no_header.fasta
No dependencies (in an interview you may not be allowed Biopython).

Cases it must handle: wrapped lines, lowercase, blank lines,
N/ambiguity codes, empty records, and sequence before the first header.
"""
import sys


def read_fasta(path):
    """Generator yielding (id, sequence). Raises ValueError if there is
    sequence before the first header."""
    name, chunks = None, []
    with open(path) as fh:
        for lineno, line in enumerate(fh, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0] if len(line) > 1 else f"unnamed_{lineno}", []
            else:
                if name is None:
                    raise ValueError(f"{path}:{lineno}: sequence before the first '>' header")
                chunks.append(line.upper())
    if name is not None:
        yield name, "".join(chunks)


def gc_content(seq):
    """GC over defined bases (A, C, G, T). Returns None if there are none."""
    acgt = sum(seq.count(b) for b in "ACGT")
    if acgt == 0:
        return None
    return (seq.count("G") + seq.count("C")) / acgt


def main(path):
    try:
        for name, seq in read_fasta(path):
            gc = gc_content(seq)
            if gc is None:
                print(f"{name}\tNA\t(no A/C/G/T bases)", file=sys.stderr)
            else:
                n_frac = seq.count("N") / len(seq)
                print(f"{name}\t{len(seq)}\t{gc:.3f}\tN={n_frac:.2f}")
    except ValueError as e:
        sys.exit(f"ERROR: {e}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "data/broken.fasta")

# YOUR TURN
# 1. Decide and document: do Ns count in the denominator? Change gc_content and
#    explain in one line why your choice is reasonable.
# 2. Add support for .gz files (hint: gzip.open in "rt" mode).
# 3. Detect duplicate IDs and warn on stderr.
