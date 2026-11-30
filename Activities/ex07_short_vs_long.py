"""Chapter 07 — Short vs long reads: error profiles, mappability in duplications, phasing, SV evidence.
Everything is simulated so the 'truth' is known.
Run: python ex07_short_vs_long.py
Requires: numpy, pandas
"""
import numpy as np
import pandas as pd

rng = np.random.default_rng(7)

# ---------------------------------------------------------------
# 0. A 1 Mb diploid 'chromosome': 2 identical copies of a 20 kb segmental duplication, het SNPs, a 3 kb deletion
# ---------------------------------------------------------------
L = 1_000_000
dup_len = 20_000
dup_a = (200_000, 200_000 + dup_len)                                   # copy 1
dup_b = (600_000, 600_000 + dup_len)                                   # copy 2 (identical sequence)
het = np.sort(rng.choice(L, 1000, replace=False))                   # ~1 het SNP per kb
deletion = (800_000, 803_000)                                          # het deletion on haplotype 2

PLATFORMS = {  # read length model, error rate, fraction of errors that are indels, depth
    "Illumina 2x150": dict(length=lambda: 150, err=0.001, indel_frac=0.05, depth=30, paired=True),
    "PacBio HiFi": dict(length=lambda: int(rng.normal(15000, 3000)), err=0.001, indel_frac=0.5, depth=30, paired=False),
    "ONT R10 (sup)": dict(length=lambda: int(rng.lognormal(9.6, 0.7)), err=0.02, indel_frac=0.6, depth=30, paired=False),
}

# ---------------------------------------------------------------
# 1. Error profiles: substitutions vs indels, and homopolymers
# ---------------------------------------------------------------
print("1. Error profile per 100 kb of sequence (simulated):")
seq = rng.choice(list("ACGT"), 100_000)
runs = np.concatenate([[0], np.flatnonzero(seq[1:] != seq[:-1]) + 1, [seq.size]])
in_hp = np.zeros(seq.size, bool)
for s, e in zip(runs[:-1], runs[1:]):
    if e - s >= 5:
        in_hp[s:e] = True                                              # homopolymer >= 5 bp
for name, p in PLATFORMS.items():
    hp_boost = 5 if "ONT" in name else (2 if "HiFi" in name else 1)    # ONT/HiFi indels concentrate in homopolymers
    rate = np.where(in_hp, p["err"] * hp_boost, p["err"])
    err = rng.random(seq.size) < rate
    indel = err & (rng.random(seq.size) < np.where(in_hp, min(0.95, p["indel_frac"] * 1.5), p["indel_frac"]))
    print(f"   {name:<15} subs {np.sum(err & ~indel):5d}  indels {indel.sum():5d}  "
          f"error rate in homopolymers {err[in_hp].mean()*100:.2f}% vs elsewhere {err[~in_hp].mean()*100:.2f}%  "
          f"(~Q{-10*np.log10(err.mean()):.0f})")

# ---------------------------------------------------------------
# 2. Sample reads, then ask: can each read be placed uniquely? does it link het SNPs? does it span the deletion?
# ---------------------------------------------------------------
def sample_reads(p):
    reads, total = [], 0
    while total < p["depth"] * L:
        if p["paired"]:
            insert = int(rng.normal(400, 60)); s = int(rng.integers(0, L - insert))
            reads.append((s, s + insert, True)); total += 300          # fragment, two 150 bp ends
        else:
            ln = max(500, p["length"]()); s = int(rng.integers(0, max(1, L - ln)))
            reads.append((s, s + ln, False)); total += ln
    return np.array([(a, b) for a, b, _ in reads])

def inside(iv, region):
    return (iv[:, 0] >= region[0]) & (iv[:, 1] <= region[1])

def phase_blocks(reads, het, paired):
    """Union-find over consecutive het SNPs linked by a read (both ends for pairs)."""
    parent = np.arange(het.size)
    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]; i = parent[i]
        return i
    for s, e in reads:
        if paired:   # only the two 150 bp ends are sequenced
            covered = np.concatenate([np.flatnonzero((het >= s) & (het < s + 150)),
                                      np.flatnonzero((het >= e - 150) & (het < e))])
        else:
            lo, hi = np.searchsorted(het, s), np.searchsorted(het, e)
            covered = np.arange(lo, hi)
        for a, b in zip(covered[:-1], covered[1:]):
            parent[find(a)] = find(b)
    roots = pd.Series([find(i) for i in range(het.size)])
    sizes = []
    for _, idx in roots.groupby(roots).groups.items():
        sizes.append(het[idx].max() - het[idx].min())
    sizes = np.sort(sizes)[::-1]
    n50 = sizes[np.searchsorted(np.cumsum(sizes), sizes.sum() / 2)]
    return len(sizes), n50

print("\n2-4. Placement, phasing and SV evidence:")
rows = []
for name, p in PLATFORMS.items():
    R = sample_reads(p)
    in_dup = inside(R, dup_a) | inside(R, dup_b)
    touch_dup = ((R[:, 1] > dup_a[0]) & (R[:, 0] < dup_a[1])) | ((R[:, 1] > dup_b[0]) & (R[:, 0] < dup_b[1]))
    nblocks, n50 = phase_blocks(R, het, p["paired"])
    spans_del = np.sum((R[:, 0] < deletion[0] - 500) & (R[:, 1] > deletion[1] + 500))
    ln = np.sort(R[:, 1] - R[:, 0])[::-1]
    n50_len = int(ln[np.searchsorted(np.cumsum(ln), ln.sum() / 2)])
    rows.append(dict(platform=name, reads=len(R), read_or_fragment_N50=n50_len,
                     dup_reads_unplaceable=f"{100*in_dup[touch_dup].mean():.0f}%",
                     phase_blocks=nblocks, phase_block_N50_kb=round(n50 / 1000, 1),
                     reads_spanning_deletion=int(spans_del)))
print(pd.DataFrame(rows).to_string(index=False))
print("""
   - Reads entirely inside one copy of a 20 kb duplication can't be placed (MAPQ 0); only reads
     longer than the duplication anchor in unique sequence.
   - Phasing: a short-read pair rarely covers two het SNPs (1 per kb), so blocks stay tiny; long reads
     chain hets into blocks of 100s of kb (read-backed phasing, WhatsHap/HiPhase).
   - SVs: a read spanning the 3 kb deletion shows it directly (as a CIGAR 'D'); short reads only give
     indirect evidence (discordant pairs, split reads, depth).""")

# ---------------------------------------------------------------
# YOUR TURN
# 1. Make the duplication 100 kb. Which platform still places reads? (Think T2T / ultra-long ONT.)
# 2. Use 10x linked reads / Hi-C style long-range pairs (insert 50 kb) for phasing: what changes?
# 3. Add a 2 kb tandem-repeat expansion: which read lengths can measure its size?
# ---------------------------------------------------------------
