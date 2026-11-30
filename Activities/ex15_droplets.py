"""Chapter 15 — What happens inside Cell Ranger / STARsolo / alevin-fry, on simulated droplet reads:
barcode whitelist correction, UMI collapsing, cells vs empty droplets (knee), saturation, doublet rate.
Run: python ex15_droplets.py
Requires: numpy, pandas
"""
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

rng = np.random.default_rng(15)
BASES = np.array(list("ACGT"))
rand_seq = lambda n: "".join(rng.choice(BASES, n))

# ---------------------------------------------------------------
# 0. Simulate: whitelist, 500 real cells, 5000 empty droplets with ambient RNA, reads with errors
# ---------------------------------------------------------------
whitelist = list({rand_seq(16) for _ in range(20000)})
cells = whitelist[:300]
empties = whitelist[300:5300]
n_genes = 300
reads = []                                          # (barcode, umi, gene)
for bc in cells:
    n_mol = int(rng.lognormal(6.8, 0.5))            # ~900 molecules per cell
    for _ in range(n_mol):
        umi, gene = rand_seq(12), int(rng.integers(n_genes))
        for _ in range(rng.poisson(3) + 1):         # PCR copies -> reads
            reads.append((bc, umi, gene))
for bc in empties:
    for _ in range(rng.poisson(15)):                # ambient molecules
        umi, gene = rand_seq(12), int(rng.integers(n_genes))
        for _ in range(rng.poisson(3) + 1):
            reads.append((bc, umi, gene))

def mutate(s, rate):
    s = list(s)
    for i in range(len(s)):
        if rng.random() < rate:
            s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)

reads = [(mutate(b, 0.005), mutate(u, 0.003), g) for b, u, g in reads]   # sequencing errors
print(f"Simulated {len(reads):,} reads, {len(cells)} real cells, {len(empties)} empty droplets\n")

# ---------------------------------------------------------------
# 1. Barcode correction: exact match, else unique 1-mismatch neighbour in the whitelist
# ---------------------------------------------------------------
wl = set(whitelist)
neigh = defaultdict(set)
for bc in whitelist:
    for i in range(16):
        for b in "ACGTN":
            if b != bc[i]:
                neigh[bc[:i] + b + bc[i + 1:]].add(bc)

def correct(bc):
    if bc in wl:
        return bc, "exact"
    hits = neigh.get(bc, set())
    if len(hits) == 1:
        return next(iter(hits)), "corrected"
    return None, "ambiguous" if hits else "invalid"

status = Counter(); fixed = []
for b, u, g in reads:
    cb, st = correct(b); status[st] += 1
    if cb:
        fixed.append((cb, u, g))
print("1. Barcode status:", {k: f"{100*v/len(reads):.2f}%" for k, v in status.items()})

# ---------------------------------------------------------------
# 2. UMI collapsing per (cell, gene): count unique UMIs; then merge 1-mismatch UMIs (directional-ish)
# ---------------------------------------------------------------
by_cg = defaultdict(Counter)
for cb, u, g in fixed:
    by_cg[(cb, g)][u] += 1

def collapse_directional(umi_counts):
    """umi_tools 'directional': a UMI absorbs 1-mismatch neighbours with count <= (2*count - 1)."""
    umis = sorted(umi_counts, key=umi_counts.get, reverse=True)
    absorbed, groups = set(), 0
    for u in umis:
        if u in absorbed:
            continue
        groups += 1; absorbed.add(u)
        for v in umis:
            if v not in absorbed and umi_counts[v] <= 2 * umi_counts[u] - 1 and sum(a != b for a, b in zip(u, v)) == 1:
                absorbed.add(v)
    return groups

raw_umis = sum(len(c) for c in by_cg.values())
dir_umis = sum(collapse_directional(c) for c in by_cg.values())
print(f"2. Molecules: unique UMIs {raw_umis:,} -> after 1-mismatch directional collapse {dir_umis:,} "
      f"(reads/molecule {len(fixed)/dir_umis:.2f})")

# ---------------------------------------------------------------
# 3. Cells vs empty droplets: knee on the barcode-rank curve
# ---------------------------------------------------------------
umis_per_bc = Counter()
for (cb, g), c in by_cg.items():
    umis_per_bc[cb] += collapse_directional(c)
rank = pd.Series(umis_per_bc).sort_values(ascending=False)
log_r, log_u = np.log10(np.arange(1, len(rank) + 1)), np.log10(rank.to_numpy())
slope = np.gradient(log_u, log_r)
knee = int(np.argmin(slope[10:2000])) + 10                      # steepest drop
called = set(rank.index[:knee])
tp = len(called & set(cells))
print(f"3. Knee at rank {knee}: last cell has {rank.iloc[knee-1]:.0f} UMIs, first empty {rank.iloc[knee]:.0f}; called {len(called)} cells, "
      f"{tp} true cells recovered, {len(called) - tp} empties called as cells")
print("   (EmptyDrops tests each low-UMI barcode against the ambient profile instead of a single cut-off)")
ambient = Counter()
for (cb, g), c in by_cg.items():
    if cb not in called:
        ambient[g] += len(c)

# ---------------------------------------------------------------
# 4. Sequencing saturation = 1 - unique molecules / reads (in called cells)
# ---------------------------------------------------------------
reads_in_cells = sum(1 for cb, _, _ in fixed if cb in called)
mol_in_cells = sum(collapse_directional(c) for (cb, g), c in by_cg.items() if cb in called)
print(f"4. Sequencing saturation: {100*(1 - mol_in_cells/reads_in_cells):.1f}%  "
      "(more reads would mostly re-sequence the same molecules)")

# ---------------------------------------------------------------
# 5. Doublets: Poisson loading of droplets
# ---------------------------------------------------------------
def doublet_rate(cells_loaded, droplets=80000, capture=0.6):
    lam = cells_loaded / droplets
    p1 = lam * np.exp(-lam); pge2 = 1 - np.exp(-lam) - p1
    return pge2 / (p1 + pge2), cells_loaded * capture
print("5. Expected multiplet rate among non-empty droplets (Poisson):")
for n in (2000, 10000, 20000):
    r, rec = doublet_rate(n)
    print(f"   load {n:>6} cells -> ~{rec:,.0f} recovered, multiplets {100*r:.1f}%  (10x rule of thumb ~0.8% per 1,000 cells)")

# ---------------------------------------------------------------
# YOUR TURN
# 1. Increase the barcode error rate to 2%: what fraction becomes 'invalid'? Why does 16 bp + 1 mismatch work?
# 2. Replace the knee with a simple EmptyDrops idea: for barcodes with 100-500 UMIs, compare their gene
#    profile to `ambient` with a chi-square / multinomial likelihood.
# 3. Halve the reads (subsample `reads`): how do saturation and UMIs per cell change?
# ---------------------------------------------------------------
