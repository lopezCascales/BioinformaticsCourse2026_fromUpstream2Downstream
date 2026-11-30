"""Chapter 22 — Sort or hash? Timing the classic choices on genomics-shaped data.
Run: python ex22_sort_vs_hash.py
Requires: numpy (pandas optional)
"""
import bisect
import time
import tracemalloc
from collections import Counter

import numpy as np

rng = np.random.default_rng(22)


def timeit(label, fn, *args, repeat=1):
    t = time.perf_counter()
    for _ in range(repeat):
        out = fn(*args)
    dt = (time.perf_counter() - t) / repeat
    print(f"  {label:<45} {dt*1000:9.1f} ms")
    return out


# ---------------------------------------------------------------
# 1. Membership: list vs set vs sorted + bisect
# ---------------------------------------------------------------
print("1. Is this variant ID in the known list? (100k known, 10k queries)")
known = [f"rs{x}" for x in rng.choice(10_000_000, 100_000, replace=False)]
queries = [f"rs{x}" for x in rng.integers(0, 10_000_000, 10_000)]
known_set, known_sorted = set(known), sorted(known)

def in_list(q): return sum(x in known for x in q[:300])             # only 300: it's slow
def in_set(q): return sum(x in known_set for x in q)
def in_sorted(q):
    n = 0
    for x in q:
        i = bisect.bisect_left(known_sorted, x)
        n += i < len(known_sorted) and known_sorted[i] == x
    return n
timeit("list   (300 queries only!)  O(n) each", in_list, queries)
a = timeit("set    hash lookup          O(1) each", in_set, queries)
b = timeit("sorted + bisect             O(log n) each", in_sorted, queries)
assert a == b

# ---------------------------------------------------------------
# 2. Deduplicate reads: set vs sort + compare neighbours vs numpy unique
# ---------------------------------------------------------------
print("\n2. Count unique read sequences (300k reads, ~30% duplicates)")
pool = ["".join(rng.choice(list("ACGT"), 50)) for _ in range(210_000)]
reads = pool + [pool[i] for i in rng.integers(0, len(pool), 90_000)]
def uniq_set(r): return len(set(r))
def uniq_sort(r):
    s = sorted(r)
    return 1 + sum(s[i] != s[i - 1] for i in range(1, len(s)))
def uniq_numpy(r): return len(np.unique(np.array(r)))
u1 = timeit("set()", uniq_set, reads)
u2 = timeit("sorted() + neighbours", uniq_sort, reads)
u3 = timeit("np.unique (sorts internally)", uniq_numpy, reads)
assert u1 == u2 == u3

# ---------------------------------------------------------------
# 3. k-mer counting: dict/Counter vs encode-to-integers + sort/bincount
# ---------------------------------------------------------------
print("\n3. Count all 11-mers in a 1 Mb sequence")
seq = "".join(rng.choice(list("ACGT"), 1_000_000))
K = 11
def kmers_counter(s): return Counter(s[i:i + K] for i in range(len(s) - K + 1))
def kmers_numpy(s):
    code = np.frombuffer(s.encode(), np.uint8)
    lut = np.zeros(256, np.int64); lut[[65, 67, 71, 84]] = [0, 1, 2, 3]
    x = lut[code]
    # rolling 2-bit encoding: each k-mer becomes one integer in [0, 4^K)
    idx = np.zeros(len(s) - K + 1, np.int64)
    for j in range(K):
        idx = idx * 4 + x[j:len(s) - K + 1 + j]
    return np.bincount(idx, minlength=4 ** K)
c1 = timeit("Counter of substrings (hash of strings)", kmers_counter, seq)
c2 = timeit("2-bit integer encoding + bincount (array)", kmers_numpy, seq)
assert max(c1.values()) == c2.max()
print(f"  most frequent 11-mer occurs {c2.max()} times; distinct observed: {np.count_nonzero(c2):,}")

# ---------------------------------------------------------------
# 4. Joins: hash join vs sort-merge join (what `join` on the CLI does)
# ---------------------------------------------------------------
print("\n4. Join 200k variants with a 1M-row annotation table on key")
ann_keys = rng.choice(5_000_000, 1_000_000, replace=False)
ann = dict(zip(ann_keys.tolist(), rng.random(1_000_000).tolist()))
var_keys = np.concatenate([rng.choice(ann_keys, 150_000), rng.integers(5_000_000, 6_000_000, 50_000)]).tolist()
def hash_join(v): return [(k, ann[k]) for k in v if k in ann]
def merge_join(v):
    a = sorted(ann.items()); b = sorted(v); out = []; i = j = 0
    while i < len(a) and j < len(b):
        if a[i][0] < b[j]: i += 1
        elif a[i][0] > b[j]: j += 1
        else: out.append((b[j], a[i][1])); j += 1
    return out
h = timeit("hash join (dict lookup)", hash_join, var_keys)
m = timeit("sort-merge join (both sides sorted)", merge_join, var_keys)
assert sorted(h) == m

# ---------------------------------------------------------------
# 5. Memory: set of strings vs numpy array of integers
# ---------------------------------------------------------------
print("\n5. Memory for 1M variant IDs")
ids = rng.integers(0, 10**9, 1_000_000)
tracemalloc.start(); s = {f"rs{x}" for x in ids.tolist()}; cur, _ = tracemalloc.get_traced_memory(); tracemalloc.stop()
print(f"  set of 'rsNNN' strings : {cur/1e6:7.1f} MB")
arr = np.sort(ids)
print(f"  sorted int64 numpy array: {arr.nbytes/1e6:7.1f} MB  (search with np.searchsorted)")

# ---------------------------------------------------------------
# 6. Vectorise: Python loop vs numpy on GC content per window
# ---------------------------------------------------------------
print("\n6. GC fraction in 1 kb windows over 1 Mb")
def gc_loop(s): return [(s[i:i+1000].count("G") + s[i:i+1000].count("C")) / 1000 for i in range(0, len(s), 1000)]
def gc_numpy(s):
    b = np.frombuffer(s.encode(), np.uint8)
    return ((b == 71) | (b == 67)).reshape(-1, 1000).mean(axis=1)
g1 = timeit("loop over windows (str.count, already C)", gc_loop, seq)
g2 = timeit("numpy reshape + mean", gc_numpy, seq)
assert np.allclose(g1, g2)

# ---------------------------------------------------------------
# YOUR TURN
# 1. Profile kmers_counter with: python -m cProfile -s cumtime ex22_sort_vs_hash.py | head -20
# 2. Make K=31: why does the bincount approach break (4^31 bins)? Switch to np.unique(idx, return_counts=True).
# 3. When is sort-merge join better than hash join? (hint: both inputs already sorted on disk,
#    or the table doesn't fit in memory — `sort | join`, coordinate-sorted BAM/VCF).
# ---------------------------------------------------------------
