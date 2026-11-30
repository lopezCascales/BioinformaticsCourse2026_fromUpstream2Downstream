"""Problem 6 (≈25 min) — Per-base depth from read alignments with a difference array.
Input: reads as (start, end) 0-based half-open on a 1-chromosome reference of length L.
Naive: for each read, +1 to every base -> O(reads x read_length).
Better: diff[start] += 1, diff[end] -= 1, then cumulative sum -> O(reads + L).
Then: mean depth, % bases >= 10x, and the longest stretch with zero coverage.
Run: python p6_coverage_sweep.py
"""
import time

import numpy as np


def depth_naive(reads, L):
    d = [0] * L
    for s, e in reads:
        for i in range(s, e):
            d[i] += 1
    return d


def depth_diff(reads, L):
    diff = np.zeros(L + 1, dtype=np.int64)
    r = np.asarray(reads)
    np.add.at(diff, r[:, 0], 1)        # add.at handles repeated indices correctly
    np.add.at(diff, r[:, 1], -1)
    return np.cumsum(diff[:-1])


def longest_zero_run(d):
    best = (0, None)
    run_start = None
    for i, x in enumerate(list(d) + [1]):
        if x == 0 and run_start is None:
            run_start = i
        elif x != 0 and run_start is not None:
            if i - run_start > best[0]:
                best = (i - run_start, (run_start, i))
            run_start = None
    return best


# ---------------------------------------------------------------- tests
toy = [(0, 3), (2, 5), (2, 3), (7, 8)]
assert list(depth_diff(toy, 10)) == [1, 1, 3, 1, 1, 0, 0, 1, 0, 0] == depth_naive(toy, 10)
assert longest_zero_run([1, 0, 0, 1, 0]) == (2, (1, 3))
assert longest_zero_run([0, 0, 0]) == (3, (0, 3))
assert longest_zero_run([2, 2]) == (0, None)

rng = np.random.default_rng(26)
L, N = 1_000_000, 200_000
starts = rng.integers(0, L - 150, N)
starts = starts[(starts < 400_000) | (starts > 402_000)]             # a coverage hole
reads = np.column_stack([starts, starts + 150])
t = time.perf_counter(); d = depth_diff(reads, L); t_fast = time.perf_counter() - t
t = time.perf_counter(); depth_naive(reads[:20000], L); t_slow = time.perf_counter() - t
print(f"difference array, {len(reads):,} reads: {t_fast*1000:.0f} ms | naive, 20,000 reads: {t_slow*1000:.0f} ms")
print(f"mean depth {d.mean():.1f}x, % bases >= 10x {100*np.mean(d >= 10):.1f}%")
print("longest zero-coverage stretch (length, [start, end)):", longest_zero_run(d))
print("all tests passed")
# Talking points: memory O(L) per chromosome (use int32, or process chromosome by chromosome);
# this is what samtools depth / mosdepth do conceptually; spliced reads need CIGAR blocks (chapter 09).
