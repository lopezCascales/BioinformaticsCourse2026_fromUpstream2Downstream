# 22 · Sort or Hash? Choosing Data Structures for Speed and Memory

## Learning goals

- Recognise the four operations that dominate bioinformatics code: **membership, deduplication, counting, joining**, plus interval lookup.
- Choose between a **hash** (dict/set), a **sorted array + binary search**, and a **direct array** (bincount / difference array).
- Estimate complexity (big-O) and memory *before* coding, and measure (profile) *after*.
- Know when the "slow" sort-based method is actually the right one: data on disk, already sorted, or bigger than RAM.

---

## 1. The three families

| Structure | Lookup | Build | Memory | Ordered? | Typical use |
|---|---|---|---|---|---|
| **Hash** (Python `dict`/`set`; R `%in%`/`match`/`unique`/`environment`) | O(1) average | O(n) | high (pointers + hashes) | ✘ | membership, dedup, counting, joins in RAM |
| **Sorted array** + binary search (`bisect`, `np.searchsorted`; R `findInterval`) | O(log n) | O(n log n) | low (contiguous) | ✔ | range queries, intervals, nearest feature, merge joins, streaming |
| **Direct-address array** (`np.bincount`, R `tabulate`, difference arrays) | O(1) | O(n + range) | O(range) | ✔ | k-mer counts with small k, coverage per base, histograms |

Rule of thumb: **hash for "is it there / how many"**, **sort for "what's near / in this range / in order"**, **array when keys are small integers**.

## 2. Measured examples (from the exercise; your timings will differ)

| Task | Slow | Fast | Why |
|---|---|---|---|
| 10k IDs in a list of 100k | list `in`: ~290 ms for only 300 queries | `set`: ~2 ms for all 10k | O(n) vs O(1) per query |
| Unique reads (300k) | sort + neighbours: ~140 ms | `set`: ~35 ms | hash is O(n); sorting O(n log n) |
| 11-mer counts in 1 Mb | `Counter` of substrings: ~460 ms | 2-bit encoding + `bincount`: ~30 ms | integers in an array instead of hashing strings |
| Join 200k × 1M (Python) | hand sort-merge: ~1.5 s | dict lookup: ~130 ms | sorting both sides dominates |
| Join 200k × 1M (R) | `merge()`: ~94 ms | keyed `data.table`: ~22 ms | data already sorted on the key |
| 1M variant IDs in memory | set of strings: ~85 MB | sorted `int64` array: 8 MB | Python objects are big |

Lessons:
- **Encoding** matters as much as the algorithm: `ACGT` → 2 bits, chromosome names → integers, IDs → integers or categoricals.
- **Sort-based wins when the data are already sorted** (coordinate-sorted BAM/VCF, keyed tables, `sort | join` on files bigger than RAM), or when you need order or ranges.
- The fastest code is often a **vectorised** call (`numpy`, base-R vector ops), not a cleverer loop.

## 3. Where you meet this in genomics

| Problem | Typical choice |
|---|---|
| Is this variant in ClinVar/gnomAD? | hash of normalised `chrom:pos:ref:alt` keys; or tabix (sorted + indexed) on disk |
| Duplicate marking | sort by position (samtools), then compare neighbours: data are coordinate-sorted anyway |
| k-mer counting | small k: array; large k: hash (Jellyfish), sort-and-count (KMC), or probabilistic (Bloom/count-min sketch) |
| Read → gene assignment | interval tree or sorted starts + binary search (featureCounts, bedtools) |
| Demultiplexing barcodes | hash of all 1-mismatch neighbours (chapter 26, P3) |
| Per-base coverage | difference array + cumulative sum (chapter 26, P6; mosdepth) |
| Sequence search in big databases | indexes: suffix arrays / **FM-index** (BWA, Bowtie2), **minimizers** (minimap2, Kraken2) |

**Indexes are "sort once, search many times"**: BAI/tabix (binned sorted coordinates), FAI (byte offsets), FM-index (sorted suffixes).

## 4. Measure, don't guess

| Need | Python | R |
|---|---|---|
| Time a snippet | `time.perf_counter()`, `%timeit` | `system.time()`, `bench::mark()`, `microbenchmark` |
| Where is time spent? | `cProfile`, `line_profiler`, `py-spy` | `Rprof()`, `profvis` |
| Memory | `tracemalloc`, `memory_profiler` | `object.size()`, `lobstr::obj_size()`, `bench` |
| Faster tables | `polars`, `duckdb`, `pyarrow` | `data.table`, `duckdb`, `arrow` |
| Compiled loops | `numba`, Cython | `Rcpp` |

Optimise only the bottleneck the profiler shows, and keep a test that proves the fast version gives the same answer (every exercise uses `assert`/`stopifnot` for this).

## 5. Exercises — `exercises/22_sort_vs_hash/`

`ex22_sort_vs_hash.py` / `.R` time, on genomics-shaped data:
1. Membership: list vs set vs sorted + binary search.
2. Deduplicating reads: hash vs sort.
3. k-mer counting: substring hash vs 2-bit integer encoding + array.
4. Joins: hash join vs sort-merge join (R: `merge` vs `data.table` keyed join).
5. Memory: strings in a set vs integers in an array.
6. Vectorisation: loop vs numpy/matrix for windowed GC content.

**YOUR TURN:** profile with `cProfile`/`Rprof`; switch to k = 31 and see why the array approach breaks (4³¹ bins), then use `np.unique(..., return_counts=True)`.

## Further reading

- Tommy Tang — [How to level up: from dealing with one sample to a lot of samples](https://divingintogeneticsandgenomics.com/post/real-life-bioinformatics-skill-deal-with-one-sample-to-a-lot-of-samples/)
- Tommy Tang — [Compute averages/sums on GRanges or equal length bins](https://divingintogeneticsandgenomics.com/post/compute-averages-sums-on-granges-or-equal-length-bins/)
- Marçais & Kingsford (2011) *Jellyfish: fast, lock-free k-mer counting.* Bioinformatics.
- Li & Durbin (2009) *BWA* (Burrows–Wheeler / FM-index). Bioinformatics.
- Li (2018) *Minimap2.* Bioinformatics (minimizers).
- Pedersen & Quinlan (2018) *Mosdepth.* Bioinformatics.
