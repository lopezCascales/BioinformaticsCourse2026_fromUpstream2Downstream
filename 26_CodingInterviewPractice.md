# 26 · Practising the 40-Minute Coding Exercise

> The interviewers said the goal is to understand **how you solve problems**, not whether you know particular functions or libraries. So the skill to train is a visible, structured method, said out loud.

## 1. The method (say each step out loud)

| Minutes | Step | What you say / do |
|---|---|---|
| 0–5 | **Clarify** | Restate the problem. Ask: input format? 0- or 1-based? Can there be duplicates, empty input, multiple chromosomes, overlapping intervals? Expected output format? Size of real data? |
| 5–8 | **Examples** | Write 2–3 tiny inputs **with expected outputs** by hand, including an edge case. These become your tests. |
| 8–12 | **Plan** | Describe the approach in words or pseudocode. Mention the naive version and its complexity, then the better one. Choose simple data structures (dict/hash, sorted list, array). |
| 12–30 | **Code** | Small functions with clear names. Pure logic separate from I/O. Narrate the decisions ("I'll treat missing positions as zero depth"). |
| 30–36 | **Test** | Run the hand examples. Fix out loud. Add the edge case you mentioned earlier. |
| 36–40 | **Wrap up** | Complexity (time/memory), what you'd do for real data (streaming, indexing, existing tools like bedtools/bcftools), what you'd test next, and what you assumed. |

**Habits that score points**

- Ask about coordinates and naming (`chr7` vs `7`) **before** coding. It shows domain experience.
- Validate the input and say what you'd do with bad records: skip and count, warn, or fail.
- Prefer clear code over clever code. Name variables in domain terms (`pos1`, `start0`).
- If you get stuck, simplify: solve one chromosome / one sample / no edge cases first, then extend.
- Mention the production tool you'd use (bedtools, bcftools, samtools, pysam), and still show you can write the logic.
- It's fine to use the language you're fastest in (they said so). Have your editor and a terminal ready, with Python **and** R working offline.

**Before the day:** a laptop with Python 3 + pandas and R ready, the standard-library docs offline, and a blank project folder. Practise with a 40-minute timer and talk out loud, even alone.

## 2. Six practice problems

Solutions with tests: `exercises/26_coding/pN_*.py` and `pN_*.R`. **Try each with a timer before opening the solution.**

### P1 · Longest ORF in six frames (≈ 25 min)
Given a DNA sequence, find the longest ORF (ATG…stop) on either strand. Report strand, frame, forward-strand 1-based coordinates and the protein.
*Clarify:* ORFs without a stop codon? Nested ATGs? Minimum length? Ns?
*Key idea:* reverse-complement, scan 3 frames per strand, codon table as a dict. O(n).

### P2 · PASS variants per panel gene (≈ 30 min)
Given a panel BED (0-based) and a VCF (1-based), count PASS variants per gene (genes with zero must appear) and list variants outside the panel.
*Traps:* `7` vs `chr7`, a variant on the **last base** of a BED interval, multi-allelic sites, non-PASS, header-only VCF.
*Key idea:* convert `POS` to 0-based (`pos − 1`) and test `start ≤ p0 < end`. Per chromosome, sorted starts + binary search: O(log n) per variant.

### P3 · Demultiplexing with one mismatch (≈ 30 min)
Validate a sample sheet (duplicate indexes; pairs at Hamming distance ≤ 2), then assign read indexes to samples allowing one mismatch. Ambiguous reads → undetermined.
*Key idea:* precompute all 1-mismatch neighbours of each index into a dict. The lookup becomes O(1) per read instead of O(samples). Remove neighbours shared by two samples.

### P4 · Exonic length per gene from a GTF (≈ 25 min)
Merge overlapping exons across all transcripts of each gene and report the total exonic length.
*Traps:* GTF is 1-based closed, so book-ended exons `[10,20]` and `[21,30]` are contiguous; exon records repeat across transcripts; comment lines.
*Key idea:* sort by start, then merge if `start ≤ last_end + 1`. O(n log n).

### P5 · Reconcile LIMS vs sample sheet vs sex check (≈ 30 min)
Find samples missing on either side, duplicated IDs, index mismatches, and declared vs inferred sex mismatches (a possible sample swap).
*Key idea:* normalise IDs first (`strip`, `upper`), then use set differences and joins. **Report, don't silently fix.**

### P6 · Depth from reads with a difference array (≈ 25 min)
Given read intervals, compute per-base depth, mean depth, % ≥ 10× and the longest zero-coverage stretch.
*Key idea:* `diff[start] += 1; diff[end] −= 1; depth = cumsum(diff)`, which is O(reads + L) instead of O(reads × read length). The script times both.

## 3. Questions you may get afterwards

- "How would this scale to 30× WGS / 1,000 samples?" → stream instead of loading, index (tabix/BAI), parallelise per chromosome/sample, use a workflow manager (chapter 25).
- "How do you know it's correct?" → hand-made tests, edge cases, compare with bedtools/bcftools on the same input, GIAB for callers.
- "What would you do with a malformed line?" → log with the line number, count, and decide fail vs skip according to the lab SOP.
- "Why this data structure?" → hash for membership/lookup, sorted arrays + binary search for intervals, difference array for coverage (chapter 22).

## 4. Also prepare (from the interview email)

- **10 slides / 15 minutes** on one project, from a **bioinformatics angle**: your individual contribution, main challenges and how you solved them, key conclusions. A structure that works: problem → data → your pipeline (one diagram) → 2–3 challenges with your solution → results → what you'd do differently → impact.
- Bring your own laptop with the presentation **and** the coding environment, plus an HDMI/USB-C adapter.

## Further reading

- Tommy Tang — [The Most Common Stupid Mistakes In Bioinformatics](https://divingintogeneticsandgenomics.com/post/stupid-mistakes-for-bioinformatics/)
- Tommy Tang — [Hidden skills beyond programming for computational biology](https://divingintogeneticsandgenomics.com/post/hidden-skills-beyond-programming-for-computational-biology/)
- Tommy Tang — [Six tips to build a strong Bioinformatics CV](https://divingintogeneticsandgenomics.com/post/six-tips-to-build-a-strong-bioinformatics-cv/)
- Rosalind problems (<https://rosalind.info>): good timed practice, especially *REVC, PROT, ORF, HAMM, SUBS*.
