# 19 · Chromatin Accessibility (ATAC-seq)

## Learning goals

- Explain ATAC-seq (Tn5 "tagmentation" of open chromatin) and what the fragment-length distribution tells you.
- Compute the ENCODE QC metrics: **TSS enrichment, FRiP, fraction of chrM reads, fragment periodicity, library complexity**.
- Apply the **Tn5 shift** and call peaks without a control (MACS2/3 settings, blacklist, IDR, consensus peaks).
- Know the downstream analyses: differential accessibility, footprinting, motif activity (chromVAR), integration with RNA, single-cell ATAC.

---

## 1. The assay

Hyperactive **Tn5 transposase** cuts and inserts sequencing adapters preferentially into **accessible** DNA (nucleosome-free regions at promoters and enhancers). The fragment between two insertions gives:

| Fragment length | Meaning |
|---|---|
| **< 100 bp (NFR)** | nucleosome-free; TF-bound open sites |
| ~180–247 bp | one nucleosome between the cuts |
| ~315–473 bp | two nucleosomes |
| a **~185 bp ladder** | a sign of a good library (nucleosome periodicity) |

**Tn5 shift:** Tn5 binds as a dimer and duplicates 9 bp, so the insertion centre is **+4 bp** on the + strand read start and **−5 bp** on the − strand read end (`alignmentSieve --ATACshift`).

## 2. QC (ENCODE ATAC-seq standards)

| Metric | Target | Notes |
|---|---|---|
| **TSS enrichment** | > 7 ideal; < 5 concerning (depends on annotation: GRCh38 RefSeq) | ratio of insertions at the TSS vs ±2 kb flanks |
| **FRiP** | > 0.2 acceptable, > 0.3 good | fraction of insertions in peaks |
| chrM reads | as low as possible (Omni-ATAC reduces it) | remove before peak calling |
| Fragment periodicity | NFR + mono + di peaks visible | flat → over/under-tagmentation |
| Library complexity | NRF > 0.9, PBC1 > 0.9, PBC2 > 3 | duplicates; Picard EstimateLibraryComplexity |
| Usable fragments | > 25–50 M (bulk) | after chrM, dup and MAPQ filters; check peak saturation by subsampling |
| Reproducibility | IDR between replicates | — |

## 3. Peak calling (no input control)

- ATAC has **no input/IgG control**: background is local (MACS's dynamic λ uses the max of genome-wide, 1 kb, 5 kb and 10 kb windows).
- MACS2/3 settings: `-f BAMPE` (use real fragments) or `--nomodel --shift -75 --extsize 150` on Tn5 insertion sites; `-q 0.01` or 0.05.
- **Remove ENCODE blacklist regions** (artefactual high signal in every sample) and chrM.
- Replicates: IDR or overlap, then a **consensus peak set** (fixed-width summits ± 250 bp, as in Corces 2018 / DiffBind) for counting.
- Alternatives: Genrich (ATAC mode), HMMRATAC (nucleosome-aware), MACS3 `hmmratac`.

## 4. Downstream

| Question | Tools |
|---|---|
| Differential accessibility | **DiffBind** (DESeq2/edgeR on consensus peaks), csaw (windows), DESeq2 directly |
| Peak annotation | ChIPseeker, HOMER `annotatePeaks.pl`, GREAT (distal regions → genes) |
| Motif enrichment | HOMER, MEME-ChIP/AME, `monaLisa`; use a **GC/width-matched background** |
| TF activity across samples/cells | **chromVAR** |
| Footprinting | TOBIAS, HINT-ATAC (Tn5 bias correction first) |
| Enhancer–gene links | ABC model, Cicero/ArchR co-accessibility, multiome peak-to-gene |
| Single-cell ATAC | **Signac**, **ArchR**, **SnapATAC2**; TF-IDF + LSI (LSI component 1 often tracks depth); gene activity scores |

## 5. Tools & alternatives

| Step | Main | Alternatives |
|---|---|---|
| Pipeline | nf-core/atacseq, ENCODE ATAC pipeline | PEPATAC |
| Alignment | Bowtie2 (`--very-sensitive -X 2000`) | BWA-MEM |
| Filtering / shift | samtools, Picard, **deepTools `alignmentSieve --ATACshift`** | — |
| QC | ATACseqQC (R), **deepTools** (`plotFingerprint`, `computeMatrix` + `plotProfile` at TSS), MultiQC | — |
| Tracks | **deepTools `bamCoverage --normalizeUsing CPM`** (BPM is CPM in deepTools 4.x; RPGC requires `--effectiveGenomeSize`) | MACS bedGraph → bigWig |
| Peaks | MACS2/3 | Genrich, HMMRATAC |
| Differential | DiffBind, csaw | DESeq2/edgeR |

## 6. Exercises — `exercises/19_atac/`

`ex19_atac.py` writes a real paired-end BAM with pysam (open promoters and enhancers with NFR fragments, a nucleosomal ladder, background, a blacklist artefact and 21 % chrM reads) and then:

1. chrM fraction and the fragment-length distribution (NFR / mono / di, periodic histogram).
2. Tn5 shift (+4 / −5) to get insertion sites.
3. **TSS enrichment** by hand (strand-aware, ±2 kb, flank-normalised).
4. MACS-like peak calling: 200 bp bins, local λ = max(genome, 1 kb, 10 kb), Poisson, BH, merge, blacklist removal. Then FRiP and recovery of true open sites.
5. The same BAM through **deepTools 4.x**: `alignmentSieve --ATACshift` → `bamCoverage --normalizeUsing CPM` → `computeMatrix reference-point` at TSSs. Its centre/flank ratio agrees with the hand-made TSS enrichment (2.9 for this deliberately noisy library).

`ex19_atac.R` compares a **good** (TSS 8.6, FRiP 0.61) and a **poor** library (TSS 2.5, FRiP 0.17) from a fragments table.

## Further reading

- Buenrostro et al. (2013) *Transposition of native chromatin for fast and sensitive epigenomic profiling* (ATAC-seq). Nat Methods.
- Corces et al. (2017) *An improved ATAC-seq protocol reduces background* (Omni-ATAC). Nat Methods.
- Yan et al. (2020) *From reads to insight: a hitchhiker's guide to ATAC-seq data analysis.* Genome Biol.
- Amemiya, Kundaje & Boyle (2019) *The ENCODE Blacklist.* Sci Rep.
- Schep et al. (2017) *chromVAR.* Nat Methods.
- Tommy Tang — [Peak Calling Controls and Blacklists in ATAC-seq](https://divingintogeneticsandgenomics.com/learn/guides/peak-calling-controls-blacklist-in-atac-seq/) (compute FRiP and TSS enrichment before looking at peak counts; MACS will happily return hundreds of thousands of "significant" peaks from a low-complexity library), [ATAC-seq vs ChIP-seq](https://divingintogeneticsandgenomics.com/learn/compare/atac-seq-vs-chip-seq/), [FRiP](https://divingintogeneticsandgenomics.com/learn/glossary/frip/) (ENCODE: ≥ 0.2, optimal ≥ 0.3 for ATAC), [Sequencing depth and saturation in ATAC-seq](https://divingintogeneticsandgenomics.com/learn/guides/sequencing-depth-saturation-in-atac-seq/), [PCA on scATAC-seq](https://divingintogeneticsandgenomics.com/post/pca-scatac/)
- ngs101 — ATAC-seq series: [Part 1 FASTQ to peaks](https://ngs101.com/how-to-analyze-atac-seq-data-for-absolute-beginners-part-1-from-fastq-to-peaks/), [Part 2 DiffBind](https://ngs101.com/how-to-analyze-atac-seq-data-for-absolute-beginners-part-2-differential-binding-analysis-using-diffbind/), [Part 4 ATAC + RNA integration](https://ngs101.com/how-to-analyze-atac-seq-data-for-absolute-beginners-part-4-atac-seq-and-rna-seq-integration/); [scATAC Part 1](https://ngs101.com/how-to-analyze-single-cell-atac-seq-data-a-complete-beginners-guide-part-1-from-fastq-to-peaks/)
