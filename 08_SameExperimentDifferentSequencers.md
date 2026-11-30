# 08 · Same Experiment, Different Sequencers

## Learning goals

- Recognise platform-specific artefacts: **poly-G** (2-colour), **GC bias**, homopolymer indels (flow-based), quality-score binning, optical duplicates, **index hopping**.
- Measure cross-platform concordance correctly, **by variant context**.
- Treat a platform/instrument/run change as a **batch effect** in expression data, and as a **revalidation event** in a clinical lab.

---

## 1. Why the same library can give different data

| Factor | Platforms | Effect | What to do |
|---|---|---|---|
| **2-colour chemistry** (no signal = G) | NovaSeq 6000/X, NextSeq, iSeq | **poly-G** tails after short inserts or dead clusters | trim poly-G (fastp does it automatically) |
| 4-colour | MiSeq, HiSeq 2500 | — | — |
| **Quality-score binning** | NovaSeq (≈ 4 Q bins) | quality-based filters and BQSR behave differently | don't compare raw Q distributions across platforms |
| **Patterned flow cells** | NovaSeq, HiSeq 4000/X | more duplicates from adjacent wells; **index hopping** with free adapters | `OPTICAL_DUPLICATE_PIXEL_DISTANCE=2500`; **unique dual indexes (UDIs)** |
| **GC bias** | PCR-based library preps; some chemistries | coverage drops in GC-rich (CpG islands, first exons) and AT-rich regions | PCR-free WGS; GC correction in CNV (chapter 24) |
| **Flow-based** (Ultima) | — | homopolymer-length errors | platform-specific callers; context-stratified QC |
| **DNBSEQ (MGI)** | DNB nanoballs | fewer PCR duplicates; different adapters | adapter set in the trimmer |
| **Long reads** | PacBio HiFi, ONT | indels in homopolymers; different length distribution | chapter 07 |

## 2. Concordance done right

- Compare against **truth** (GIAB) where possible, not only platform vs platform.
- Stratify by **variant type** (SNV, indel) and **context** (homopolymer, tandem repeats, low mappability, high GC). In the exercise, SNV Jaccard is 0.98 between platforms but **0.60 for homopolymer indels**.
- Use haplotype-aware comparison (hap.py, RTG vcfeval) so different representations of the same variant still match.

## 3. Expression data across platforms (or runs, kits, sites)

- High correlation between the same sample on two platforms (Spearman ~0.94 in the exercise) **does not** mean there is no batch effect: gene-specific shifts (length, GC, mappability) remain.
- If platforms are **balanced** across conditions → model `~ platform + condition` (chapter 02, 12).
- If platform is **confounded** with condition → no analysis can separate them.
- Re-quantify everything with the same pipeline and annotation, never merge count tables from different pipelines.

## 4. Clinical lab perspective

Changing instrument, chemistry, kit or software version is a change that requires **verification/revalidation** (ISO 15189). Typical checks: GIAB reference materials, a set of previously characterised patient samples, sensitivity per variant class, coverage of clinically relevant regions, and CNV calling with the new reference panel (ExomeDepth references must come from the same platform and kit, chapter 24).

## 5. Tools & alternatives

| Need | Tools |
|---|---|
| Poly-G / adapter trimming | fastp (`--trim_poly_g`), Cutadapt (`--nextseq-trim`), BBDuk |
| Duplicates (optical/PCR) | Picard MarkDuplicates, `samtools markdup -d 2500` |
| GC bias | Picard `CollectGcBiasMetrics`, deepTools `computeGCBias`, mosdepth + GC bins |
| Concordance | hap.py, RTG vcfeval, `bcftools isec`, GIAB stratification BEDs |
| Index hopping | UDIs, `bcl-convert` reports, `undetermined` read inspection |
| Cross-platform expression | DESeq2/limma with platform covariate; ComBat-seq for visualisation |

## 6. Exercises — `exercises/08_sequencers/`

`ex08_sequencers.py` / `.R`:

1. Simulate 2-colour reads from short inserts → poly-G tails → trim them.
2. Coverage by GC bin for three platform bias models.
3. Variant concordance between two platforms **by context** (SNV / indel / homopolymer indel).
4. RNA-seq of the same 8 samples on two platforms: PC1 = platform, despite high per-sample correlation. Modelling `~ platform + condition` recovers the DE genes.

## Further reading

- Chen et al. (2018) *fastp: an ultra-fast all-in-one FASTQ preprocessor* (poly-G trimming). Bioinformatics.
- Costello et al. (2018) *Characterization and remediation of sample index swaps by non-redundant dual indexing.* BMC Genomics.
- Benjamini & Speed (2012) *Summarizing and correcting the GC content bias in high-throughput sequencing.* NAR.
- Krusche et al. (2019) *Best practices for benchmarking germline small-variant calls.* Nat Biotechnol.
- Tommy Tang — [Batch Effect: To Correct or Not for Bulk RNA-seq Data](https://divingintogeneticsandgenomics.com/post/batch-effect-correct-or-not-bulk-rnaseq/), and his note that concatenating count matrices from different pipelines/genome versions mixes biology with pipeline artefacts ([Count matrix glossary](https://divingintogeneticsandgenomics.com/learn/glossary/count-matrix/))
- ngs101 — [NGS Data Formats Explained](https://ngs101.com/the-complete-guide-to-ngs-data-types-and-formats-from-raw-reads-to-analysis-ready-files/)
