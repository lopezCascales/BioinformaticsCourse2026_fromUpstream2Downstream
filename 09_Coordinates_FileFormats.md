# 09 · Genomic Coordinates (0-based vs 1-based) and File Formats

## Learning goals

- Know which convention each file format, browser and library uses — and convert without off-by-one errors.
- Compute where a read ends on the reference from its **CIGAR**.
- Build **strand-aware** features (TSS, promoters) and intersect intervals efficiently.
- Normalise indels in VCF (**left-align + trim**) so the same variant always looks the same.
- Avoid the `chr1` vs `1` and **hg19 vs hg38** traps.

---

## 1. Two conventions

```
bases:         A   C   G   T   A
0-based:       0   1   2   3   4         half-open [start, end)   "CGT" = [1, 4)
1-based:       1   2   3   4   5         closed    [start, end]   "CGT" = [2, 4]
```

| | 0-based half-open | 1-based closed |
|---|---|---|
| Length | `end − start` | `end − start + 1` |
| A single base at position *p* (1-based) | `[p−1, p)` | `[p, p]` |
| Insertion point between bases | `[p, p)` (empty) is representable | not representable without an anchor base |
| Adjacent intervals | `[10,20)` and `[20,30)` **don't** overlap | `[10,20]` and `[20,30]` **do** overlap (share base 20) |
| Overlap test | `a.start < b.end and b.start < a.end` | `a.start <= b.end and b.start <= a.end` |

Conversion: **0-based start = 1-based start − 1; the end stays the same.**

## 2. Who uses what

| 0-based (half-open) | 1-based (closed) |
|---|---|
| BED, bedGraph, narrowPeak | GFF3, GTF |
| BAM (binary, internally), BigWig internals | SAM `POS`, VCF `POS` |
| UCSC tables / database dumps | UCSC & Ensembl **browser display**, IGV display |
| `pysam` (`reference_start`), `pybedtools`, `pyranges`, `bedtools` | `GenomicRanges` / `IRanges` (R), `rtracklayer` (converts BED on import) |
| `pyBigWig` | Samtools region strings `chr1:100-200` |

> Tommy Tang calls the off-by-one error "the most common mistake in bioinformatics". Every time a file crosses a tool boundary, ask: *which convention does this side use?*

## 3. CIGAR: where does a read end?

`POS` (1-based in SAM) is the leftmost **aligned** reference base. The CIGAR tells you how query and reference advance:

| Op | Meaning | Consumes query | Consumes reference |
|---|---|---|---|
| `M` `=` `X` | (mis)match | ✔ | ✔ |
| `I` | insertion | ✔ | ✘ |
| `D` | deletion | ✘ | ✔ |
| `N` | skipped region (intron in RNA-seq) | ✘ | ✔ |
| `S` | soft clip (bases kept in SEQ) | ✔ | ✘ |
| `H` | hard clip (bases removed) | ✘ | ✘ |

Reference span = sum of `M/=/X/D/N`. Example: `POS=100, CIGAR=5S20M2I10M3D15M` → span 20+10+3+15 = 48 → last base 147 (1-based). Soft-clipped bases **don't** shift `POS`; that's why split reads point to structural-variant breakpoints.

## 4. Strand matters

- For a **+ strand** gene, the TSS is `start`; for a **− strand** gene, the TSS is `end`.
- "Upstream" means lower coordinates on +, higher coordinates on −.
- A promoter of −2000/+500 around the TSS is *not* symmetric and flips with strand.
- Clip at 0 and at the chromosome length.

## 5. Indels in VCF: anchor base and normalisation

VCF represents an indel with the **base before it** (the anchor) so that `REF` and `ALT` are never empty:

```
ref:  ...G A A A T...      deleting one A
VCF:  POS=10 REF=GA ALT=G   (anchor G at 10)
```

In a repeat, the same deletion can be written in several places (delete the 1st, 2nd or 3rd A). **Normalisation** = trim shared bases + **left-align** to the leftmost equivalent position. Without it, the same variant from two callers (or vs. ClinVar/gnomAD) fails to match.

Tools: `bcftools norm -f ref.fa -m -any` (also splits multi-allelic), `vt normalize`, GATK `LeftAlignAndTrimVariants`.

## 6. Names and builds

- `chr1` (UCSC, GENCODE) vs `1` (Ensembl, 1000 Genomes); `chrM` vs `MT`. Mixing them gives **empty** intersections, not errors.
- **hg19/GRCh37 ≠ hg38/GRCh38.** Coordinates differ; some genes moved, some regions were fixed. Never intersect across builds.
- Convert with **liftOver** (UCSC), **CrossMap**, Picard `LiftoverVcf` or `rtracklayer::liftOver` — and check how many records failed to lift.
- Check the build of a BAM in its header (`@SQ` lengths: chr1 is 249,250,621 in hg19 and 248,956,422 in hg38).

## 7. Formats at a glance

| Format | Content | Coordinates | Index / companion |
|---|---|---|---|
| FASTA | sequences | — | `.fai` (`samtools faidx`) |
| FASTQ | reads + qualities | — | — |
| SAM / BAM / CRAM | alignments | SAM 1-based | `.bai` / `.csi` / `.crai`; CRAM needs the reference |
| VCF / BCF | variants | 1-based | `.tbi` / `.csi` (bgzip + tabix) |
| BED (3–12 cols) | intervals | 0-based | tabix |
| narrowPeak / broadPeak | peaks (BED6+4 / BED6+3) | 0-based | — |
| GFF3 / GTF | annotation | 1-based | tabix |
| bedGraph / BigWig | signal tracks | 0-based | BigWig is indexed |
| bedpe | pairs of intervals (Hi-C, SVs) | 0-based | — |
| MAF (mutation) | somatic mutations | 1-based | — |

`bgzip` (block gzip) — not plain `gzip` — is required for random access with `tabix`.

## 8. Tools & alternatives

| Task | CLI | Python | R |
|---|---|---|---|
| Interval ops (intersect, merge, closest) | **bedtools**, `bedops` | `pybedtools`, `pyranges`, `bioframe` | `GenomicRanges`, `plyranges` |
| Region queries on indexed files | `tabix`, `samtools view chr:a-b` | `pysam` | `Rsamtools`, `VariantAnnotation` |
| VCF normalise / split | `bcftools norm`, `vt` | `pysam.VariantFile`, `cyvcf2` | `VariantAnnotation` |
| Liftover | `liftOver`, `CrossMap` | `pyliftover` | `rtracklayer::liftOver` |
| Rename chromosomes | `bcftools annotate --rename-chrs`, `sed` | pandas | `GenomeInfoDb::seqlevelsStyle()` |

## 9. Exercises — `exercises/09_coordinates/`

1. A read at SAM `POS=100` written with `pysam`: what is `reference_start`? Convert BED ↔ GFF ↔ samtools region strings.
2. Parse CIGARs and compute reference end; compare with `pysam.AlignedSegment.reference_end`.
3. Strand-aware TSS and promoters (−2000/+500), clipped at 0.
4. Overlap genes × peaks: brute force vs a **sorted sweep**, with the `[10,20)` / `[20,30)` edge case.
5. Left-align and trim indels in a repeat; check that three different VCF records collapse to one.
6. Harmonise `chr1` / `1` / `MT` and detect the genome build from chromosome lengths.

## Further reading

- Tommy Tang — [The Most Common Mistake In Bioinformatics, one-off error](https://divingintogeneticsandgenomics.com/post/most-common-mistake-for-bioinformatics/)
- Tommy Tang — [You need to master it if you deal with genomics data (genomic intervals)](https://divingintogeneticsandgenomics.com/post/genomic-interval/)
- Tommy Tang — [How to create a GenomicRanges object using canonical transcripts](https://divingintogeneticsandgenomics.com/post/canonical-tx/)
- Tan, Abecasis & Kang (2015) *Unified representation of genetic variants* (vt normalize). Bioinformatics.
- SAM/BAM and VCF specifications — <https://samtools.github.io/hts-specs/>
- UCSC FAQ: "Coordinate counting systems".
