# 20 · Genomic binding: ChIP-seq, CUT&RUN and CUT&Tag

> **Goal:** understand how protein–DNA binding is measured, why the **input control** matters, how to judge a
> ChIP library (strand cross-correlation, fingerprint, FRiP), how peak callers work, and what to do with peaks
> (motifs, annotation, differential binding).
> **Exercises:** `exercises/20_binding/ex20_chipseq.py` (pysam + deepTools) and `ex20_chipseq.R` (base R).

---

## 1. The assays in one table

| Assay | How DNA is obtained | Background | Control | Typical depth (human) |
|---|---|---|---|---|
| **ChIP-seq** | Crosslink → sonicate → antibody pull-down | High (non-specific DNA) | **Input** (sonicated chromatin, no IP) — essential | 20–40 M reads (TF), more for broad marks |
| **ChIP-exo / ChIP-nexus** | ChIP + exonuclease trims to the crosslink | High | Input | Similar; near-bp resolution |
| **CUT&RUN** | Antibody + pA/pAG-MNase cuts *in situ* around the target | Very low | IgG (often nearly empty) or none; spike-in *E. coli* DNA | 3–8 M reads |
| **CUT&Tag** | Antibody + pA-Tn5 tagments *in situ* | Very low | IgG; spike-in | 2–5 M reads |
| **ATAC-seq** (ch. 19) | Tn5 into open chromatin, no antibody | — | — | — |

Key consequence: ChIP peak calling is a **signal vs control** problem; CUT&RUN/Tag is closer to a **signal vs
almost nothing** problem, so callers like SEACR (thresholding against IgG) or MACS with `--nomodel` work well.
Because pA-Tn5 still prefers accessible DNA, CUT&Tag of a weak target can look like ATAC — always check that
the peaks are not just the open-chromatin set.

**Types of signal**

- **Point-source / narrow** (TFs, CTCF, H3K4me3): peaks of a few hundred bp → `macs3 callpeak` (narrowPeak).
- **Broad** (H3K27me3, H3K36me3, H3K9me3): domains of 5–500 kb → `macs3 callpeak --broad`, SICER2, epic2,
  or simply count reads in large bins and test differentially.
- **Mixed** (Pol II, H3K27ac).

---

## 2. From reads to fragments: why single-end ChIP has a "shift"

In single-end ChIP you only read the **5′ end** of each fragment. For a protein bound at position *c*,
`+` strand reads pile up ~d/2 bp **upstream** and `−` strand reads ~d/2 bp **downstream** (d = fragment length).
Two strand-specific peaks separated by ≈ d is the fingerprint of real binding.

```
            + reads  ▲▲▲▲▲            
   ─────────────────────────●───────────────────────   (● = binding site)
                                     ▼▼▼▼▼  − reads
            |<------ d (≈ fragment length) ------>|
```

- Callers estimate *d*, then **shift** each read by d/2 towards the 3′ direction (or **extend** it to length
  d) so the pile-up is centred on the site. MACS calls this the *model* step; `--nomodel --extsize 200` skips it.
- Paired-end data gives the fragment directly (`-f BAMPE`) — no model needed.
- deepTools: `bamCoverage --extendReads 200` (SE) or `--extendReads` with no number (PE).

### Strand cross-correlation (phantompeakqualtools / ENCODE)

Correlate `+` strand coverage with `−` strand coverage shifted by *k* bp, for k = 0…500:

- maximum at **k = fragment length** → real enrichment;
- a second, "**phantom**" peak at **k = read length**, caused by mappability (unique stretches give reads on both
  strands at the same offset);
- **NSC** = max correlation / minimum correlation (ENCODE: > 1.05);
- **RSC** = (fragment peak − min) / (phantom peak − min) (ENCODE: > 0.8; < 0.5 = failed).

In the exercise the simulated genome is perfectly mappable, so the phantom peak barely exists and NSC/RSC are
inflated. The fragment-length estimate (200 bp) is the point.

---

## 3. Quality control specific to ChIP

| Metric | What it measures | Rule of thumb (ENCODE) | Tool |
|---|---|---|---|
| Uniquely mapped reads | Usable depth | TF ≥ 20 M, broad marks ≥ 45 M | samtools, Picard |
| NRF, PBC1, PBC2 | Library complexity (duplicates) | NRF > 0.8, PBC1 > 0.8, PBC2 > 3 | ENCODE scripts, `picard EstimateLibraryComplexity` |
| NSC / RSC | Strand cross-correlation | > 1.05 / > 0.8 | phantompeakqualtools, `ChIPQC` |
| Fingerprint | How unevenly reads are distributed | ChIP curve bends away from input; higher JS distance | `deepTools plotFingerprint` |
| **FRiP** | Fraction of reads in peaks | TF ≥ 1 %; good TFs 5–30 %; H3K4me3 often > 30 % | featureCounts, deepTools, ChIPQC |
| IDR / replicate overlap | Reproducibility | Rescue / self-consistency ratio < 2 | `idr` |
| Blacklist fraction | Artefact regions | Remove before anything | ENCODE blacklist v2 (Amemiya 2019) |

**plotFingerprint** (exercise section 2): sort bins by coverage and plot the cumulative fraction of reads.
An input sample lies near the diagonal (uniform); a good ChIP has most bins nearly empty and a few bins holding
many reads → curve hugs the bottom and rises steeply at the right. deepTools 4.x reports AUC, X-intercept,
elbow point and the **Jensen–Shannon distance** to a reference (use the input with `--JSDsample`).

```bash
# deepTools 4.x — note: --ignoreDuplicates no longer exists, use --samFlagExclude 1024 after marking duplicates
plotFingerprint -b chip.bam input.bam --labels ChIP Input --extendReads 200 \
    --JSDsample input.bam --outQualityMetrics fp.tsv -plot fp.png -p 4
bamCoverage -b chip.bam -o chip.cpm.bw --normalizeUsing CPM --extendReads 200 --samFlagExclude 1024
bamCompare -b1 chip.bam -b2 input.bam -o chip_vs_input.log2.bw --operation log2 --scaleFactorsMethod readCount
computeMatrix reference-point -S chip.cpm.bw -R tss.bed -a 3000 -b 3000 -o m.gz && plotHeatmap -m m.gz -o hm.png
```

---

## 4. Peak calling: what MACS actually does

1. Estimate *d* (model) and shift/extend reads.
2. Slide a window of width ≈ 2d along the genome; count ChIP fragments.
3. For each window compute the **local background λ** from the control:
   `λ_local = max(λ_BG, λ_1k, λ_5k, λ_10k)` — genome-wide background and control density in 1, 5 and 10 kb
   windows (the 1 kb one is ChIP-based if no control). Taking the **maximum** makes the test conservative where
   the control is locally high — copy-number gains, open chromatin, satellite repeats, sonication bias.
4. P-value = Poisson upper tail `P(X ≥ count | λ_local)`; then BH q-value (`-q 0.01` or `0.05`).
5. Merge adjacent significant windows; report the **summit** (highest pile-up).

The exercise reproduces this with an **amplified region** present in both ChIP and input:

```
no input  : 378 peaks, peaks without a true site 45, peaks in amplified region 27 (true sites there: 14)
with input: 370 peaks, peaks without a true site 34, peaks in amplified region 17 (true sites there: 14)
```

Without the input, a 3× copy-number gain looks like binding. **The input is the copy-number and bias model of
the genome you sequenced** — it must come from the same cells, same sonication, ideally same sequencing depth.
A shallow input makes λ noisy; MACS's `max(...)` partly protects against that.

### Choosing a caller

| Situation | Tool |
|---|---|
| TF / narrow histone, with input | **MACS3** `callpeak -t chip -c input -f BAM(PE) -g hs -q 0.01` |
| Broad marks | MACS3 `--broad`, **SICER2**, **epic2**, or bin-based differential testing |
| CUT&RUN / CUT&Tag | **SEACR** (stringent/relaxed vs IgG), MACS3 `--nomodel`, GoPeaks; pipeline: **nf-core/cutandrun** |
| HOMER ecosystem | `findPeaks -style factor / histone` |
| Replicates | Call per replicate with relaxed threshold → **IDR** (TFs) or overlap/majority rule (histones) |
| Differential binding | **DiffBind** (DESeq2/edgeR on consensus peak counts), **csaw** (windows, no peak calling), MAnorm2 |

---

## 5. After peaks: what the interviewers expect you to know

### Motifs — use the summit

Take **summit ± 50–100 bp** and run de novo + known motif enrichment (**HOMER `findMotifsGenome.pl`**,
**MEME-ChIP / STREME**, **Centrimo** for central enrichment). The background must match the GC content of the
foreground. The exercise shows why summits matter:

```
Motif within 50 bp of peak centre: 40%   vs background 3.1%
Motif within 50 bp of summit:      89%   vs background 3.1%
```

A merged peak's geometric centre can be far from the binding site; the summit is not.
If the expected motif is *absent* from the top peaks, suspect the antibody, or that the factor binds indirectly
(tethered through another TF whose motif is enriched instead).

### Annotation

- Distance to nearest TSS, promoter/intron/intergenic split: **ChIPseeker `annotatePeak`**, HOMER `annotatePeaks.pl`.
- Distal peaks → genes: **GREAT** (regulatory domains), nearest gene is only a first approximation.
- Integrating with RNA-seq (which bound genes change expression?): **BETA** — see Tommy Tang's revival for
  Python 3 below — or a simple test of DE enrichment among genes with a peak within ±10 kb (ORA, chapter 13,
  with *all expressed genes* as background).

### Differential binding — the normalisation trap

Two conditions, same antibody: count reads in a consensus peak set, then DESeq2/edgeR. The library-size
assumption ("most peaks don't change") fails if a treatment **globally** removes a mark (e.g. EZH2 inhibitor →
H3K27me3 loss everywhere). Then you need **spike-in normalisation** (Drosophila chromatin for ChIP-Rx, *E. coli*
DNA for CUT&RUN) or background-bin normalisation. Ask: *what does my normaliser assume does not change?*
— the same question as RNA-seq (chapter 1) and Hi-C.

---

## 6. Typical pipeline

```
FASTQ ─ fastp/Trim Galore ─ Bowtie2 (--very-sensitive; PE: -X 1000 --no-mixed --no-discordant)
      ─ samtools sort/index ─ MarkDuplicates ─ filter MAPQ ≥ 30, remove chrM, blacklist
      ─ QC: flagstat, NRF/PBC, phantompeakqualtools, plotFingerprint
      ─ MACS3 (ChIP vs input) / SEACR (CUT&RUN vs IgG) ─ IDR / consensus
      ─ FRiP, bigWig (bamCoverage CPM / bamCompare log2), heatmaps at TSS/peaks
      ─ HOMER/MEME motifs, ChIPseeker annotation, DiffBind/csaw
```

Pipelines: **nf-core/chipseq**, **nf-core/cutandrun**, ENCODE ChIP-seq pipeline (Croo/Caper), Tommy Tang's
Snakemake **pyflow-ChIPseq**.

---

## 7. Interview questions

1. *Why do you need an input?* — It models copy number, open-chromatin and sonication bias, mappability; without
   it amplifications and "hyper-ChIPable" regions become peaks (exercise: 27 vs 17 peaks in the amplified region).
2. *Your FRiP is 0.5 %. What do you do?* — Check cross-correlation/fingerprint, antibody validation, depth,
   duplicates; compare to ENCODE for the same factor; a broad mark called with narrow settings also gives low FRiP.
3. *Single-end ChIP: how do you get fragment length?* — Strand cross-correlation or the MACS model.
4. *Narrow vs broad peaks?* — Point-source TFs vs spread histone domains; different callers/settings and
   different normalisation for differential analysis.
5. *CUT&RUN vs ChIP?* — In situ cleavage, low background, low depth, IgG often nearly empty, need spike-in for
   quantitative comparisons, SEACR.
6. *Peaks without the motif?* — Indirect binding, co-factor motif, open-chromatin artefacts (check overlap with
   ATAC), low-quality antibody, peaks in blacklist regions.
7. *A drug abolishes a histone mark globally; DiffBind says nothing changed. Why?* — Library-size normalisation
   assumes most regions are constant; use spike-ins.

---

## 8. Alternatives & libraries

| Task | Python | R / Bioconductor | CLI |
|---|---|---|---|
| BAM handling | pysam, pybedtools | Rsamtools, GenomicAlignments | samtools, bedtools |
| QC | deepTools | ChIPQC, csaw, phantompeakqualtools (R) | deepTools plotFingerprint, MultiQC |
| Peak calling | MACS3 (Python) | — | MACS3, SEACR, HOMER, SICER2, epic2, GoPeaks |
| Reproducibility | idr | ChIPpeakAnno (overlaps) | idr |
| Annotation | pyranges, HOMER | ChIPseeker, ChIPpeakAnno, rGREAT | GREAT web, HOMER |
| Motifs | — | universalmotif, memes, monaLisa | HOMER, MEME suite |
| Differential | — | DiffBind, csaw, MAnorm2 | — |
| Visualization | deepTools, pyGenomeTracks | Gviz, EnrichedHeatmap | IGV |

---

## 9. Further reading (links verified)

- Tommy Tang — ChIP-seq analysis notes: <https://github.com/crazyhottommy/ChIP-seq-analysis>
- Tommy Tang — pyflow-ChIPseq (Snakemake pipeline): <https://github.com/crazyhottommy/pyflow-ChIPseq>
- Tommy Tang — Reviving BETA for Python 3 (ChIP + RNA integration):
  <https://divingintogeneticsandgenomics.com/post/reviving-beta-chip-seq-rna-seq-integration-python3/>
- Tommy Tang — glossary: FRiP <https://divingintogeneticsandgenomics.com/learn/glossary/frip/> and
  ATAC-seq vs ChIP-seq <https://divingintogeneticsandgenomics.com/learn/compare/atac-seq-vs-chip-seq/>
- ngs101 — ChIP-seq for absolute beginners, Part 1 (FASTQ to peaks with HOMER; Parts 2–5 cover visualisation,
  differential binding/motifs, MACS2 and IDR):
  <https://ngs101.com/how-to-analyze-chip-seq-data-for-absolute-beginners-part-1-from-fastq-to-peaks-with-homer/>
- ngs101 — CUT&RUN / CUT&Tag from FASTQ to peaks:
  <https://ngs101.com/how-to-analyze-cutrun-tag-data-for-absolute-beginners-from-fastq-to-peaks/>
- HBC training — Introduction to CUT&RUN:
  <https://hbctraining.github.io/Intro-to-ChIPseq-flipped/CUT&RUN/Intro_to_CUT&RUN.html>
- Cambridge training — ChIP-seq peak calling with nf-core/chipseq:
  <https://cambiotraining.github.io/chipseq/materials/01-peak_calling.html>
- nf-core/cutandrun usage: <https://nf-co.re/cutandrun/latest/docs/usage>
- Landt et al. 2012, *ChIP-seq guidelines and practices of the ENCODE and modENCODE consortia*, Genome Research.
- Zhang et al. 2008, *Model-based Analysis of ChIP-Seq (MACS)*, Genome Biology.
