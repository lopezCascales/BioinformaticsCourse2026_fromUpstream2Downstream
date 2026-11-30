# 18 · DNA Methylation

## Learning goals

- Explain how methylation is measured: bisulfite (WGBS, RRBS), enzymatic (EM-seq), arrays (EPIC), and long reads (native 5mC).
- Read bisulfite alignments and methylation calls (Bismark `XM` tag, per-CpG counts), and check **conversion efficiency**.
- Choose between β-values and M-values, and test **differentially methylated positions/regions** with replicates.
- Know the clinical applications: imprinting disorders, **episignatures**, MGMT/tumour classification, epigenetic clocks, cell-type deconvolution.

---

## 1. Technologies

| Method | Principle | Coverage | Notes |
|---|---|---|---|
| **WGBS** | bisulfite: unmethylated C → U (read as T); 5mC stays C | ~all CpGs (~28 M in human) | DNA damage, GC bias, low complexity; needs ~30× |
| **RRBS** | MspI digestion (CCGG) + size selection + bisulfite | ~2–4 M CpGs, enriched in CpG islands/promoters | cheap; **trim the end-repair artefact** (Trim Galore `--rrbs`) |
| **EM-seq** | enzymatic conversion (TET2 + APOBEC) | WGBS-like | less DNA damage; same analysis as bisulfite |
| **Arrays** (Infinium EPIC v2, 450K) | probes after bisulfite; two probe types (I/II) | ~930k CpGs | cheap, standard for EWAS and **diagnostic episignatures** |
| **Nanopore / PacBio** | native signal / kinetics | genome-wide, haplotype-resolved | no conversion; 5mC (+5hmC with ONT); call at basecalling time |
| Targeted | bisulfite amplicon / pyrosequencing, **MS-MLPA** | few loci | clinical confirmation (e.g. imprinting centres) |

> Bisulfite can't distinguish **5mC from 5hmC** (both protected). oxBS/TAB-seq or nanopore can.

## 2. Processing bisulfite reads

```
FASTQ ─► Trim Galore (--rrbs for RRBS) ─► Bismark (bowtie2 against C→T / G→A converted genomes)
      ─► deduplicate (WGBS only, not RRBS) ─► bismark_methylation_extractor ─► per-CpG counts (CpG report / bedGraph)
```

| Check | Expectation |
|---|---|
| **Conversion efficiency** | > 99 % (from non-CpG cytosines (CHH) or an unmethylated lambda spike-in) |
| M-bias plot | methylation by read position; trim biased read ends |
| Mapping efficiency | typically lower than normal DNA-seq (reduced complexity) |
| CpG coverage | ≥ 10× per CpG for site-level tests |
| CpG context | CHG/CHH methylation ≈ 0 in mammalian somatic tissues (plants differ) |

The Bismark `XM` string marks each cytosine: **Z/z** methylated/unmethylated CpG, **X/x** CHG, **H/h** CHH (exercise part 1).

## 3. β vs M

| | β = M / (M + U) | M = log2(β / (1 − β)) |
|---|---|---|
| Range | 0–1, interpretable as % methylation | −∞…+∞ |
| Variance | compressed near 0 and 1 | expanded near 0 and 1 |
| Use | **report**, plots, effect size (Δβ) | **statistics** on arrays (limma) |

For sequencing counts, model the counts directly: **binomial/beta-binomial** (DSS, methylKit with overdispersion, RADmeth). These account for coverage and biological variability.

## 4. Differential methylation

- **Replicates are people/animals.** Pooling reads across samples and running Fisher's test treats them as independent: in the exercise this gives 169 false positives out of 253 hits.
- A replicate-aware test per CpG (quasi-binomial / beta-binomial) is calibrated but often **underpowered** with few samples.
- **DMR methods borrow strength** from neighbouring CpGs: smoothing (BSmooth, DSS), region-level tests (dmrseq, bumphunter), windows. In the exercise, 500 bp windows recover all 3 true DMRs with 0 false positives.
- Report Δβ (effect size) together with FDR; typical thresholds |Δβ| > 0.1–0.2.
- Adjust for **cell-type composition** in blood/tissue EWAS (Houseman, EpiDISH, `minfi::estimateCellCounts`), plus age, sex and batch (array chip/position).

## 5. Clinical genetics

| Application | How |
|---|---|
| **Imprinting disorders** (Prader-Willi/Angelman, Beckwith-Wiedemann, Silver-Russell) | MS-MLPA, methylation-specific PCR, arrays at imprinting control regions |
| **Episignatures** for neurodevelopmental syndromes (e.g. *KMT2D* Kabuki, *NSD1* Sotos, *CHD8*…) | genome-wide EPIC profile compared with a reference of syndrome-specific signatures (EpiSign); helps classify VUS in chromatin genes |
| Fragile X (*FMR1* promoter methylation) | methylation PCR / long reads with repeat sizing |
| Tumour classification | CNS tumour methylation classifier (DKFZ/Heidelberg), MGMT promoter in glioblastoma |
| Epigenetic clocks | Horvath, Hannum, PhenoAge, GrimAge, DunedinPACE |

## 6. Tools & alternatives

| Step | Main | Alternatives |
|---|---|---|
| Trimming | Trim Galore | fastp, Cutadapt |
| Alignment + calling | **Bismark** | bwa-meth + MethylDackel, BISCUIT, gemBS, nf-core/methylseq |
| Long reads | **modkit** (ONT), pb-CpG-tools (PacBio) | Nanopolish, Megalodon (legacy) |
| DMP/DMR (sequencing) | **DSS**, methylKit, **dmrseq**, bsseq/BSmooth | RnBeads, metilene |
| Arrays | **minfi**, **SeSAMe**, ChAMP | limma (on M-values), DMRcate, `meffil` |
| Deconvolution / clocks | EpiDISH, `methylclock`, `dnaMethyAge` | — |
| Python | `methylpy`, pyBigWig on bedGraphs, `pysam` | — |

## 7. Exercises — `exercises/18_methylation/`

`ex18_methylation.py` / `.R`:

1. Bisulfite-convert a read by hand and build the Bismark-style `XM` string.
2. Simulate 6,000 CpGs × 8 samples (4 vs 4) with biological variation, a CpG island and **3 true DMRs**.
3. Conversion efficiency per sample from CHH sites (one bad sample at 97 %).
4. β vs M variance at extreme vs intermediate methylation.
5. DMPs: pooled Fisher (169 FP) vs replicate-aware **quasi-binomial GLM** (calibrated, 0 FP, but underpowered per CpG). Includes a real statsmodels pitfall: with a two-column endog the dispersion comes out wrong. The script uses proportion + `var_weights`, and checks the null p-value distribution.
6. **DMRs** by 500 bp windows: all 3 true DMRs found, no false ones.

## Further reading

- Krueger & Andrews (2011) *Bismark.* Bioinformatics.
- Du et al. (2010) *Comparison of Beta-value and M-value methods for quantifying methylation levels by microarray analysis.* BMC Bioinformatics.
- Feng, Conneely & Wu (2014) *A Bayesian hierarchical model to detect differentially methylated loci from single nucleotide resolution sequencing data* (DSS). NAR.
- Korthauer et al. (2019) *Detection and accurate false discovery rate control of differentially methylated regions from whole genome bisulfite sequencing* (dmrseq). Biostatistics.
- Aref-Eshghi et al. (2020) *Evaluation of DNA methylation episignatures for diagnosis and phenotype correlations in 42 Mendelian neurodevelopmental disorders.* Am J Hum Genet.
- ngs101 — DNA methylation series: [Part 1 EPIC arrays](https://ngs101.com/how-to-analyze-dna-methylation-data-for-absolute-beginners-from-raw-epic-arrays-to-biological-insights/), [Part 2 WGBS/RRBS to methylation calls](https://ngs101.com/how-to-analyze-dna-methylation-data-for-absolute-beginners-part-2-from-raw-data-to-methylation-calls-with-wgbs-and-rrbs/), [Part 3 calls to biological insights](https://ngs101.com/how-to-analyze-dna-methylation-data-for-absolute-beginners-part-3-from-wgbs-and-rrbs-methylation-calls-to-biological-insights/) (bsseq, DSS, dmrseq)
