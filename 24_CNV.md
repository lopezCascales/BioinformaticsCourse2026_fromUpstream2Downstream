# 24 · Copy Number Variants (CNVs) and Structural Variants

## Learning goals

- Explain the three kinds of signal used to detect CNVs/SVs: **read depth**, **split/discordant reads**, **allele frequencies (BAF)**.
- Normalise exome/panel read depth (library size, GC, reference panel) and turn it into **log2 ratios**.
- Segment with a run-length rule and with **circular binary segmentation (CBS)**, and say why CBS exists.
- Classify a germline CNV with the **ACMG/ClinGen 2019** points system.
- Know which tools a diagnostic lab uses for WES, WGS and long reads, and how CNVs are confirmed.

---

## 1. Why a separate chapter?

SNV callers look at a few bases at a time. A heterozygous deletion of three exons leaves the remaining reads **perfectly normal**: there's just *half as many*. So you need methods that look at coverage across many samples and many targets.

| Variant | Size | Best detected by |
|---|---|---|
| Exon-level deletion/duplication | 100 bp – 10 kb | WES/panel read depth (ExomeDepth, panelcn.MOPS, GATK gCNV), MLPA |
| Large CNV (≥ 50 kb), aneuploidy | 50 kb – whole chromosome | Chromosomal microarray (CMA), WGS depth, sWGS / NIPT |
| Balanced SV (inversion, translocation) | any | WGS split/discordant reads, long reads, optical mapping; **invisible to depth** |
| Repeat expansions (*FMR1*, *HTT*, *C9orf72*) | — | ExpansionHunter (WGS), long reads, repeat-primed PCR |

## 2. Signals

1. **Read depth (RD):** coverage ∝ copy number. CN1 → log2 ratio −1; CN3 → +0.58; CN4 → +1; CN0 → −∞ (in practice a floor).
2. **Split reads (SR):** a read that aligns in two parts (soft clip + supplementary alignment) crosses the breakpoint.
3. **Discordant pairs (PE):** mates too far apart (deletion), wrong orientation (inversion), on different chromosomes (translocation).
4. **B-allele frequency (BAF):** het SNPs have BAF ≈ 0.5 at CN2. Inside a het deletion there are **no hets** (loss of heterozygosity). In a duplication het BAF moves to **1/3 and 2/3**. Copy-neutral LOH (UPD) shows LOH with a normal depth.

## 3. Depth normalisation (exome/panel)

Raw depth per target varies 10-fold for reasons that have nothing to do with copy number:

| Bias | Correction |
|---|---|
| Library size (sequencing depth) | Scale to counts per million |
| Capture efficiency per exon | Compare with **the same exon** in reference samples |
| GC content | Per-sample GC correction (loess or GC bins) |
| Batch / capture kit / chemistry | Choose reference samples **from the same batch** that correlate best with the test (ExomeDepth) or use PCA/SVD denoising (CoNIFER, GATK gCNV, CNVkit panel of normals) |
| Mappability | Exclude or down-weight low-mappability targets (pseudogenes, segmental duplications) |

Then **log2 ratio** = log2(test / reference) per exon, and a z-score using the reference variability.

## 4. Segmentation and calling

- **Run-length / threshold rules:** call when ≥ *k* consecutive targets exceed a threshold. Simple, but sensitive to one noisy exon in the middle (the exercise shows a duplication split in two).
- **HMM:** hidden states CN0/1/2/3/4 with transition probabilities (ExomeDepth, XHMM, GATK gCNV, CNVnator-like).
- **CBS** (DNAcopy, Olshen et al. 2004): recursively finds change points. "Circular" means it looks for a **pair** of breakpoints, i.e. a segment that differs from the rest. A single-breakpoint search **can't** find a short segment in the middle of a chromosome, because splitting at either edge barely changes the means. You'll see this in the exercise.
- Single-exon calls are the hardest: either accept lower specificity or confirm all of them.

## 5. Interpretation: ACMG/ClinGen 2019 CNV points

Separate scoring sheets for **copy-number loss** and **gain** (Riggs et al. 2020). Sections:

| Section | Question (loss) | Example points |
|---|---|---|
| 1 | Does it contain protein-coding genes or functional elements? | none: −0.60 |
| 2 | Overlap with established **haploinsufficient (HI)** genes/regions (ClinGen HI score 3)? | complete overlap of an HI gene: **+1.00**; 5′ partial overlap including the coding start: +0.90; overlap with benign CNVs: down to −1.00 |
| 3 | Number of genes | 25–34 genes: +0.45; ≥ 35: +0.90 |
| 4 | Literature / databases (case reports, de novo occurrences, segregation) | per case, with caps |
| 5 | Inheritance pattern in the family | de novo (confirmed): up to +0.45; inherited from an unaffected parent: −0.30 or less |

**Totals:** ≥ 0.99 Pathogenic; 0.90–0.98 Likely pathogenic; −0.89 to 0.89 VUS; −0.98 to −0.90 Likely benign; ≤ −0.99 Benign.

Resources: **ClinGen Dosage Sensitivity Map** (HI/TS scores), **DECIPHER**, **gnomAD-SV**, **DGV**, ClinVar, **AnnotSV** (automatic annotation and ranking), **ClassifyCNV**.

## 6. Confirmation and reporting

- Orthogonal confirmation: **MLPA** (exon-level, standard in many diagnostic labs), qPCR, CMA, or long-read sequencing.
- Report with ISCN nomenclature for large CNVs, e.g. `seq[GRCh38] del(X)(p21.1)` plus HGVS `NC_000023.11:g.(31180000_31190000)_(31220000_31230000)del`. Breakpoints from depth alone are **uncertain**: use the `(a_b)` notation.

## 7. Tools & alternatives

| Data | Germline CNV | SV | Notes |
|---|---|---|---|
| Panel / WES | **ExomeDepth** (R), **GATK gCNV**, **panelcn.MOPS**, CNVkit, XHMM, CoNIFER, DECoN | — | Reference panel from the same batch is key |
| WGS | **CNVnator**, Control-FREEC, cn.MOPS, GATK gCNV, DRAGEN CNV | **Manta**, **DELLY**, Lumpy/smoove, GRIDSS, DRAGEN SV | Combine RD + SR + PE |
| Long reads | Spectre, HiFiCNV | **Sniffles2**, cuteSV, SVIM, pbsv | Resolves complex SVs and repeats |
| Arrays | PennCNV, QuantiSNP, Nexus/ChAS (vendor) | — | BAF + LogR |
| Tumour (somatic) | CNVkit, ASCAT, FACETS, PURPLE, Sequenza | Manta, GRIDSS2 | Purity/ploidy matter |
| Repeats | ExpansionHunter, STRling, TRGT (HiFi) | — | — |
| Annotation | **AnnotSV**, ClassifyCNV | SVAnna, Truvari (benchmark) | — |
| Segmentation libraries | `DNAcopy` (R), `copynumber` (R) | — | Python: CNVkit's `cnvlib.segmentation` |

## 8. Exercises — `exercises/24_cnv/`

`ex24_cnv.py` / `ex24_cnv.R` simulate 600 exons × 20 reference samples + 1 test sample, with capture variability, sample-specific GC bias and negative-binomial noise. The truth is a **het deletion of 8 exons** (CN1) and a **12-exon duplication** (CN3).

1. Normalise (library size, GC deciles).
2. Pick the 10 best-correlated references (ExomeDepth idea); compute log2 ratio and z.
3. Call with a run-length rule (≥ 3 exons): the deletion is found; the duplication is **split** by noise.
4. Run a simplified **CBS**: both CNVs come out exact.
5. Check BAF: no het SNPs in the deletion, 1/3 and 2/3 BAF in the duplication.

## Further reading

- Plagnol et al. (2012) *A robust model for read count data in exome sequencing experiments* (ExomeDepth). Bioinformatics.
- Olshen et al. (2004) *Circular binary segmentation for the analysis of array-based DNA copy number data.* Biostatistics.
- Riggs et al. (2020) *Technical standards for the interpretation and reporting of constitutional copy-number variants* (ACMG/ClinGen). Genet Med.
- Babadi et al. (2023) *GATK-gCNV.* Nat Genet.
- Collins et al. (2020) *A structural variation reference for medical and population genetics* (gnomAD-SV). Nature.
- ngs101 — [Genomics & WGS/WES tutorials](https://ngs101.com/tutorials/#genomics) cover CNVs alongside variant calling.
