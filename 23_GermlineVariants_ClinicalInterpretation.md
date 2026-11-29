# 23 · Germline Variant Calling and Clinical Interpretation

> Core chapter for a **clinical genetics** lab (diagnostic WES/WGS/gene panels).

## Learning goals

- Describe the germline pipeline FASTQ → BAM → gVCF → joint VCF → filtered, annotated VCF, and say **why** each step exists.
- Read VCF genotype fields (`GT`, `AD`, `DP`, `GQ`, `PL`) and apply genotype-level QC.
- Filter by population frequency and **mode of inheritance** in a trio (de novo, homozygous, compound heterozygous, X-linked).
- Classify a variant with the **ACMG/AMP** criteria and the points-based (Bayesian) framework.
- Benchmark a pipeline against **Genome in a Bottle** (precision, recall, F1).

---

## 1. The pipeline

```
FASTQ ─► BWA-MEM2 (+ read groups) ─► sort ─► MarkDuplicates ─► [BQSR] ─► BAM/CRAM
      ─► HaplotypeCaller -ERC GVCF (per sample) ─► GenomicsDBImport ─► GenotypeGVCFs (joint)
      ─► VQSR or hard filters ─► bcftools norm ─► VEP / SnpEff annotation ─► filtering ─► ACMG ─► report
```

| Step | Why |
|---|---|
| **Alignment** (BWA-MEM2; minimap2 for long reads) | Place reads on GRCh38. Add read groups (`@RG`: sample, library, lane), which GATK requires |
| **Mark duplicates** | PCR duplicates inflate confidence in errors made during amplification |
| **BQSR** (base quality score recalibration) | Corrects systematic quality-score errors. Part of GATK best practices; DeepVariant doesn't need it |
| **HaplotypeCaller in gVCF mode** | Local re-assembly of haplotypes around candidate sites, so indels are called well. A gVCF also stores **reference-confidence blocks**, so "no variant" is distinguishable from "no coverage" |
| **Joint genotyping** | Calling many samples together improves low-coverage calls and gives consistent sites across a cohort / trio |
| **Filtering** | VQSR (machine-learned, needs many samples, WGS) or **hard filters** (QD, FS, MQ, SOR, MQRankSum, ReadPosRankSum) for small batches/WES |
| **Normalisation** | Left-align and split multi-allelics (chapter 09) so variants match databases |
| **Annotation** | Gene/transcript consequence (MANE Select), population frequency, in-silico scores, ClinVar |

Alternative callers: **DeepVariant** (+ GLnexus for joint calling), **DRAGEN** (hardware-accelerated, widely used in clinical labs), **Sentieon** (fast reimplementation of GATK), **Strelka2**, `bcftools mpileup | call`, **Clair3** for long reads. Small panels/amplicons often use **FreeBayes**, **VarDict** or **Mutect2** (for mosaic/low-VAF calls).

## 2. Reading a VCF

```
#CHROM POS       REF ALT  QUAL FILTER INFO          FORMAT        PROBAND
chr13  20189500  G   A    950  PASS   GENE=GJB2;... GT:AD:DP:GQ   1/1:0,40:40:99
```

| Field | Meaning | Typical QC |
|---|---|---|
| `GT` | genotype: `0/0` hom-ref, `0/1` het, `1/1` hom-alt, `1/2` two different alts; `|` = phased; `1` haploid (male chrX) | — |
| `AD` | reads supporting REF, ALT… | **allele balance** AB = alt/(ref+alt): het 0.25–0.75; skewed AB → artefact or **mosaicism** |
| `DP` | depth | ≥ 10–20 (WES); ≥ 15× WGS |
| `GQ` | genotype quality (Phred) | ≥ 20 |
| `PL` | Phred-scaled likelihoods of each genotype | used by joint callers |
| `QUAL` | Phred probability that the site is variant | — |

## 3. Filtering strategy for rare disease

1. **QC:** `FILTER=PASS`, DP, GQ, AB.
2. **Population frequency** (gnomAD): dominant disorders typically < 0.01–0.1 %; recessive < 1 % (use the maximum across sub-populations, `popmax`/`grpmax`). Use gene-specific thresholds when a ClinGen expert panel (VCEP) defines them.
3. **Consequence:** prioritise LoF (stop, frameshift, canonical splice ±1/2), missense, in-frame indels, near-splice variants (SpliceAI). Don't drop synonymous/intronic variants blindly: SpliceAI can flag deep-intronic splice variants.
4. **Inheritance** (trio):

| Pattern | Proband | Mother | Father |
|---|---|---|---|
| **De novo** (AD, unaffected parents) | 0/1 | 0/0 | 0/0 |
| **AR homozygous** | 1/1 | 0/1 | 0/1 |
| **AR compound heterozygous** | 0/1 (var A) + 0/1 (var B), same gene | has A | has B |
| **X-linked, male proband** | hemizygous `1` | 0/1 (carrier) | 0 |

   Without parents, two hets in the same gene can't be phased: they may be *in cis* (same chromosome). Phase with long reads or parental testing.
5. **Gene list / phenotype:** a virtual panel (Genomics England **PanelApp**, PanelApp Australia) and HPO terms with **Exomiser**/LIRICAL ranking.

## 4. ACMG/AMP classification (Richards et al. 2015)

Five classes: **Pathogenic, Likely pathogenic, VUS, Likely benign, Benign**. Evidence criteria by strength:

| Strength | Pathogenic examples | Benign examples |
|---|---|---|
| Very strong | **PVS1** null variant in a gene where LoF causes disease | — |
| Stand-alone | — | **BA1** allele frequency > 5 % |
| Strong | **PS1** same amino-acid change as a known pathogenic variant; **PS2** confirmed de novo; **PS3** functional evidence; **PS4** case-control enrichment | **BS1** AF too high for the disorder; **BS2** seen in healthy adults; **BS3** functional normal |
| Moderate | **PM1** hotspot/functional domain; **PM2** absent/rare in population; **PM3** in trans with pathogenic (AR); **PM4** protein length change; **PM5** different pathogenic missense at the same residue; **PM6** assumed de novo | — |
| Supporting | **PP1** segregation; **PP2** missense-constrained gene; **PP3** in-silico deleterious; **PP4** phenotype specific | **BP4** in-silico benign; **BP7** synonymous with no splice effect |

**Points-based (Tavtigian et al. 2020):** supporting = 1, moderate = 2, strong = 4, very strong = 8 (benign negative). **≥ 10 Pathogenic, 6–9 Likely pathogenic, 0–5 VUS, −1 to −6 Likely benign, ≤ −7 Benign.**

**ClinGen Sequence Variant Interpretation (SVI) updates you should know:**
- **PM2 is applied at supporting strength.**
- **PP5/BP6** ("reputable source says pathogenic/benign") are **retired**: review the evidence behind ClinVar entries instead.
- **PVS1** strength follows the decision tree of Abou Tayoun et al. (2018): last exon / NMD escape, alternative transcripts, etc.
- In-silico scores are calibrated (Pejaver et al. 2022): e.g. REVEL ≥ 0.932 can reach PP3 *strong*, 0.773–0.932 moderate, 0.644–0.773 supporting.
- Gene/disease-specific rules come from **VCEPs** (CFTR, hearing loss, RASopathies, etc.).

**HGVS nomenclature** on the **MANE Select** transcript: `NM_004004.6:c.71G>A p.(Trp24Ter)`. Check names with **VariantValidator** or **Mutalyzer**.

## 5. Benchmarking and validation

- **Genome in a Bottle** reference samples (NA12878/HG001, Ashkenazi trio HG002–4) with high-confidence truth VCFs and BED regions.
- Compare with **hap.py** / **RTG vcfeval** (haplotype-aware matching, so different representations of the same variant still match). Report precision, recall and F1 **separately for SNVs and indels**, and stratify by difficult regions (GIAB stratifications: low-complexity, segmental duplications, high GC).
- Clinical validation (ISO 15189): sensitivity/specificity, limit of detection, reproducibility, plus revalidation after any pipeline change. That is why pipelines are **versioned** and containerised (chapter 25).

## 6. Pitfalls

- **Reference bias** and **pseudogenes** (e.g. *PMS2*, *SMN1/2*, *CYP21A2*, *GBA*): short reads mismap. Special callers or long reads needed.
- **Low-VAF variants** (mosaicism, ~5–20 % AB) are filtered out by default germline settings.
- **CNVs and SVs** are invisible to SNV callers (chapter 24).
- **Transcript choice** changes consequence and HGVS: use MANE Select, plus MANE Plus Clinical where relevant.
- **Incidental/secondary findings** (ACMG SF v3.x gene list): lab policy decides what is reported.

## 7. Tools & alternatives

| Step | Main | Alternatives |
|---|---|---|
| Alignment | BWA-MEM2 | DRAGEN, Bowtie2, minimap2 (long reads) |
| Duplicates | Picard MarkDuplicates / GATK MarkDuplicatesSpark | `samtools markdup`, sambamba |
| Calling | GATK HaplotypeCaller | DeepVariant + GLnexus, DRAGEN, Sentieon, Strelka2, bcftools, Clair3 |
| Filtering | GATK VQSR / hard filters | DeepVariant (no filtering step needed), `bcftools filter` |
| Normalisation | `bcftools norm` | vt, GATK LeftAlignAndTrimVariants |
| Annotation | **Ensembl VEP** (+ plugins: gnomAD, CADD, REVEL, SpliceAI, AlphaMissense, LOFTEE) | SnpEff/SnpSift, ANNOVAR, OpenCRAVAT, Nirvana |
| Inheritance filters | **slivar**, `bcftools +mendelian`, GEMINI | `cyvcf2`/`pysam` scripts, `VariantAnnotation` (R) |
| Prioritisation | Exomiser | LIRICAL, AMELIE, Franklin, Emedgene, VarSome (commercial) |
| ACMG support | InterVar, CharGer | Franklin, VarSome (commercial); always expert review |
| Benchmarking | hap.py | RTG vcfeval, Truvari (SVs) |
| Pipelines | nf-core/sarek, nf-core/raredisease | GATK WDL workflows, DRAGEN |

## 8. Exercises — `exercises/23_variants/`

`data/trio.vcf` is a **synthetic** trio (male proband) with 16 records covering the typical cases: a de novo missense, a CFTR compound het, a GJB2 homozygous stop, a DMD hemizygous splice variant, common benign variants, a low-depth call, a skewed allele balance, a `LowQual` call, a multi-allelic site and an inherited LoF in an LoF-tolerant gene.

`ex23_trio_variants.py` (pysam) and `ex23_trio_variants.R` (base R):

1. Split multi-allelic records and compute per-allele dosage and allele balance.
2. Genotype QC (DP, GQ, AB, FILTER).
3. MOI-aware frequency filter.
4. Inheritance: de novo (requires callable parents), AR homozygous, compound het, X-linked.
5. Simplified ACMG points → class (**educational, not a clinical classifier**).
6. Benchmark a call set vs a truth set: precision/recall/F1 for SNVs and indels.

## Further reading

- Richards et al. (2015) *Standards and guidelines for the interpretation of sequence variants.* Genet Med.
- Tavtigian et al. (2020) *Fitting a naturally scaled point system to the ACMG/AMP guidelines.* Hum Mutat.
- Abou Tayoun et al. (2018) *Recommendations for interpreting the loss of function PVS1 criterion.* Hum Mutat.
- Pejaver et al. (2022) *Calibration of computational tools for missense variant pathogenicity classification.* Am J Hum Genet.
- Van der Auwera & O'Connor (2020) *Genomics in the Cloud* (GATK best practices).
- Krusche et al. (2019) *Best practices for benchmarking germline small-variant calls.* Nat Biotechnol.
- Tommy Tang — [Navigating Variant Calling for Disease-Causing Mutations](https://divingintogeneticsandgenomics.com/post/navigating-variant-calling-for-disease-causing-mutations-the-state-of-art-process/): matching the aligner to read length, the caller to the study design (germline, somatic, trio, joint), and GIAB benchmarking.
- ngs101 — [Genomics & WGS/WES tutorials](https://ngs101.com/tutorials/#genomics) (variant calling, somatic mutations, CNVs).
