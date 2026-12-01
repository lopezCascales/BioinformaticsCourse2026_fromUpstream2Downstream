# 27 · Validating bioinformatics pipelines in an accredited lab (ISO 15189 / ISO 17025)

> **Why this chapter:** the job ad says *"Validation of code/pipeline/tools within our accredited diagnostic
> environment (ISO 17025 and ISO 15189)"* and *"rigorous attention to detail and strong commitment to diagnostic
> quality control"*. Expect at least one question like *"How would you validate a new variant caller?"* or
> *"We change the aligner version — what do you do?"*
> **Exercises:** `exercises/27_validation/ex27_validation.py` and `.R`.

---

## 1. The regulatory landscape in one page

| Term | What it is | Why you care |
|---|---|---|
| **ISO 15189** | Quality and competence requirements for **medical laboratories** (current edition 2022) | Diagnostic tests reported to clinicians (germline, oncology, NIPT) |
| **ISO/IEC 17025** | Competence of **testing and calibration** laboratories | Non-medical / research-type testing services of a core facility |
| **BELAC** | Belgian accreditation body; audits the lab against these standards | "Belac-accredited cluster" in the ad = the pipeline is part of the accredited scope |
| **Scope of accreditation** | The exact list of accredited tests (assay + pipeline + version) | A pipeline change can mean a scope change → re-validation |
| **EU IVDR (2017/746)** | EU regulation on in-vitro diagnostics; Article 5(5) allows **in-house** devices in health institutions under conditions (ISO 15189 compliance, justification, documentation) | Hospital pipelines are "in-house IVDs": documentation and performance evidence matter |
| **Verification vs validation** | *Verification*: confirm that a validated/commercial method performs as claimed in your hands. *Validation*: establish performance of a new or modified method | A CE-IVD kit is verified; an in-house pipeline is validated |

Key guidelines to cite (you do not need to remember numbers, but know they exist):
- **AMP/CAP 2018** — *Standards and guidelines for validating NGS bioinformatics pipelines* (Roy et al., J Mol Diagn).
- **AMP/CAP 2017** — validation of NGS oncology panels (Jennings et al., J Mol Diagn).
- **EuroGentest/ESHG 2016** — guidelines for diagnostic NGS (Matthijs et al., Eur J Hum Genet).
- **GA4GH benchmarking** — standard definitions and tools for comparing small-variant calls (Krusche et al., 2019, Nat Biotechnol); **GIAB** reference materials (HG001–HG007) with truth VCFs and confident-region BEDs.

---

## 2. What "validated" means for a pipeline

A pipeline is a **measuring instrument**. Validation produces documented evidence of its performance
characteristics, against acceptance criteria that were **written before** the data were analysed.

| Characteristic | Bioinformatics translation | How you measure it |
|---|---|---|
| **Accuracy / trueness** | Do calls match the truth? | Benchmark vs GIAB / orthogonally confirmed variants (Sanger, array, MLPA) |
| **Analytical sensitivity** (recall, PPA) | TP / (TP + FN) | Per variant class and per difficult-region stratum, with **95 % CI** |
| **Analytical specificity / precision** (PPV) | TP / (TP + FP) | Same; FP inside confident regions only |
| **Genotype concordance** | Het vs hom correct | Among TPs |
| **Precision (metrology sense)**: repeatability | Same sample, same conditions | Replicates in one run → concordance |
| Reproducibility | Different run/day/operator/instrument/reagent lot | Replicates across runs |
| **Limit of detection (LoD)** | Lowest VAF/fraction reliably detected | Dilution series (oncology, NIPT fetal fraction, mosaicism) |
| **Reportable range / scope** | Which genes, regions, variant types are covered at what depth | Coverage QC (chapter 25) + stratified recall |
| **Robustness** | Behaviour with low input, low quality, contamination | Spike-ins, degraded samples, mixed samples |
| **Interference / failure modes** | Pseudogenes, homopolymers, GC, sample swaps | Stratified benchmark; identity checks |

**The numbers language.** In diagnostics recall is often called **PPA** (positive percent agreement) and
precision **PPV**; *specificity* in the strict sense (TN / (TN + FP)) is almost meaningless for variant calling
because the number of true-negative positions is enormous.

---

## 3. Benchmarking in practice (exercise part 1)

```bash
# Normalise both VCFs first (chapter 9!), then compare inside confident regions only
bcftools norm -f ref.fa -m -both query.vcf.gz -Oz -o q.norm.vcf.gz
hap.py truth.vcf.gz q.norm.vcf.gz -f HG002_confident.bed -r ref.fa \
      --stratification GA4GH_stratifications.tsv --engine vcfeval -o benchmark/HG002
# Structural variants: truvari bench -b truth_sv.vcf.gz -c query_sv.vcf.gz --includebed tier1.bed
```

- **Why confident regions?** Outside them the truth is unknown: an extra call there is not a proven FP.
- **Why vcfeval/hap.py instead of matching CHROM:POS:REF:ALT?** The same haplotype can be written in
  different ways (left/right alignment, MNP vs SNVs, complex indels). The comparison engine replays haplotypes.
- **Why stratify?** The exercise shows overall SNV recall 0.991 but **0.904 in segmental duplications** and
  indel recall **0.79 in segdups**. A single global number would hide that. The validation report must state
  the scope: *"not validated for indels in homopolymers > 7 bp or in segmental duplications"*, or those regions
  are flagged in reports.
- **Report CIs.** 21/23 homopolymer indels = 91 %, but the exact 95 % CI is 72–99 %: that sample tells you
  almost nothing.

### How many variants do I need? (exercise part 2)

With 0 misses observed, the lower 95 % bound of sensitivity exceeds *p* only if `n ≥ ln(0.05) / ln(p)`
(the *rule of three*: n ≈ 3 / (1 − p)):

| Claim | True positives needed (0 FN) |
|---|---|
| ≥ 95 % | 59 |
| ≥ 99 % | 299 |
| ≥ 99.5 % | 598 |

So "99 % indel sensitivity" from 20 Sanger-confirmed indels is not defensible. Combine GIAB (many variants)
with **clinically relevant positive samples** (real pathogenic variants, CNVs, difficult genes like *PMS2*,
*CYP21A2*, *SMN1*) that cover what the lab actually reports.

---

## 4. Precision vs recall: choosing a threshold (R exercise part 1)

Filtering on QUAL/DP/GQ trades recall for precision. In diagnostics:
- choose the operating point on a **training** set, then **lock** it and measure on an independent test set;
- prefer high recall for reportable variants and **confirm** borderline calls orthogonally (Sanger, second
  pipeline) rather than silently filtering them;
- document the criteria for "no confirmation needed" (many labs drop Sanger confirmation for high-quality SNVs
  after showing 100 % concordance on hundreds of variants).

---

## 5. Sample identity: the most important QC nobody talks about (exercise part 4)

A sample swap produces a perfectly "valid" report for the **wrong patient**. Controls:
- an independent **SNP fingerprint** (a small panel of high-MAF SNPs typed separately — BRIGHTcore lists a
  *sample switch variant panel*) compared with the same SNPs extracted from the NGS data;
- **sex check** (chrX heterozygosity, chrY coverage — chapter 6) against the requisition form;
- **relatedness** in trios (Mendelian errors, kinship — chapter 26 P8; tools: somalier, peddy, NGSCheckMate);
- **contamination** estimates (VerifyBamID2: heterozygous calls where the person should be homozygous).

In the exercise, unrelated people agree at ~40 % of 50 SNPs by chance while the same person agrees at ≥ 96 %;
the swapped pair is obvious. With 5 SNPs it would not be.

---

## 6. Change control and regression testing (exercise part 5)

Every change — tool version, reference, parameter, database (ClinVar, gnomAD release), container base image —
goes through:

1. **Change request**: what, why, risk assessment (does it affect results? which tests?).
2. **Regression run** on a frozen validation set (GIAB + clinical positives + edge cases), comparing outputs
   of the old and new version: every lost/gained call explained.
3. **Re-check acceptance criteria**; partial re-validation if a performance characteristic can change.
4. **Approval and release** (version tag, container digest), documented in the quality system;
   training of users; date of entry into use.
5. **Traceability**: each report must be traceable to pipeline version, container digest, reference and
   database versions (chapter 25 provenance JSON).

Practical tooling: Git + tags, CI that runs the regression set (GitHub Actions/GitLab CI/Jenkins), containers
pinned by **digest**, `nf-test` / `pytest`, a validation report template, and immutable result archives.

---

## 7. Interview answers you should be able to give

**"How would you validate a new germline pipeline?"**
> Define intended use and scope (genes, variant types, sample types). Write acceptance criteria up front
> (e.g. SNV recall ≥ 99 % and indel ≥ 95 % with 95 % CI lower bound, precision ≥ 99 % in reportable regions).
> Benchmark GIAB samples with hap.py inside confident and reportable regions, stratified by GA4GH
> stratifications; add in-house positive controls covering CNVs, difficult genes, mosaic variants;
> measure repeatability and reproducibility with replicates across runs; check identity and coverage QC;
> document failures and limitations; get sign-off; lock versions.

**"We want to upgrade GATK. What happens?"**
> Change request → regression on the frozen set → explain all differences → if performance characteristics are
> unchanged within criteria, document a verification; otherwise partial re-validation → release with new version
> in the scope and reports.

**"Your pipeline reports a variant in PMS2. How confident are you?"**
> PMS2 has a highly similar pseudogene (PMS2CL): short reads mis-map, so recall/precision there are not the
> genome-wide numbers. Check the stratified validation; such genes need a specific method (long-range PCR,
> MLPA, long reads) and the limitation is stated in the report.

---

## 8. Tools and alternatives

| Purpose | Tools |
|---|---|
| Small-variant benchmarking | **hap.py** (+ vcfeval engine), **RTG vcfeval**, som.py (somatic) |
| SV benchmarking | **truvari** |
| Truth sets | GIAB HG001–HG007, CMRG (challenging medically relevant genes), SEQC2 (somatic), Platinum Genomes |
| Stratifications | GA4GH / GIAB stratification BEDs (homopolymers, low mappability, segdups, GC) |
| Identity / relatedness | somalier, peddy, NGSCheckMate, VerifyBamID2 |
| Testing / CI | pytest, testthat, nf-test, GitHub Actions, GitLab CI |
| Reporting | MultiQC, R Markdown / Quarto validation reports |
