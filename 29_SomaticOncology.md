# 29 · Somatic NGS for oncology and haematology

> **Why this chapter:** oncology is one of the focus areas in the ad. BRIGHTcore runs solid and haematological
> tumour panels, a TSO500 fusion panel, IG/TCR rearrangement (clonality) testing and optical genome mapping
> for SVs in haematological malignancies. Germline thinking (chapter 23) is not enough: somatic variants are
> **fractions**, not genotypes.
> **Exercises:** `exercises/29_somatic/ex29_somatic.py` and `.R`.

---

## 1. Germline vs somatic: the key differences

| | Germline | Somatic |
|---|---|---|
| Expected VAF | ~0.5 or ~1.0 | Anything: depends on **purity, copy number, clonality** |
| Sample | Blood/saliva | Tumour (often **FFPE**), ± matched normal; cfDNA (liquid biopsy) |
| Depth | 30× genome, 100–200× exome/panel | 500–2000× panels; 10 000×+ (UMIs) for cfDNA |
| Main errors | Mapping, indels, CNV | **Low-VAF artefacts**: FFPE deamination (C>T), oxidation (G>T), PCR/sequencing errors, strand bias |
| Callers | HaplotypeCaller, DeepVariant | **Mutect2**, Strelka2, VarDict, LoFreq; with UMIs: fgbio consensus first |
| Interpretation | ACMG/AMP (pathogenicity) | **AMP/ASCO/CAP tiers** (clinical actionability, Tier I–IV), ESCAT; OncoKB, CIViC, COSMIC |

---

## 2. What VAF should I expect? (exercise part 1)

For a clonal variant with `m` mutated copies in a tumour with copy number `CN` and purity `p`:

```
VAF = p·m / (p·CN + 2·(1 − p))
```

- Purity 40 %, diploid, heterozygous → VAF 0.20. **2 × VAF ≈ purity** for clonal diploid heterozygous SNVs.
- LOH (CN = 1, m = 1) raises VAF; amplification of the mutant allele raises it more (KRAS amplified + mutated).
- A subclone in 30 % of tumour cells gives 0.3 × the clonal VAF.
- A VAF ~0.5 in a 30 %-purity tumour suggests **germline** (or LOH) → potential hereditary finding.

Purity/ploidy tools: **PureCN** (panels), FACETS, ASCAT, Sequenza, CNVkit. Always compare with the
pathologist's tumour-cell estimate: disagreement is a QC flag.

---

## 3. Limit of detection (exercise part 2)

Detection is binomial: `P(alt ≥ k | depth D, VAF f)`. At 500× a 2 % variant is detected 97 % of the time with
k = 5, but at 100× only 5 %. Background error caps the useful LoD: with a 0.2 % residual error rate you need
≥ 10 alt reads at 500× (≈ 2 % VAF) to keep panel-wide false positives low. UMI/duplex consensus lowers the
error rate (to ~10⁻⁵–10⁻⁶ for duplex), which is how cfDNA assays reach 0.1 % VAF.

The **validated LoD** is measured with dilution series of reference material (e.g. Horizon/Seraseq) at
5/2.5/1 % and stated per variant type; the report says *"variants below x % VAF may not be detected"*.
**Always use deduplicated (unique) depth.**

---

## 4. Filtering: tumour-normal and tumour-only (exercise parts 3 and R-3)

Tumour-normal (best): Mutect2 compares both; germline = present in normal. Extra filters:
- **Panel of normals (PoN)**: recurrent artefacts seen in normal samples of the same assay.
- **FFPE**: C>T/G>A at low VAF, increased with fixation time; check per-sample C>T fraction, UDG treatment,
  `LearnReadOrientationModel` (Mutect2) for orientation bias.
- **Strand bias / read-position bias / mapping quality**.
- **Tumour in normal (TiN)**: in haematological malignancies blood is not a normal — use skin fibroblasts,
  nails, buccal swab, or a TiN-aware caller. A strict "zero alt reads in normal" filter discards real variants.
- **CHIP** (clonal haematopoiesis, e.g. DNMT3A, TET2 in blood) contaminates cfDNA and "normals".

Tumour-only (common in diagnostics): use population databases (gnomAD) to remove germline polymorphisms, but
**rare private germline variants at ~50 % VAF look like clonal somatic ones**. The report must state that
germline origin cannot be excluded; pathogenic variants in cancer-predisposition genes (BRCA1/2, TP53…) are
referred for germline confirmation and counselling.

---

## 5. Biomarkers beyond SNVs

| Biomarker | How it is measured from NGS | Pitfalls |
|---|---|---|
| **TMB** | Somatic non-synonymous (± synonymous) mutations / callable Mb | Panel size → wide CI (exercise: 0.5 Mb → 3–23 mut/Mb); germline leakage in tumour-only; definition must be fixed |
| **MSI** | Length distribution at microsatellites vs normal/baseline (MSIsensor, MANTIS, mSINGS) | Purity; needs baseline of MSS samples |
| **HRD** | Genomic scar scores (LOH, TAI, LST) from CN/SNP data; BRCA status | Assay-specific cut-offs |
| **CNV / amplification** | Read depth vs PoN (CNVkit, chapter 24); ERBB2, MET, MYC | Purity dilutes log2 ratios |
| **Fusions** | RNA: split + spanning reads (Arriba, STAR-Fusion; TSO500 pipeline); DNA: breakpoints in introns | Read-through transcripts in normal tissue; low expression; in-frame check |
| **SVs in haematology** | Optical genome mapping (Bionano), long reads, WGS | Balanced translocations are invisible to read depth |

---

## 6. Haematology: IG/TCR clonality and MRD (exercise part 5)

B and T lymphocytes rearrange IG/TCR genes (V(D)J recombination): each clone has a unique CDR3.
A reactive population is **polyclonal** (thousands of clonotypes, none dominant); a lymphoma/leukaemia is
**monoclonal**. NGS assays (EuroClonality-NGS, LymphoTrack) amplify IGH/IGK/TRG/TRB and count reads per
clonotype. Decision rules ("top clone ≥ x % of reads and ≥ y-fold above the background") are set during
validation. The index clonotype is then tracked for **minimal residual disease (MRD)** at 10⁻⁵–10⁻⁶ sensitivity.
Tools: MiXCR, IMGT/HighV-QUEST, Vidjil, ARResT/Interrogate.

**HLA typing** (also on BRIGHTcore's menu, for transplantation) is a different problem: assigning alleles
from a hugely polymorphic reference (IPD-IMGT/HLA) — tools like HLA-HD, OptiType, arcasHLA, or vendor
software; ambiguity and phasing are the main issues (long reads help).

---

## 7. Interview questions

1. *A KRAS G12D at 3 % VAF in a sample with 20 % tumour cells — believable?* → Expected clonal het VAF ≈ 10 %;
   3 % could be subclonal or an artefact: check depth, alt reads, strand balance, PoN, FFPE signature,
   whether it is a hotspot, and whether 3 % is above the validated LoD.
2. *Why do you need a matched normal in leukaemia, and why not blood?* → TiN.
3. *Your TMB is 9.5 mut/Mb on a 1.2 Mb panel, cut-off 10. Report high or low?* → Report the value with its
   uncertainty/assay-specific validated cut-off; do not over-interpret; state the method.
4. *How do you validate a somatic panel?* → Reference materials with known VAFs, dilution series for LoD,
   orthogonal methods (ddPCR), repeatability, inter-run, FFPE vs fresh, concordance with previous assay
   (chapter 27).

---

## 8. Tools

| Task | Tools |
|---|---|
| UMI consensus | fgbio, UMI-tools, Picard |
| Somatic SNV/indel | Mutect2 (+ FilterMutectCalls, PoN, orientation model), Strelka2, VarDict, LoFreq |
| Purity / CN | PureCN, CNVkit, FACETS, ASCAT, Sequenza |
| MSI / TMB / HRD | MSIsensor-pro, MANTIS; TMB scripts; scarHRD |
| Fusions | Arriba, STAR-Fusion, FusionCatcher; Illumina TSO500 Local App / DRAGEN |
| Annotation | VEP, OncoKB, CIViC, COSMIC, Cancer Hotspots, ClinVar; PCGR |
| Clonality / repertoire | MiXCR, Vidjil, IMGT/HighV-QUEST, ARResT |
