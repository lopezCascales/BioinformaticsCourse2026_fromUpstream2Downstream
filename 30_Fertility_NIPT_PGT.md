# 30 · Fertility and prenatal genomics: NIPT and PGT-A

> **Why this chapter:** fertility is a focus area in the ad, and NIPT is on BRIGHTcore's test menu. Both NIPT and
> PGT-A are **copy-number counting problems on shallow whole-genome data** — the statistics of chapter 24
> applied to a mixture (NIPT) or to a few amplified cells (PGT-A).
> **Exercises:** `exercises/30_nipt_pgt/ex30_nipt.py` and `.R`.

---

## 1. NIPT in one picture

Maternal plasma contains cell-free DNA (cfDNA): ~90 % maternal, **~10 % placental ("fetal")**, short
fragments (~166 bp, fetal slightly shorter). Sequence it shallowly (~0.1–0.5× genome, 5–20 M reads), count reads
per chromosome. If the fetus has trisomy 21, chr21 carries **FF/2 more** DNA than expected:

```
chr21 fraction(trisomy) = chr21 fraction(euploid) × (1 + FF/2)
```

With FF = 10 % that is a +5 % change of a fraction that is itself ~1.3 % of reads. Detecting it needs very
low technical variance → **GC correction** and good normalisation are the core of every NIPT pipeline.

---

## 2. The pipeline (exercise)

1. Align (BWA/Bowtie2), filter MAPQ, remove duplicates (low complexity is rare at this depth).
2. **Count reads in bins** (50–100 kb in practice; 1 Mb in the exercise).
3. Remove bins with low mappability / blacklist / extreme variance in the reference set.
4. **GC correction**: LOESS of count vs GC per sample, divide by the fitted value. In the exercise, the CV
   of the chr21 fraction drops from 0.021 (raw) to 0.0029 (corrected) — without it nothing works.
5. Optionally **PCA/SVD normalisation** against a reference set to remove remaining systematic noise
   (WisecondorX uses within-sample reference bins).
6. Statistic per chromosome: **z-score** of the chromosome fraction against ≥ 40 euploid references, or the
   **normalised chromosome value (NCV)**: chr21 divided by reference chromosomes chosen to behave like chr21.
   In the R exercise NCV halves the CV and turns a missed T21 at FF 4 % (z 2.3) into a clear call (z 8.8).
7. **Fetal fraction** — for male fetuses from chrY reads (exercise: estimated 0.102 for a true 0.10); for all
   fetuses from fragment-size distributions (SeqFF-like regression) or bin-level models; SNP-based methods
   in targeted assays.
8. **Decision**: z > 3 → high risk; FF below the validated minimum (often ~4 %) → **no call** for negatives.
9. Report with sex chromosome aneuploidy policy (optional by law/lab), incidental findings policy.

### Power: why fetal fraction rules everything

Expected z ≈ (FF/2) / CV. The exercise table:

| Reads | FF 2 % | FF 4 % | FF 8 % |
|---|---|---|---|
| 2 M | 1.7 | 3.5 | 6.9 |
| 8 M | 3.5 | 6.9 | 13.9 |
| 20 M | 5.5 | 11.0 | 21.9 |

Low FF (early gestation, high maternal BMI) → more reads or redraw. A **negative** at low FF is unreliable;
a clear **positive** at low FF is still a positive.

### Screening, not diagnosis: PPV

Even with sensitivity 99 % and specificity 99.9 %, PPV for T21 is ~80 % at prevalence 1/250 but ~33 % at
1/2000 (R exercise). Causes of false positives: **confined placental mosaicism** (cfDNA is placental),
**maternal CNVs** (a maternal duplication on chr21 raises the fraction regardless of FF — visible in bins as a
local, ~50 % gain, independent of FF), **maternal malignancy** (multiple aneuploidies), **vanishing twin**.
Every high-risk result needs invasive confirmation (CVS, amniocentesis).

---

## 3. PGT-A: preimplantation genetic testing for aneuploidy

A trophectoderm biopsy (5–10 cells) from a blastocyst → **whole-genome amplification** (noisy, GC- and
locus-biased) → low-pass sequencing → copy number per chromosome (and segments ≥ ~10 Mb) against a euploid
reference.

- Whole-chromosome gain/loss → ratio ≈ 1.5 / 0.5 (exercise: chr16 CN 2.87, chr22 CN 0.99).
- **Intermediate values** (exercise: chr7 CN 2.38 for a 50 % mosaic) → mosaicism, or WGA noise. Mosaic embryos
  are reported in a separate category (e.g. low/high-level mosaic, PGDIS/ESHRE guidance) because some are
  transferred and result in healthy births.
- Haploidy/triploidy are invisible to ratios alone (all chromosomes scaled equally) → need SNP/allele
  information.
- PGT-M (monogenic) and PGT-SR (structural rearrangements) use **haplotyping** with parental (and sibling) SNPs
  because single-cell WGA has allele drop-out.

---

## 4. Interview questions

1. *Why does NIPT need GC correction?* → Library GC bias varies per sample and per run; chromosomes differ in GC
   (chr13 low, chr19/22 high) so the bias changes chromosome fractions more than a trisomy at low FF does.
2. *How would you estimate fetal fraction for a female fetus?* → Fragment-size or nucleosome-footprint models
   trained on male pregnancies (where chrY gives the truth); SNP-based methods in targeted assays.
3. *Z-score 3.4 on chr13 and FF 5 % — what next?* → Look at the bin-level profile (whole chromosome vs
   focal = maternal CNV), check QC (reads, GC curve, other chromosomes), compare FF with the expected z;
   report according to the validated decision rules, recommend confirmation.
4. *Why does PGT-A struggle with mosaicism?* → A 5-cell biopsy may not represent the inner cell mass; WGA noise
   creates intermediate values; thresholds are validated with cell-line mixtures.

---

## 5. Tools

| Task | Tools |
|---|---|
| NIPT trisomy / CNV | **WisecondorX**, NIPTeR (R), NIPTmer, Veriseq/vendor pipelines, PREFACE (FF) |
| Fetal fraction | SeqFF, PREFACE, chrY-based, fragment-size models |
| Low-pass CNV / PGT-A | QDNAseq (R), WisecondorX, CNVkit (`--method wgs`), vendor (BlueFuse, Ion Reporter) |
| Segmentation | DNAcopy (CBS), HMMcopy (chapter 24) |
| PGT-M haplotyping | karyomapping-like SNP haplotyping, custom phasing with parental genotypes |
