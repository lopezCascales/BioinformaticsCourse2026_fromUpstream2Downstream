# Bioinformatics Course — Notes and Exercises

| Chapter | Notes | Exercises |
|---|---|---|
| 00 · Introduction (matrices, `purrr::map`, the reality of analysis) | `00_Introduction.md` | `exercises/00_intro/` |
| 01 · Normalization methods (CPM, TPM, RPKM, DESeq2, TMM, scaling) | `01_NormalizationMethods.md` | `exercises/01_normalization/` |
| 03 · Metadata | `03_Metadata.md` | `exercises/03_metadata/` |
| 04 · Interview preparation (formats, robust parsing, meaningful numbers) | `04_InterviewPrep.md` | `exercises/04_interview/` |

Each exercise folder has equivalent `.R` and `.py` scripts. Chapters 00–03 use simulated data (nothing to download); chapter 04 uses the small, deliberately broken files in `data/`. Every script ends with a **YOUR TURN** section.

```bash
Rscript exercises/01_normalization/ex01_normalization.R
python  exercises/01_normalization/ex01_normalization.py
```

Packages: R → `purrr` (optional: `edgeR`, `DESeq2`). Python → `numpy`, `pandas`, `scikit-learn`.
