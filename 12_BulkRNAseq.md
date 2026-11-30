# 12 · Bulk RNA-seq: from FASTQ to Differential Expression

## Learning goals

- Describe the pipeline (QC → alignment or pseudo-alignment → counts → DE) and the decisions at each step.
- Explain the **negative binomial GLM**: size factors, dispersion, design matrix, Wald and likelihood-ratio tests.
- Understand **why dispersion shrinkage** exists (the R exercise shows what happens without it).
- Write design formulas for batches, paired samples and interactions, and choose the right contrast.
- Read diagnostics: PCA, p-value histogram, MA/volcano plots, independent filtering, LFC shrinkage.

---

## 1. Pipeline

```
FASTQ ─► FastQC/fastp ─► STAR (genome) + featureCounts/Salmon ─► gene counts ─► DESeq2/edgeR/limma ─► enrichment
                     └─► Salmon/kallisto (transcriptome, fast) ─► tximport ─┘
```

| Decision | Options | Notes |
|---|---|---|
| Quantification | **STAR + featureCounts** (genome BAM: QC, IGV, splicing, variants) · **Salmon/kallisto** (fast, handles multi-mapping, transcript level) | Use one route for all samples. nf-core/rnaseq runs STAR + Salmon by default |
| Strandedness | unstranded / forward / **reverse** (dUTP, most kits) | Wrong setting loses most counts; check with Salmon `-l A` or RSeQC `infer_experiment.py` |
| Gene vs transcript level | gene for DE; transcript for DTU/isoforms (chapter on splicing) | `tximport` aggregates transcripts → genes with length offsets |
| Annotation | GENCODE/Ensembl release **matching the genome build** | Record the release |
| Input to DE | **raw counts** (or tximport estimated counts + offsets) | Never TPM/FPKM/log-normalised (chapter 01) |

## 2. The model

For gene *g*, sample *j*: **K_gj ~ NB(μ_gj, α_g)**, with **μ_gj = s_j · q_gj** and **log2 q_gj = X_j β_g**.

| Piece | Meaning |
|---|---|
| **s_j** size factor | median-of-ratios (DESeq2) / TMM (edgeR); corrects depth and composition |
| **α_g** dispersion | Var = μ + α μ²; extra-Poisson biological variability. Large for low-count genes |
| **X** design matrix | from the formula, e.g. `~ batch + condition` |
| **β_g** coefficients | log2 fold changes for each term (vs reference level) |

**Dispersion shrinkage (empirical Bayes):** with 3–6 replicates per group, the gene-wise estimate of α is very noisy and **biased low**. DESeq2 fits a trend α(mean) across all genes and shrinks each gene towards it; edgeR does the same with weighted likelihood; limma-voom models the mean–variance trend with precision weights. Without this, false positives explode: in the R exercise, per-gene `glm.nb` gives an observed FDR of 37 % at a nominal 5 %.

**Tests:**
- **Wald** (default): is one coefficient (one contrast) zero?
- **LRT**: does a full model fit better than a reduced one? Use it for several levels at once (time course, "any difference among 4 groups"), or for an interaction.

## 3. Design formulas

| Situation | Formula | Contrast |
|---|---|---|
| Two groups | `~ condition` | `c("condition", "treat", "ctrl")` (numerator first) |
| Known batch | `~ batch + condition` | same: condition **adjusted** for batch |
| Paired samples (same patient before/after) | `~ patient + condition` | within-patient change |
| Two factors + interaction | `~ genotype + treatment + genotype:treatment` | the interaction term = "does the treatment effect differ by genotype?" |
| Continuous covariate | `~ age + condition` (scale age) | — |
| Many groups | `~ group`, then pairwise contrasts, or LRT vs `~ 1` | — |

Set the **reference level** explicitly (`relevel()` / `ref_level`). Check that the design is full rank; if `patient` is nested in `condition`, use the DESeq2 vignette's "group-specific individual" trick or limma `duplicateCorrelation`.

## 4. Diagnostics before believing a list

| Check | Healthy | Red flag |
|---|---|---|
| **PCA on VST/rlog** | replicates group together; condition on PC1/PC2 | separation by batch/date/RNA quality; one outlier sample |
| Sample distance heatmap | blocks by condition | swapped labels |
| Size factors | 0.5–2 range | extreme → failed library |
| Dispersion plot | estimates scatter around a decreasing trend | trend flat/odd → wrong input (TPM, normalised data) |
| **p-value histogram** | flat + spike near 0 | U-shape / hump → model misspecification, hidden batch |
| MA plot | DE genes spread over the expression range | fold changes driven only by low counts |
| Independent filtering | DESeq2 removes low-mean genes to maximise discoveries | — |
| Cook's distance | few outliers flagged | many → bad sample |

**LFC shrinkage** (`lfcShrink` with apeglm/ashr; `lfc_shrink` in PyDESeq2) pulls noisy fold changes of low-count genes towards 0. Use shrunken LFCs for ranking and plots; the p-values still come from the test. To test "|LFC| > 1" use `lfcThreshold`/`lfc_null` (a proper test) rather than filtering after the fact.

## 5. Interpreting results

| Column | Meaning |
|---|---|
| `baseMean` | mean of normalised counts |
| `log2FoldChange` | effect size (numerator vs denominator) |
| `lfcSE`, `stat` | standard error and Wald statistic (`stat` is a great ranking metric for GSEA, chapter 14) |
| `pvalue`, `padj` | raw and BH-adjusted p-values; `padj = NA` → filtered (low counts) or outlier |

FDR 5 % means: among the genes you call significant, about 5 % are expected to be false positives. It is not a per-gene error rate.

## 6. Tools & alternatives

| Step | R | Python | CLI / pipelines |
|---|---|---|---|
| End-to-end | — | — | **nf-core/rnaseq**, RNA-seq Snakemake workflows |
| Alignment / quantification | `Rsubread` | — | STAR, HISAT2, Salmon, kallisto, featureCounts, HTSeq |
| Import | `tximport`, `tximeta` | `pytximport` | — |
| DE | **DESeq2**, **edgeR** (QL F-test), **limma-voom**, `glmmTMB` / `dream` (mixed models, `variancePartition`) | **PyDESeq2**, `statsmodels` GLM | — |
| LFC shrinkage | `apeglm`, `ashr` | PyDESeq2 `lfc_shrink` | — |
| Transformations | `vst`, `rlog`, `voom` | PyDESeq2 `vst` | — |
| Plots | `EnhancedVolcano`, `pheatmap`, `ComplexHeatmap`, `PCAtools` | matplotlib, seaborn | — |
| QC | `RSeQC`, `Qualimap` | MultiQC | — |

DESeq2 vs limma-voom: both are valid. DESeq2 is excellent at small n; limma-voom is fast, flexible with complex designs/mixed models and robust at larger n.

## 7. Exercises — `exercises/12_bulk_rnaseq/`

`ex12_bulk_rnaseq.py` (PyDESeq2) simulates 5,000 genes × 12 samples (2 conditions × 2 batches × 3 replicates), 500 true DE genes, a dispersion trend and random size factors, then:

1. Pre-filters low counts.
2. Compares `~ batch + condition` vs `~ condition`: power and **observed FDR vs truth**.
3. Diagnostics: size factors (r = 1.00 vs truth), dispersion by expression level, p-value histogram.
4. **LFC shrinkage:** RMSE vs true LFC falls for low-count genes (0.47 → 0.28).
5. Reproduces one gene's result with a `statsmodels` NB GLM + offset (same LFC as PyDESeq2).
6. VST + PCA, volcano counts; writes `deseq2_results.csv` for chapters 13–14.

`ex12_bulk_rnaseq.R` builds the same analysis from **median-of-ratios + `MASS::glm.nb` per gene** and shows why gene-wise dispersions without shrinkage give an observed FDR of ~37 %. If installed, it also runs DESeq2 and limma-voom.

## Further reading

- Love, Huber & Anders (2014) *Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2.* Genome Biol.
- Law et al. (2014) *voom: precision weights unlock linear model analysis tools for RNA-seq read counts.* Genome Biol.
- Soneson, Love & Robinson (2015) *Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences* (tximport). F1000Research.
- Tommy Tang — [DESeq2 vs limma-voom: Which One Should You Use?](https://divingintogeneticsandgenomics.com/learn/compare/deseq2-vs-limma-voom/), [Why You Must Not Use TPM for Differential Expression](https://divingintogeneticsandgenomics.com/learn/guides/tpm-vs-counts-for-de-in-bulk-rna-seq/), [Multiple Testing and FDR in Bulk RNA-seq](https://divingintogeneticsandgenomics.com/learn/guides/multiple-testing-fdr-in-bulk-rna-seq/), [Log Transformation of Counts](https://divingintogeneticsandgenomics.com/learn/guides/log-of-zero-counts-in-bulk-rna-seq/), [List columns for many DESeq2 comparisons](https://divingintogeneticsandgenomics.com/post/list-column-rnaseq/)
- ngs101 — [Part 3: From Count Table to DEGs](https://ngs101.com/how-to-analyze-rnaseq-data-for-absolute-beginners-part-3-from-count-table-to-degs-best-practices/), [Part 20: Comparing limma, DESeq2 and edgeR](https://ngs101.com/how-to-analyze-rnaseq-data-for-absolute-beginners-part-20-comparing-limma-deseq2-and-edger-in-differential-expression-analysis/), [Part 21: Batch effects & covariates](https://ngs101.com/how-to-analyze-rnaseq-data-for-absolute-beginners-21-a-comprehensive-guide-to-batch-effects-covariates-adjustment/), [nf-core/rnaseq on HPC](https://ngs101.com/how-to-set-up-a-bulk-rna-seq-pipeline-on-an-hpc-cluster-a-complete-beginners-guide-to-nextflow-and-nf-core-rnaseq/)
