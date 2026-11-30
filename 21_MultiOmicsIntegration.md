# 21 · Multi-Omics Integration

## Learning goals

- Choose an integration strategy from the **question** (shared programs? subtypes? a predictive signature?) and the **sample correspondence** (same samples or not).
- Understand why naive concatenation fails (**the biggest view dominates**) and how block scaling / factor models fix it.
- Read a **variance-explained-per-view** table (MOFA) to tell shared from view-specific factors.
- Recognise overfitting in CCA/PLS when features ≫ samples, and validate on held-out data.
- Know the main methods (MOFA2, mixOmics/DIABLO, SNF, iCluster, WNN, totalVI/MultiVI, GLUE) and their assumptions.

---

## 1. Start with the question

| Question | Approach | Methods |
|---|---|---|
| What sources of variation are **shared** across omics, and which are omic-specific? | unsupervised factor models | **MOFA2/MOFA+**, MFA, JIVE, iNMF (LIGER) |
| Are there **patient subtypes** supported by several omics? | similarity fusion / joint clustering | **SNF**, NEMO (partial data), iClusterPlus, CIMLR |
| Which **multi-omic signature** predicts an outcome? | supervised multi-block | **DIABLO** (mixOmics), multi-block PLS, stacked ML with nested CV |
| How do two omics **co-vary**? | correlation | CCA, rCCA, sparse CCA (`PMA`), sPLS |
| Single-cell, same cells (Multiome, CITE-seq) | joint embedding | **Seurat WNN**, **MOFA+**, totalVI, MultiVI |
| Single-cell, different cells / different assays | diagonal integration | **GLUE**, Seurat bridge integration, MultiMAP |

| Correspondence | Meaning |
|---|---|
| **Vertical** (paired) | the same samples measured with several omics |
| **Horizontal** | the same omic across batches/studies (chapter 02) |
| **Diagonal / mosaic** | different samples, or only partly overlapping |

| Timing | Idea | Pros / cons |
|---|---|---|
| Early | concatenate features | simple; **dominated by large/high-variance views**; scaling decides the answer |
| Intermediate | joint latent space (factors, networks) | most methods above |
| Late | analyse each omic, then combine results/predictions | robust; misses joint signal |

## 2. Preprocessing per view (before any integration)

- Normalise each omic with its own best practice: RNA → VST/log-CPM; methylation → **M-values** (logit of β) for statistics; proteomics → log intensities with missing-value handling; mutations → binary/gene-level.
- Filter to informative features (top variable) **within** each view.
- **Scale views**, not only features. In MFA each block is divided by its first singular value; MOFA learns per-view noise; for concatenation divide by √(number of features) or by the first singular value.
- Correct or model batch **per view**; a batch shared by all omics can become a "shared factor".

## 3. Reading a factor model (MOFA-style)

| Pattern in "variance explained per factor × view" | Interpretation |
|---|---|
| A factor with variance in **several** views | shared biological axis (e.g. subtype, immune infiltration) |
| A factor in **one** view | view-specific signal (or a technical artefact in that assay) |
| A factor correlating with batch / sex / purity | technical or known covariate: annotate it, don't over-interpret |

Then interpret factors through their **weights** (top features per view → enrichment, chapters 13–14) and their **scores** (association with clinical covariates).

## 4. Pitfalls

| Pitfall | Symptom | Fix |
|---|---|---|
| View imbalance | the 20,000-gene RNA view dominates a 100-protein view | block scaling, factor models with per-view likelihoods |
| **Overfitting** (p ≫ n) | CCA/PLS gives r ≈ 1 on any data | dimension reduction first, regularisation (rCCA, sparse), **held-out evaluation**, nested CV for supervised models |
| Missing views | complete-case analysis throws away samples | MOFA2 (missing views natively), NEMO, imputation with care |
| Batch shared across omics | "shared factor" = processing date | model/correct per view, check factor–batch association |
| Mismatched samples | swapped IDs between omics | check genotype concordance (DNA vs RNA SNPs), sex markers |
| Clusters that always appear | spectral clustering returns k clusters for any k | stability, survival/clinical validation, replication |

## 5. Tools & alternatives

| Method | R | Python |
|---|---|---|
| Factor analysis | **MOFA2**, `FactoMineR::MFA`, `r.jive` | **mofapy2**, muon (MOFA+) |
| Supervised multi-block | **mixOmics** (DIABLO, sPLS, rCCA, MINT) | `mbpls`, scikit-learn PLS + stacking |
| Similarity fusion | **SNFtool**, NEMO | `snfpy` |
| Joint clustering | iClusterPlus, CIMLR | — |
| CCA variants | `cancor`, `PMA` (sparse CCA), `CCA` | `sklearn.cross_decomposition.CCA` |
| Single-cell multimodal | Seurat WNN, Signac (+ ATAC) | totalVI, MultiVI, **GLUE** (`scglue`), muon |
| Containers | `MultiAssayExperiment` | **MuData** |

## 6. Exercises — `exercises/21_multiomics/`

`ex21_multiomics.py` / `.R` simulate 150 samples × RNA (3,000 features), protein (100) and methylation (1,000, converted β → M-values), with 4 known factors: F1 = subtype (shared by all), F2 shared by RNA + methylation, F3 **RNA-only and strong**, F4 protein-only. Then:

1. **Naive concatenation**: PC1 is the RNA-only factor F3 (|cor| = 1.0), and subtype ARI = 0.
2. **Block scaling (MFA)**: factor 1 = the shared subtype factor (|cor| 0.97–0.99), ARI ≈ 1.
3. **Variance explained per factor × view** (MOFA-style table).
4. **CCA overfitting**: all 100 proteins → r = 1.00 in training but ~0 on held-out samples; 10 protein PCs → 0.96–0.97 held-out.
5. **Late integration**: per-view similarity networks, fused (SNF-like cross-diffusion) and spectrally clustered. The fused network beats the RNA view (and in R, every single view).
6. Missing views: how many samples a complete-case analysis loses.

## Further reading

- Argelaguet et al. (2018, 2020) *Multi-Omics Factor Analysis* / *MOFA+.* Mol Syst Biol / Genome Biol.
- Singh et al. (2019) *DIABLO: an integrative approach for identifying key molecular drivers from multi-omics assays.* Bioinformatics.
- Wang et al. (2014) *Similarity network fusion for aggregating data types on a genomic scale.* Nat Methods.
- Cao & Gao (2022) *Multi-omics single-cell data integration and regulatory inference with graph-linked embedding* (GLUE). Nat Biotechnol.
- Tommy Tang — [Multi-Omics Integration Strategy and Deep Diving into MOFA2](https://divingintogeneticsandgenomics.com/post/multiomics-mofa2/). The best strategy depends on three things: the biological question, the data type, and the objective of the analysis.
- Tommy Tang — [multi-omics data integration: a case study with transcriptomics and genomics mutation data](https://divingintogeneticsandgenomics.com/post/multi-omics-data-integration-a-case-study-with-transcriptomics-and-genomics-mutation-data/) (DepMap). It notes that MOFA+ can handle samples missing some omics, and that methods such as GLUE work on unpaired data.
- Tommy Tang — [Multi-omics integration (glossary)](https://divingintogeneticsandgenomics.com/learn/glossary/multi-omics-integration/) and the talk [Multiomics Integration: Methods and Caveats](https://divingintogeneticsandgenomics.com/talk/2026-sapa-multiomics-integration-webinar/)
