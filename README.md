# Bioinformatics Course — Notes and Exercises

Each chapter is a Markdown file with the explanation, a **Tools & alternatives** table and further reading (including Tommy Tang's *Diving into Genetics and Genomics* posts, the crazyhottommy GitHub notes and ngs101 tutorials). Each exercise folder has equivalent **Python** and **R** scripts that run on simulated or small synthetic data (nothing to download) and end with a **YOUR TURN** section. Where a step needs Bioconductor (DESeq2, limma, sva, GenomicRanges…), the R script has an optional block that only runs if the package is installed.

## Chapters

| # | Chapter | Exercises | Status |
|---|---|---|---|
| 00 | Introduction (matrices, `purrr::map`, the reality of analysis) | `exercises/00_intro/` | ✅ |
| 01 | Normalization methods (CPM, TPM, RPKM, DESeq2, TMM, scaling) | `exercises/01_normalization/` | ✅ |
| 02 | Batch effects (detect, model, correct, confounded designs) | `exercises/02_batch/` | ✅ |
| 03 | Metadata | `exercises/03_metadata/` | ✅ |
| 04 | Interview preparation (formats, robust parsing, meaningful numbers) | `exercises/04_interview/` | ✅ |
| 05 | Processing files and tables (joins, ID mapping, wide/long, CLI) | `exercises/05_tables/` | ✅ |
| 06 | Quality control (FastQC, trimming, alignment QC, sex check) | `exercises/06_qc/` | ✅ |
| 07 | Short vs long reads: understanding the reads | `exercises/07_reads/` | ✅ |
| 08 | Same experiment, different sequencers | `exercises/08_sequencers/` | ✅ |
| 09 | Coordinates (0- vs 1-based), CIGAR, intervals, VCF normalisation | `exercises/09_coordinates/` | ✅ |
| 10 | Dimensionality reduction (PCA/SVD, parallel analysis, t-SNE/UMAP) | `exercises/10_dimred/` | ✅ |
| 11 | Clustering (k-means, hierarchical, GMM, HDBSCAN, Leiden, stability) | `exercises/11_clustering/` | ✅ |
| 12 | Bulk RNA-seq (NB GLM, DESeq2 shrinkage, VST) | `exercises/12_bulk_rnaseq/` | ✅ |
| 13 | Over-representation (pathway) enrichment and the background | `exercises/13_ora/` | ✅ |
| 14 | GSEA (ES, NES, permutation FDR) | `exercises/14_gsea/` | ✅ |
| 15 | Single-cell technologies (droplets, barcodes, UMIs, doublets) | `exercises/15_sc_technologies/` | ✅ |
| 16 | Single-cell analysis (scanpy workflow, pseudobulk) | `exercises/16_sc_analysis/` | ✅ |
| 17 | CITE-seq (CLR, dsb, HTO demultiplexing) | `exercises/17_citeseq/` | ✅ |
| 18 | DNA methylation (bisulfite, β vs M, DMRs) | `exercises/18_methylation/` | ✅ |
| 19 | Chromatin accessibility (ATAC-seq QC, Tn5 shift, peaks) | `exercises/19_atac/` | ✅ |
| 20 | Genomic binding (ChIP-seq, CUT&RUN, input, FRiP, motifs) | `exercises/20_binding/` | ✅ |
| 21 | Multi-omics integration (MFA, MOFA-style, CCA, SNF) | `exercises/21_multiomics/` | ✅ |
| 22 | Sort or hash? Data structures and optimisation | `exercises/22_sort_vs_hash/` | ✅ |
| 23 | Germline variant calling and clinical interpretation (ACMG) | `exercises/23_variants/` | ✅ |
| 24 | CNVs and structural variants | `exercises/24_cnv/` | ✅ |
| 25 | Pipelines, reproducibility and software quality | `exercises/25_pipelines/` | ✅ |
| 26 | Practising the 40-minute coding exercise (16 timed problems P1–P16) | `exercises/26_coding/` | ✅ |
| 27 | Diagnostic validation (ISO 15189/17025, GIAB benchmarking, LoD, sample identity, change control) | `exercises/27_validation/` | ✅ |
| 28 | Relational databases and SQL (schema, joins, in-house AF, indexes, transactions) | `exercises/28_sql/` | ✅ |
| 29 | Somatic oncology & haematology (VAF/purity, LoD, FFPE, TMB, fusions, IG/TCR clonality) | `exercises/29_somatic/` | ✅ |
| 30 | Fertility: NIPT (GC correction, z/NCV, fetal fraction, PPV) and PGT-A | `exercises/30_nipt_pgt/` | ✅ |
| 31 | Clinical microbiology (MinHash species ID, MLST/cgMLST outbreaks, AMR, SARS-CoV-2 QC) | `exercises/31_microbiology/` | ✅ |
| 32 | Unix cluster: defensive bash, SLURM arrays, job efficiency, sysadmin | `exercises/32_cluster/` | ✅ |
| 33 | Job ad → chapters map, STAR stories, presentation, coding strategy, last-week plan | — | ✅ |
| 34 | Interview question bank with model answers (coding, statistics, NGS, clinical/behavioural) | `exercises/34_questions/` + P13–P16 | ✅ |

## Running the exercises

```bash
cd exercises/23_variants
python ex23_trio_variants.py
Rscript ex23_trio_variants.R
```

Run each script from inside its folder (some write a `data/` subfolder). Chapter 25 has unit tests: `python -m pytest -q test_panel_coverage.py`. Chapter 32 has bash scripts: `bash ex32_bash.sh`.

**Python:** numpy, pandas, scipy, scikit-learn, statsmodels, pysam; optional scanpy/anndata, pydeseq2, gseapy, deepTools, umap-learn, hdbscan.
**R:** base R + data.table, cluster (CRAN); optional Bioconductor packages as noted in each script.

## Suggested order before the UZ Brussel interview (8 Dec)

**33 and 34 first**, then 27 → 23 → 24 → 29 → 30 → 32 → 25 → 28 → 31 → 26 (timed) → 06 → 09 → 22 → 04 → 05, then 12 → 13/14 → 02 → 07/08 → 20 → 16/17 → the rest.

Some R scripts read data written by their Python twin (06, 26/P11): run the `.py` first.
