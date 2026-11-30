# 16 · Single-Cell RNA-seq Analysis

## Learning goals

- Run the standard workflow (QC → normalisation → HVG → PCA → graph → clustering → UMAP → markers → annotation) and know the decision at each step.
- Use **AnnData** (Python) / Seurat & SingleCellExperiment (R) and keep raw counts separate from normalised data.
- Detect damaged cells, doublets and ambient RNA, with **data-driven** (MAD) thresholds.
- Compare conditions correctly: **pseudobulk per donor** for DE and **per-donor proportions** for composition. Cell-level tests are pseudoreplication.
- Know integration, reference mapping, trajectories and cell–cell communication at the level of "what it answers and its main caveat".

---

## 1. Data structures

| | AnnData (scanpy) | Seurat (R) | SingleCellExperiment (R/Bioc) |
|---|---|---|---|
| Matrix | `X` (cells × genes), `layers["counts"]` | assays RNA/ADT; layers `counts`, `data`, `scale.data` | `assay(sce, "counts")`, `logcounts` |
| Cell metadata | `obs` | `meta.data` | `colData` |
| Gene metadata | `var` | feature metadata | `rowData` |
| Embeddings | `obsm["X_pca"]`, `obsm["X_umap"]` | `reductions` | `reducedDims` |
| Graphs | `obsp["connectivities"]` | `graphs` | — |
| Multimodal | **MuData** (`muon`) | multiple assays | `altExps` |

**Keep raw counts** (`layers["counts"]`). In scanpy `.raw` is often a log-normalised snapshot, not counts. Convert between ecosystems with `zellkonverter`, `SeuratDisk`, `anndata2ri` or `schard`.

## 2. Quality control

| Metric | Low-quality signal | Notes |
|---|---|---|
| total UMIs (`total_counts` / `nCount_RNA`) | very low (empty/damaged) or very high (doublet) | per-sample thresholds |
| genes detected (`n_genes_by_counts` / `nFeature_RNA`) | very low | — |
| **% mitochondrial** | high = damaged/dying cell (cytoplasmic RNA leaked) | tissue-dependent: higher in muscle, heart, kidney; nuclei should have ~0 |
| % ribosomal, % haemoglobin | context-dependent | RBC contamination |
| doublet score | high | scDblFinder / scrublet, **per sample/lane** |
| ambient profile | marker genes "everywhere" | SoupX / CellBender before clustering |

Prefer **MAD-based thresholds** per sample (e.g. > 3–5 MADs from the median on log scale) over fixed numbers copied from a tutorial. Thresholds that are too strict remove real cell types (e.g. small neutrophils, high-MT cardiomyocytes).

## 3. Normalisation and features

| Method | Idea | Use |
|---|---|---|
| **LogNormalize** / `normalize_total` + `log1p` | scale to 10⁴ counts, then log(1+x) | default; fine for clustering/visualisation |
| scran pooling (`computeSumFactors`) | deconvolution size factors | heterogeneous library sizes |
| **SCTransform** / analytic **Pearson residuals** | regularised NB GLM; residuals as normalised values | strong depth effects |
| HVG selection | 2,000–3,000 genes (`seurat_v3` uses counts; `seurat`/`cell_ranger` use log data) | reduces noise |
| Scaling | z-score per gene (cap at 10) before PCA | optional; regressing covariates can remove biology |

## 4. Structure: PCA → graph → clusters → embedding

PCA on HVGs (10–50 PCs), k-NN graph (k = 10–30) in PC space, **Leiden** clustering (resolution is a choice; chapter 11), **UMAP** for display only (chapter 10).

> **Clusters dominated by one donor or sample** mean the clusters are tracking donor/batch effects, not cell types. In the exercise, 12 of 15 Leiden clusters are > 60 % one donor. Integrate (Harmony, scVI, Seurat RPCA, chapter 02), then re-cluster.

## 5. Markers and annotation

- **Markers**: Wilcoxon (`rank_genes_groups`, `FindAllMarkers`), with log fold change and % of cells expressing. These are *exploratory*, because the clusters come from the same data (double dipping, chapter 11).
- **Annotation**:
  - manual: canonical markers (CD3E T, MS4A1 B, CD14/LYZ monocytes, NKG7/GNLY NK, PPBP platelets…), marker-set scores
  - automated: **CellTypist**, **SingleR**, **Azimuth**/Seurat reference mapping, **scANVI**, scArches
  - always check with markers and the tissue's expected composition. Label at the right granularity.

## 6. Comparing conditions (the most common error)

Cells from one donor share genetics, handling and environment, so **they are not independent replicates**.

| Question | Wrong | Right |
|---|---|---|
| Which genes change with treatment in monocytes? | Wilcoxon on 1,000 cells (ctrl vs stim) | **Pseudobulk**: sum raw counts per donor (× cell type), then DESeq2/edgeR/limma with donors as replicates (`~ condition` or `~ donor_pair + condition`). Alternatives: mixed models (`NEBULA`, `MAST` + random effect, `muscat`, `dreamlet`) |
| Does the proportion of monocytes change? | χ² test on cell counts | per-donor proportions: **propeller** (`speckle`), **scCODA**, `sccomp`; neighbourhood-level: **Milo** |

The exercise: cell-level Wilcoxon gives **821 false positives** (Python) / **650** (R); pseudobulk gives **2**.

## 7. Beyond clusters

| Analysis | Tools | Caveat |
|---|---|---|
| Trajectories / pseudotime | Slingshot, Monocle3, PAGA, Palantir, diffusion pseudotime | assumes continuity; root choice |
| RNA velocity | scVelo, velocyto | needs spliced/unspliced counts; often unreliable — validate |
| Cell–cell communication | CellChat, LIANA, NicheNet, CellPhoneDB | ligand–receptor co-expression ≠ signalling |
| Gene regulatory networks | SCENIC / pySCENIC | motif databases; stochastic |
| Gene programs | NMF, cNMF, Hotspot | choose k |
| Copy-number in tumours | inferCNV, CopyKAT, Numbat | needs normal reference cells |

## 8. Tools & alternatives

| Step | Python | R |
|---|---|---|
| Containers | **AnnData**, MuData | Seurat, SingleCellExperiment |
| Full workflow | **scanpy**, rapids-singlecell (GPU) | **Seurat**, OSCA/Bioconductor (`scater`, `scran`, `bluster`) |
| QC / doublets / ambient | scanpy QC, scrublet, CellBender | scater, scDblFinder, SoupX, DecontX |
| Normalisation | `normalize_total`, Pearson residuals | `SCTransform`, `scran`, `sctransform` |
| Integration | scVI, Harmony (harmonypy), BBKNN, Scanorama | Harmony, Seurat (CCA/RPCA), fastMNN |
| Annotation | CellTypist, scANVI, decoupler | SingleR, Azimuth, scType |
| Pseudobulk DE | `sc.get.aggregate` + PyDESeq2, decoupler | `AggregateExpression` + DESeq2, muscat, dreamlet |
| Composition | scCODA, pertpy (Milo) | speckle/propeller, miloR, sccomp |

## 9. Exercises — `exercises/16_sc_analysis/`

`ex16_scanpy.py` simulates 3,744 cells from 6 donors (3 ctrl, 3 stim) × 4 cell types with donor effects, 5 % damaged cells, 4 % doublets, and a stimulation effect on 40 genes only in monocytes. It then runs, in AnnData/scanpy:

1. **MAD QC** per donor (recall of damaged cells 1.00, healthy cells removed 0.5 %).
2. **scrublet** per donor (recall/precision vs truth).
3. Normalise → HVG (batch-aware) → PCA → neighbours → **Leiden** → UMAP. ARI vs truth, plus the donor-dominated clusters warning.
4. Markers (Wilcoxon) and annotation by marker-set scores (accuracy 0.99).
5. **DE monocytes stim vs ctrl**: cell-level Wilcoxon (821 FP) vs **pseudobulk DESeq2** (2 FP).
6. Per-donor proportions.
7. Write/read `.h5ad` (gzip, backed mode).

`ex16_pseudobulk.R` repeats the QC and pseudoreplication lesson in base R (quasi-Poisson GLM on pseudobulk), with the Seurat workflow as a commented reference.

## Further reading

- Luecken & Theis (2019) *Current best practices in single-cell RNA-seq analysis: a tutorial.* Mol Syst Biol.
- Heumos et al. (2023) *Best practices for single-cell analysis across modalities.* Nat Rev Genet. (and the online *sc-best-practices* book)
- Squair et al. (2021) *Confronting false discoveries in single-cell differential expression.* Nat Commun.
- Crowell et al. (2020) *muscat detects subpopulation-specific state transitions.* Nat Commun.
- Phipson et al. (2022) *propeller: testing for differences in cell type proportions.* Bioinformatics.
- Tommy Tang — [Single-Cell RNA-seq sanity checks and pitfalls](https://divingintogeneticsandgenomics.com/learn/guides/assay/scrna-seq/), [How to Choose a Normalization Method in scRNA-seq](https://divingintogeneticsandgenomics.com/learn/guides/normalization-choice-in-scrna-seq/) (feed pseudobulk raw counts, not log-normalised values, to DE), [How to Tell If You Overclustered](https://divingintogeneticsandgenomics.com/learn/guides/overclustering-in-scrna-seq/)
- ngs101 — scRNA-seq beginner's guide: [Part 2 QC & filtering](https://ngs101.com/how-to-analyze-single-cell-rna-seq-data-complete-beginners-guide-part-2-quality-control-and-cell-filtering/) (EmptyDrops → SoupX → scDblFinder → QC), [Part 3 Integration & clustering](https://ngs101.com/how-to-analyze-single-cell-rna-seq-data-complete-beginners-guide-part-3-integration-and-clustering/), [Part 5 Cell-type DE & proportions](https://ngs101.com/single-cell-rna-seq-beginners-guide-part-5-cell-type-specific-differential-expression-proportion-testing-and-functional-pathway-analysis/), [Part 6 Seurat vs SingleCellExperiment objects](https://ngs101.com/how-to-analyze-single-cell-rna-seq-data-complete-beginners-guide-part-6-understanding-seurat-and-singlecellexperiment-objects/)
