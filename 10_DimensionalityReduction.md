# 10 · Dimensionality Reduction

## Learning goals

- Explain PCA as an **SVD of the centred matrix**: scores, loadings, variance explained.
- Know why you **log-transform** and sometimes **scale** before PCA, and what goes wrong if you don't.
- Choose the number of PCs (scree/elbow, parallel analysis, cumulative variance).
- Use t-SNE and UMAP correctly: what they preserve (local neighbourhoods), what they **don't** (global distances, cluster sizes, densities), and how their parameters change the picture.
- Measure embedding quality instead of trusting your eyes (trustworthiness, neighbour preservation).

---

## 1. PCA in one paragraph

Centre each feature (gene) to mean 0, then find orthogonal directions of maximum variance. With the centred matrix **X** (samples × genes), the SVD **X = U S Vᵀ** gives:

| Object | Meaning |
|---|---|
| **Scores** `U S` | coordinates of each sample on the PCs (what you plot) |
| **Loadings** `V` | contribution of each gene to each PC (what drives the separation) |
| **Variance explained** `S² / Σ S²` | fraction of total variance on each PC |

PCA is **linear**, deterministic, and distances in PC space approximate the original Euclidean distances. That makes it the right tool for QC (outliers, batch, chapter 02) and the input for most non-linear methods.

## 2. Preprocessing decides the result

| Choice | Effect |
|---|---|
| **No log** on counts | PC1 = the few most highly expressed genes (variance ∝ mean for counts) |
| **log2(x+1)** / `vst` / `rlog` (DESeq2) | stabilises variance so many genes contribute |
| **Scale** each gene to unit variance | every gene counts equally, including noisy low-expressed genes. Common for heterogeneous features (clinical + omics); for RNA-seq usually **not** scaled, or only on highly variable genes |
| **Feature selection** (top 500–2000 variable genes / HVGs) | removes noise dimensions; standard in single-cell |
| Batch / library size not removed | PC1 tracks batch or depth (check `cor(PC1, log(libsize))`) |

## 3. How many PCs?

- **Scree plot / elbow**: where the variance curve flattens.
- **Cumulative variance** (e.g. 80 %), which is rarely meaningful for omics.
- **Parallel analysis**: permute each gene independently, redo PCA, and keep the PCs whose variance exceeds the permuted ones. Objective, and implemented in the exercise.
- Single-cell: 10–50 PCs are typical; check the elbow and that the downstream clustering is stable.

## 4. Non-linear embeddings

| Method | Preserves | Key parameters | Caveats |
|---|---|---|---|
| **MDS / PCoA** | given distance matrix (any metric, e.g. Bray-Curtis in microbiome) | distance | classical MDS on Euclidean = PCA |
| **t-SNE** | local neighbourhoods | **perplexity** (≈ number of neighbours, 5–50), PCA initialisation, learning rate ≈ n/12 | cluster sizes and between-cluster distances are meaningless; random seed matters |
| **UMAP** | local + some global structure | **n_neighbors** (local vs global), **min_dist** (packing), metric | same caveats as t-SNE, only somewhat milder; don't cluster on UMAP coordinates |
| **PHATE**, diffusion maps | continuous trajectories / transitions | k, t (diffusion time) | good for development/differentiation |
| **NMF**, **ICA** | parts-based / independent sources (non-negative programs) | rank k | interpretable gene programs |
| Autoencoders, **scVI** latent space | non-linear, models counts and batch | architecture | needs care; chapter 16 |

> Chari & Pachter (2023) showed that 2-D embeddings of single-cell data distort distances substantially. **Use UMAP/t-SNE to look, not to measure**: compute distances, clusters and statistics in PC (or latent) space.

## 5. Checking an embedding

- **Trustworthiness** (scikit-learn): are the neighbours in 2-D also neighbours in high-D?
- **k-NN preservation**: fraction of each point's k nearest neighbours kept.
- **Distance correlation**: Spearman between high-D and 2-D pairwise distances (global structure).
- Re-run with different seeds and parameters: real structure persists, artefacts move.

## 6. Tools & alternatives

| Task | Python | R |
|---|---|---|
| PCA | `sklearn.decomposition.PCA`, `TruncatedSVD` (sparse), `scanpy.pp.pca` | `prcomp`, `irlba::prcomp_irlba` (large), `PCAtools`, `FactoMineR` |
| MDS / PCoA | `sklearn.manifold.MDS`, `skbio` | `cmdscale`, `vegan::metaMDS` |
| t-SNE | `openTSNE` (recommended), `sklearn.manifold.TSNE` | `Rtsne` |
| UMAP | `umap-learn`, `scanpy.tl.umap` | `uwot`, Seurat `RunUMAP` |
| PHATE / diffusion | `phate`, `scanpy.tl.diffmap` | `phateR`, `destiny` |
| NMF / ICA | `sklearn.decomposition.NMF`, `FastICA` | `NMF`, `RcppML`, `fastICA` |
| Quality metrics | `sklearn.manifold.trustworthiness` | `dreval`, custom |

## 7. Exercises — `exercises/10_dimred/`

`ex10_dimred.py` / `.R` simulate 300 samples × 2,000 genes with 3 groups, one continuous gradient and a library-size effect, then:

1. PCA by **SVD by hand** vs the library function: same variance explained, and scores equal up to sign.
2. The preprocessing trap: raw counts vs log vs log + scaling. Which genes dominate PC1?
3. **Parallel analysis** to choose the number of PCs.
4. Top loadings: which genes drive PC1/PC2 (they should be the simulated group genes).
5. t-SNE and UMAP (Python) at several perplexities / `n_neighbors`; trustworthiness and k-NN preservation; Spearman of distances to show global distortion. R: classical MDS, and t-SNE/UMAP only if `Rtsne`/`uwot` are installed.

## Further reading

- Tommy Tang — [PCA in action](https://divingintogeneticsandgenomics.com/post/pca-in-action/) (prcomp vs SVD; why genomics matrices must be transposed first)
- Tommy Tang — [permutation test for PCA components](https://divingintogeneticsandgenomics.com/post/permute-test-for-pca-components/) (the idea behind the parallel analysis in the exercise)
- Tommy Tang — [Understanding prcomp() center and scale Arguments for Single-Cell RNA-seq PCA](https://divingintogeneticsandgenomics.com/post/understanding-prcomp-center-scale-arguments/)
- Tommy Tang — [Matrix Factorization for single-cell RNAseq data](https://divingintogeneticsandgenomics.com/post/matrix-factorization-for-single-cell-rnaseq-data/) and [PCA analysis on scATACseq data](https://divingintogeneticsandgenomics.com/post/pca-scatac/) (PC1 often tracks sequencing depth)
- Tommy Tang — [How PCA projection and cell label transfer work in Seurat](https://divingintogeneticsandgenomics.com/post/pca-projection/)
- Kobak & Berens (2019) *The art of using t-SNE for single-cell transcriptomics.* Nat Commun.
- McInnes, Healy & Melville (2018) *UMAP.* arXiv:1802.03426.
- Chari & Pachter (2023) *The specious art of single-cell genomics.* PLoS Comput Biol.
- Lever, Krzywinski & Altman (2017) *Principal component analysis* (Points of Significance). Nat Methods.
