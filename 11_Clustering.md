# 11 · Clustering

## Learning goals

- Know the main families (partitioning, hierarchical, model-based, density-based, graph-based) and the **shape assumptions** each one makes.
- Choose the number of clusters with several criteria, and understand that **none is infallible**.
- Evaluate clusters against labels (ARI, NMI) and without labels (silhouette, **stability**).
- Remember that **every algorithm returns clusters, even from noise**: a cluster is a hypothesis, not a discovery.

---

## 1. Families

| Family | Algorithm | Assumes | Need to set | Good for |
|---|---|---|---|---|
| Partitioning | **k-means** | spherical, similar-size clusters | k | fast baseline; bulk samples, PCs |
| | k-medoids (PAM) | any distance; robust to outliers | k | small data, non-Euclidean distances |
| Hierarchical | **Ward.D2**, complete, average, single linkage | linkage-dependent: Ward ≈ compact; single → **chaining** | cut height or k | heatmaps, dendrograms, bulk RNA-seq samples |
| Model-based | **Gaussian mixture** (`mclust`, sklearn) | Gaussian components (with covariance shapes) | k via **BIC** | elliptical clusters, soft assignments |
| Density | **DBSCAN**, **HDBSCAN** | dense regions separated by sparse ones | eps/minPts (DBSCAN), min_cluster_size | arbitrary shapes, labels noise points (−1) |
| Graph | **Louvain / Leiden** on a k-NN / SNN graph | community structure in the graph | k neighbours, **resolution** | single-cell standard (Seurat, Scanpy) |
| Consensus | ConsensusClusterPlus, SC3 | — | k range | stability assessment |

> In R, `hclust(method = "ward.D")` is **not** Ward's criterion on Euclidean distances; use `"ward.D2"`.

## 2. How many clusters?

| Criterion | Idea | Caveat |
|---|---|---|
| **Elbow** (within-cluster sum of squares) | diminishing returns | the elbow is often vague |
| **Silhouette** | cohesion vs separation (−1…1) | favours compact, round clusters |
| **Gap statistic** | WSS vs a null reference distribution | can overestimate with unequal variances (in the R exercise it picks 7 instead of 4) |
| **BIC** (mixtures) | likelihood penalised by parameters | depends on the covariance model |
| **Resolution sweep** (graph) | how clusters split as resolution grows (clustree) | biology decides the "right" granularity |
| **Stability** (bootstrap/subsample ARI) | real clusters survive perturbation | the most honest check |

## 3. Evaluation

- **With truth labels:** ARI (chance-corrected; 0 = random, 1 = perfect), NMI, purity.
- **Without labels:** silhouette, stability across subsamples/seeds/parameters, marker genes that make biological sense (single-cell), separation in *held-out* features.
- **Avoid double dipping:** testing for differential expression between clusters found *from the same data* gives inflated p-values. That's fine to describe clusters, not to "prove" they exist (see Neufeld et al. 2022, count splitting).

## 4. Practical recipe (omics)

1. Normalise, log, select variable features (chapter 01, 10).
2. Cluster in **PC space** (10–50 PCs), not on the raw matrix and not on UMAP coordinates.
3. Try two different algorithms and a range of k / resolution.
4. Check stability and marker genes; merge clusters with no distinguishing markers.
5. Report parameters (k, resolution, number of PCs, seed).

## 5. Tools & alternatives

| Task | Python | R |
|---|---|---|
| k-means / hierarchical | `sklearn.cluster.KMeans`, `scipy.cluster.hierarchy` | `kmeans`, `hclust`, `cluster::pam`, `fastcluster` |
| Mixtures | `sklearn.mixture.GaussianMixture` | `mclust` |
| Density | `sklearn.cluster.DBSCAN`, `HDBSCAN` | `dbscan::dbscan`, `dbscan::hdbscan` |
| Graph (single-cell) | `scanpy.tl.leiden` (igraph/leidenalg) | `Seurat::FindClusters`, `igraph::cluster_leiden`, `bluster` |
| Number of clusters | silhouette, `gap-statistic` | `cluster::clusGap`, `NbClust`, `clustree` |
| Consensus / stability | custom bootstraps | `ConsensusClusterPlus`, `SC3`, `bluster::bootstrapStability` |
| Metrics | `sklearn.metrics` (ARI, NMI, silhouette) | `mclust::adjustedRandIndex`, `aricode` |

## 6. Exercises — `exercises/11_clustering/`

`ex11_clustering.py` / `.R` simulate 810 "cells" in 10-D PC space: 4 groups of unequal size (400/150/60/200), different spread, one elongated. Then:

1. k-means for k = 2…7: inertia, silhouette, ARI (R also runs the gap statistic).
2. Compare k-means, 4 hierarchical linkages, GMM/Mclust (k by BIC), DBSCAN/HDBSCAN and **Leiden** at 3 resolutions, on the same data. Single linkage fails by chaining; a high Leiden resolution over-splits.
3. Clusters in **pure noise**: k-means still returns 4, and Leiden finds 8–11.
4. **Stability:** subsample 80 % repeatedly. The true k gives ARI ≈ 1.0, over-clustering ≈ 0.65 and noise ≈ 0.35.

## Further reading

- Tommy Tang — [How to Tell If You Overclustered in Single-Cell RNA-seq](https://divingintogeneticsandgenomics.com/learn/guides/overclustering-in-scrna-seq/) and the glossary entry [Clustering resolution](https://divingintogeneticsandgenomics.com/learn/glossary/clustering-resolution/). His rule: choose the lowest resolution at which every cluster has nameable markers **and** contains cells from more than one sample/donor.
- Tommy Tang — [Fine tune the best clustering resolution for scRNAseq data: trying out callback](https://divingintogeneticsandgenomics.com/post/fine-tune-the-best-clustering-resolution-for-scrnaseq-data-trying-out-callback/) (knockoff calibration against over-clustering)
- Tommy Tang — [scRNA-seq clustering significance test: an unsolvable problem?](https://divingintogeneticsandgenomics.com/post/scrnaseq-clustering-significant-test-an-unsolvable-problem/) (scSHC)
- Tommy Tang — [clustering scATACseq data: the TF-IDF way](https://divingintogeneticsandgenomics.com/post/clustering-scatacseq-data-the-tf-idf-way/)
- Traag, Waltman & van Eck (2019) *From Louvain to Leiden: guaranteeing well-connected communities.* Sci Rep.
- Kiselev, Andrews & Hemberg (2019) *Challenges in unsupervised clustering of single-cell RNA-seq data.* Nat Rev Genet.
- Neufeld et al. (2022) *Inference after latent variable estimation for single-cell RNA sequencing data.* Biostatistics.
- Altman & Krzywinski (2017) *Clustering* (Points of Significance). Nat Methods.
