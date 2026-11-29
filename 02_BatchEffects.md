# 02 · Batch Effects

## Learning goals

- Tell technical (batch) variation apart from biological variation.
- Detect a batch effect with PCA, clustering and a numeric score.
- Know the three ways to deal with it — **model it**, **correct it**, or **accept you can't** — and when each applies.
- Recognise a **confounded** design, where no method can rescue the experiment.

---

## 1. What is a batch effect?

A batch effect is systematic, non-biological variation shared by samples processed together: same day, same RNA extraction kit, same operator, same flow cell, same sequencing run, same 10x chip.

| Source | Typical symptom |
|---|---|
| Library prep date / operator | Samples cluster by date on PCA |
| Sequencing run / lane | Depth, GC content or quality differ by run |
| Reagent lot | Shift in a subset of genes (e.g. GC-rich) |
| Sample collection site (multi-centre) | Strong PC1/PC2 separation by centre |
| Different platforms (array vs RNA-seq, short vs long reads) | Different dynamic range and gene coverage (see chapter 08) |

A batch effect is usually **gene-specific** (different shift per gene) and can affect both the **mean** (location) and the **variance** (scale).

## 2. Design first: balanced vs confounded

```
Balanced (recoverable)          Confounded (NOT recoverable)
            Batch1  Batch2                  Batch1  Batch2
Control       3       3         Control       6       0
Treated       3       3         Treated       0       6
```

- **Balanced:** every condition appears in every batch → batch and condition can be estimated separately.
- **Confounded:** batch = condition → the effect you see is *batch + biology* and they cannot be separated. **No algorithm fixes this.** The only fix is a new experiment (or a replication batch).
- **Partially confounded:** unequal but overlapping → estimable, with less power; check that the design matrix is full rank.

> Rule: randomise samples across batches *before* the experiment, and record batch variables in the metadata (chapter 03).

## 3. Detecting batch effects

1. **PCA coloured by batch and by condition** — if PC1 follows batch, you have a problem.
2. **Hierarchical clustering / sample-correlation heatmap** — samples grouping by date rather than condition.
3. **Variance partitioning** — how much of each PC is explained by batch (R², η²) — e.g. PVCA, `variancePartition` (R).
4. **Silhouette score by batch** — close to 1 = samples separate by batch; close to 0 = well mixed.
5. **Single-cell metrics** — kBET, LISI (iLISI for batch mixing, cLISI for cell-type separation), scIB benchmark metrics.

## 4. Strategies

### 4.1 Model it (preferred for differential testing)

Put batch in the statistical model:

```r
design <- ~ batch + condition          # DESeq2 / edgeR / limma
```

The test for `condition` is then *adjusted for batch*. The data are not modified. This is the correct approach for differential expression.

### 4.2 Correct the data (for visualisation, clustering, ML)

| Method | Input | Idea |
|---|---|---|
| `limma::removeBatchEffect` | log-expression | Fits a linear model and subtracts the batch coefficients. **For plots only**, not before DE. |
| **ComBat** (`sva`) | log-expression / arrays | Empirical Bayes: shrinks per-gene location and scale adjustments across genes. |
| **ComBat-seq** (`sva`) | raw counts | Negative-binomial version; returns adjusted integer counts. |
| **SVA** (`sva`), **RUVSeq** | counts / log | For *unknown* batches: estimates hidden factors (surrogate variables) or uses control genes. |
| `sc.pp.combat` (scanpy) | log-expression | Python ComBat. |
| `pycombat` / `inmoose` | log / counts | Python ComBat and ComBat-seq. |

**Always protect the biology:** tell the method about the condition (`mod = model.matrix(~condition)` in ComBat, `design=` in `removeBatchEffect`, `covariates=` in `sc.pp.combat`). If you don't, part of the condition signal is removed together with the batch.

### 4.3 Single-cell integration

Single-cell data usually needs integration across samples/donors/chemistries:

| Method | Modifies | Language |
|---|---|---|
| **Harmony** | PCA embedding | R (`harmony`), Python (`harmonypy`) |
| **scVI / scANVI** | latent space (deep generative model) | Python (`scvi-tools`) |
| **BBKNN** | neighbour graph | Python |
| **Seurat CCA / RPCA integration** | anchors → corrected matrix | R |
| **Scanorama**, **fastMNN** (`batchelor`) | embedding / matrix | Python / R |

Integrated embeddings are for clustering and visualisation. For **differential expression between conditions in single-cell**, use **pseudobulk** raw counts with batch/donor in the model (chapter 16).

## 5. Pitfalls

- **Correcting, then testing as if the data were raw.** After ComBat the degrees of freedom are already used; p-values become overconfident. Prefer modelling batch in DE.
- **Correcting a confounded design** removes the biology too (exercise part 3).
- **Over-correction in single-cell**: real cell types present in only one sample get merged. Check marker genes and cLISI, not only batch mixing.
- **Batch hidden in a "biological" variable**: e.g. all patients from hospital A are older. Look at the metadata cross-tabulations (`table(batch, condition)`).

## 6. Tools & alternatives

| Task | R | Python | Other |
|---|---|---|---|
| Detect (PCA, variance) | `prcomp`, `PCAtools`, `variancePartition` | `scikit-learn` PCA, `scanpy.pl.pca` | MultiQC (sample-level QC) |
| Model batch in DE | `DESeq2`, `edgeR`, `limma` (`~batch + condition`) | `pydeseq2` (`design="~batch + condition"`), `statsmodels` | — |
| Correct known batch | `sva::ComBat`, `sva::ComBat_seq`, `limma::removeBatchEffect` | `scanpy.pp.combat`, `inmoose`, `pycombat` | — |
| Unknown batch | `sva::sva`, `RUVSeq` | `inmoose` | — |
| Single-cell integration | `harmony`, `Seurat`, `batchelor` | `harmonypy`, `scvi-tools`, `bbknn`, `scanorama` | — |
| Integration benchmarks | `kBET` | `scib`, `scib-metrics` | — |

## 7. Exercises — `exercises/02_batch/`

`ex02_batch.py` and `ex02_batch.R` simulate 1,000 genes × 12 samples (2 batches × 2 conditions, 100 truly changed genes) and work through:

1. **Detect:** PCA and silhouette-by-batch; how much of PC1 is explained by batch vs condition.
2. **Model vs ignore:** a t-test ignoring batch vs a linear model `~ batch + condition`: true positives and false positives at FDR 5 %.
3. **Correct for plots:** subtract the batch coefficient while protecting the condition (what `removeBatchEffect` does); silhouette after correction. Python also runs `scanpy.pp.combat`.
4. **Confounded design:** batch = condition; see why correction destroys the signal.

## Further reading

- Leek et al. (2010) *Tackling the widespread and critical impact of batch effects in high-throughput data.* Nat Rev Genet.
- Johnson, Li & Rabinovic (2007) *Adjusting batch effects in microarray expression data using empirical Bayes methods* (ComBat). Biostatistics.
- Zhang, Parmigiani & Johnson (2020) *ComBat-seq.* NAR Genom Bioinform.
- Luecken et al. (2022) *Benchmarking atlas-level data integration in single-cell genomics.* Nat Methods.
- Tommy Tang — [Batch Effect: To Correct or Not for Bulk RNA-seq Data](https://divingintogeneticsandgenomics.com/post/batch-effect-correct-or-not-bulk-rnaseq/)
- Tommy Tang — [How CCA alignment and cell label transfer work in Seurat](https://divingintogeneticsandgenomics.com/post/cca-alignment/)
