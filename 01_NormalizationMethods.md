# 01 · Downstream — From Raw Counts to Omics Analysis

---

## 1. Raw Counts ≠ Expression Levels

To compare gene expression, you must normalize. Here's how it works & why it matters.

## 2. Why Normalize?

- **Sequencing depth**
- **Gene length**
- **RNA composition**

Without correction, cross-sample comparisons are misleading.

## 3. 5 Key Normalization Methods

1. **CPM** — Counts Per Million
2. **TPM** — Transcripts Per Kilobase Million
3. **RPKM/FPKM** — Reads/Fragments Per Kilobase Million
4. **DESeq2** — Median of Ratios
5. **edgeR TMM** — Trimmed Mean of M-values

## 4. CPM: Counts Per Million

- ✔️ Adjusts for sequencing depth
- ✔️ Compare same gene across samples
- ❌ Not suitable for DE analysis

```r
cpm_counts <- edgeR::cpm(raw_counts)
```

## 5. TPM: The Better Within-Sample Method

Steps: **1) Rate by length → 2) Scale to TPM**

- ✔️ Depth + length
- ✔️ Within & across samples
- ❌ Not ideal for DE

## 6. Why RPKM/FPKM Is NOT Recommended

- → **Wrong order of operations** — normalizes library size first, then gene length — unlike TPM.
- → **Not cross-sample comparable** — normalized counts don't sum to the same total.

> ⚠️ Use TPM instead — it's the better alternative.

## 7. DESeq2 & edgeR TMM: Gold Standards for DE

| Method | Corrects for | Notes |
|---|---|---|
| **DESeq2 median of ratios** | Depth + RNA composition | Gold standard for between-sample DE analysis |
| **edgeR TMM** | Depth + RNA composition | Best when dealing with unequal RNA compositions |

```r
dds <- DESeq2::estimateSizeFactors(dds)
dge <- edgeR::calcNormFactors(dge, method = "TMM")
```

---

## 8. Other Normalization Methods — 16 Normalization Techniques

| Family | Techniques |
|---|---|
| **Scaling to a range** | Min-Max normalization · Max-Abs scaling · Hyperbolic tangent (tanh) normalization |
| **Scaling to a distribution** | Z-score normalization (standardization) · Robust scaling · Quantile transformation |
| **Scaling to a shape** | Log transformation · Square-root transformation · Square transformation · Exponential transformation |
| **Parametric scaling** | Power transformation (Box-Cox) · Yeo-Johnson transformation |
| **Normalization by vector norms** | L1 normalization · Unit vector normalization (L2) |
| **Miscellaneous** | Decimal scaling · Winsorization |

## 9. Normalized vs Standardized data

*Figure:* the original data (yellow block) is mapped to a small region either around [0, 1] (**normalized data**) or centred on 0 (**standardized data**).

## 10. Distributions of individual Atlantic salmon populations

*Figure:* density plots for ~60 populations.

We can see that the individual populations have different distributions but many of them are close to normal distribution on their own scale. This means that we can use standardization to scale the data.

Standardization is a scaling procedure defined as subtracting the mean from the original data and dividing by the standard deviation. This shifts the centre of the distribution to 0 and scales the standard deviation to 1. It is especially useful for data which are already normally distributed; in fact, the name of the procedure derives from the term *standard normal*. A normal distribution is defined by its mean and standard deviation, which means that given these two parameters you can draw the exact curve describing the distribution (this fact alone is one of the main reasons why the normal distribution is so popular — it is really easy to measure mean and standard deviation). *Standard normal* refers to a normal distribution with mean = 0 and standard deviation = 1.

## 11. Standardization vs Normalization (min-max)

| | **Standardization** | **Normalization (min-max)** |
|---|---|---|
| Transforms data to | mean = 0, SD = 1 | a fixed range, usually [0, 1] |
| Formula | $z = \dfrac{x - \mu}{\sigma}$ | $x' = \dfrac{x - \min}{\max - \min}$ |
| Best used in | Data with any range; distance/gradient algorithms (KNN, SVM, logistic regression…); normally distributed data | When a fixed range is needed; data with known min/max bounds; models like neural networks |
| Range | $(-\infty, +\infty)$ | $[0, 1]$ |
| Outliers | Less affected | Sensitive to outliers |

*Figure:* histograms of a normal and an exponential distribution before and after standardization — the shape does **not** change, only the centre and scale.

## 12. When to use normalization vs standardization

| Scenario | Use |
|---|---|
| You need to constrain the data within a specific **range** | Normalization |
| You want to maintain the original unit **interpretation** | Normalization |
| The distribution of the data is not necessarily **Gaussian** | Normalization |
| You need to compare features with **different units and scales** | Standardization |
| You want to reduce the impact of **outliers** | Standardization |

*(Source on slide: Big Data e-learning.)*

## 13. Log transformation and skewness

- **Left-skewed** distribution → log transform does **not** eliminate skewness ❌
- **Right-skewed** distribution → log transform **works** ✅
- Positively skewed residuals → *log transformation* → ~normal
- Negatively skewed residuals → *exponential transformation* → ~normal

## 14. Before vs after normalization (metabolomics example)

*Figure:* density and per-metabolite boxplots of raw intensity (very different scales) vs normalized intensity (all centred around 0 with comparable spread).

---

## Study notes

**Key formulas** (gene *i*, sample *j*, counts $c_{ij}$, length $L_i$ in kb):

- **CPM**: $\text{CPM}_{ij} = \dfrac{c_{ij}}{\sum_i c_{ij}} \times 10^6$
- **RPKM/FPKM**: $\dfrac{c_{ij}}{(\sum_i c_{ij}/10^6)\, L_i}$ — depth first, then length.
- **TPM**: $r_{ij} = c_{ij}/L_i$; $\text{TPM}_{ij} = \dfrac{r_{ij}}{\sum_i r_{ij}} \times 10^6$ — length first, then depth → every sample sums to 10⁶.
- **DESeq2 (median of ratios)**: for each gene, the geometric mean across samples; the size factor of sample *j* is the median of $c_{ij}/\text{geomean}_i$ (genes with no zeros only).
- **TMM**: pick a reference sample, compute log-ratios (M) and abundances (A), trim the extremes (30 % of M, 5 % of A by default) and take a weighted mean of the rest.

**Points worth knowing:**

- DESeq2 and edgeR **take raw counts**: never give them CPM or TPM. Normalization enters as an *offset* / size factor inside the negative binomial model.
- "Standardization reduces the impact of outliers" (table on slide 12) is debatable: the mean and standard deviation are also pulled by outliers. If outliers are a concern, use **robust scaling** (median and IQR) or winsorization.
- For visualization (PCA, heatmaps) of RNA-seq, use DESeq2's `vst()` or `rlog()`, or `log2(CPM + 1)`, not raw counts.
- Exercises: `exercises/01_normalization/`.
