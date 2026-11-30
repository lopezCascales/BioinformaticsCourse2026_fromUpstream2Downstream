# 14 · Gene Set Enrichment Analysis (GSEA)

## Learning goals

- Compute the GSEA **enrichment score** (weighted running sum) and the **leading edge** by hand.
- Explain the two permutation schemes (phenotype vs gene-set) and when each is used.
- Understand **NES** and the **GSEA FDR**, and why BH on nominal p-values is not the same thing.
- Choose the ranking metric (Wald `stat`, signed −log10 p, shrunken LFC) and know why plain LFC is risky.
- Know the relatives: fgsea, camera/roast, GSVA/ssGSEA/AUCell, decoupler.

---

## 1. Why GSEA

ORA needs a cut-off and ignores everything below it. Many biological responses are **coordinated small shifts** across dozens or hundreds of genes, and few of those genes reach significance individually. GSEA uses the **whole ranked list**: is the set concentrated at the top (up-regulated) or the bottom (down-regulated)?

In the exercise, a 200-gene set shifted by −0.6 SD has only 4 genes past |stat| > 2.58, so ORA gives p = 0.33. GSEA finds it at FDR ≈ 0.

## 2. The enrichment score

Walk down the ranked list (top = most up):
- at a **hit** (gene in the set): step up by |r_i|^p / Σ_hits |r|^p (weighted, p = 1 by default)
- at a **miss**: step down by 1 / (N − n_set)

**ES** = the maximum deviation from 0 of this running sum (signed). **Leading edge** = the hits before the peak (for ES > 0) or after it (ES < 0): the core genes that drive the signal. With p = 0 the score is the classic Kolmogorov–Smirnov statistic.

## 3. Significance

| Step | GSEA method |
|---|---|
| Null distribution | **Phenotype permutation** (shuffle sample labels; keeps gene–gene correlation; needs ≥ ~7 samples per group) or **gene-set permutation** (random gene sets of the same size; used for **preranked** GSEA) |
| Nominal p | fraction of same-sign null ES at least as extreme; resolution limited to ~1/(number of permutations) |
| **NES** | ES / mean of the same-sign null ES, which makes sets of different sizes comparable |
| **FDR q** | compares each observed NES with the **pooled null NES of all sets**: (fraction of null NES ≥ NES\*) / (fraction of observed NES ≥ NES\*) |

The GSEA authors suggest FDR < 0.25 for exploratory work with phenotype permutation; for preranked/gene-set permutation use a stricter cut-off (e.g. 0.05). **fgsea**'s multilevel method computes very small p-values accurately and then applies BH.

In the exercise, BH on nominal p-values (1,000 permutations) can't go below ~0.23, so it calls nothing, while the pooled-null FDR gives ≈ 0, just like gseapy.

## 4. The ranking metric

| Metric | Verdict |
|---|---|
| DESeq2/limma **Wald / t statistic** (`stat`) | **recommended**: direction × evidence, stable |
| sign(LFC) × −log10(p) | fine fallback (cap p at a tiny value; ties) |
| **shrunken** LFC (apeglm/ashr) | OK |
| raw (unshrunken) LFC | noisy for low-count genes, which then dominate the top/bottom of the list |
| padj | **no**: loses direction, many ties |

Rank **all** tested genes (never a thresholded list), with one value per gene (resolve duplicate symbols first).

## 5. Relatives and variants

| Method | Type | Use |
|---|---|---|
| **fgsea** (R), **gseapy.prerank** (Python), GSEA desktop/Java | preranked GSEA | the standard |
| **camera** (limma) | competitive test accounting for inter-gene correlation | small designs; avoids correlation-driven false positives |
| **roast / fry** (limma) | self-contained ("is anything in this set changing?") | targeted questions |
| **GSVA**, **ssGSEA**, singscore, **AUCell** (single-cell), `scanpy.tl.score_genes` | per-sample / per-cell scores | then test the scores with a linear model |
| **decoupler** (R/Python) | footprint methods for TF/pathway **activity** (with PROGENy, CollecTRI) | regulator activity |
| PADOG, SPIA, ROntoTools | topology-aware pathway analysis | when the network structure matters |

**Competitive** ("are genes in the set more changed than genes outside?") vs **self-contained** ("are genes in the set changed at all?"): standard GSEA and ORA are competitive.

## 6. Tools & alternatives

| Need | R | Python |
|---|---|---|
| Preranked GSEA | `fgsea`, `clusterProfiler::GSEA`, `gseGO`, `gseKEGG` | `gseapy.prerank`, `blitzgsea` |
| Phenotype-permutation GSEA | GSEA Java, `clusterProfiler` | `gseapy.gsea` |
| Gene sets | `msigdbr` | `gseapy.Msigdb`, GMT files |
| Per-sample scores | `GSVA`, `singscore`, `AUCell` | `gseapy.ssgsea`, `decoupler` |
| Plots | `enrichplot::gseaplot2`, `ridgeplot`, `fgsea::plotEnrichment` | `gseapy.gseaplot`, `gseapy.dotplot` |

## 7. Exercises — `exercises/14_gsea/`

`ex14_gsea.py` / `.R` build a ranked list of 10,000 genes with 200 null sets, one **STRONG_UP** set (30 of 80 genes shifted +4 SD) and one **BROAD_DOWN** set (all 200 genes shifted −0.6 SD). Then:

1. Compute the running sum, ES and leading edge by hand.
2. Gene-set permutation → nominal p, NES, BH vs **GSEA pooled-null FDR**.
3. Compare with ORA: STRONG_UP is found by both; BROAD_DOWN **only by GSEA**.
4. Python: same NES as `gseapy.prerank` (r = 1.000) and the same FDR; R: optional `fgsea`.

## Further reading

- Subramanian et al. (2005) *Gene set enrichment analysis.* PNAS.
- Korotkevich et al. (2021) *Fast gene set enrichment analysis* (fgsea). bioRxiv.
- Wu & Smyth (2012) *Camera: a competitive gene set test accounting for inter-gene correlation.* NAR.
- Hänzelmann, Castelo & Guinney (2013) *GSVA.* BMC Bioinformatics.
- Badia-i-Mompel et al. (2022) *decoupleR.* Bioinform Adv.
- Tommy Tang — [Log fold change shrinkage](https://divingintogeneticsandgenomics.com/learn/glossary/lfc-shrinkage/). It explains why unshrunken LFC makes a poor GSEA ranking: in the DESeq2 paper's Bottomly benchmark, only 21 of the top 100 genes agree between independent sample splits with unshrunken LFC, versus 81 with shrunken LFC.
- Tommy Tang — [How to test if two distributions are different](https://divingintogeneticsandgenomics.com/post/how-to-test-if-two-distributions-are-different/), on the KS statistic behind GSEA.
- ngs101 — [Part 5: From DEGs to Pathways](https://ngs101.com/how-to-analyze-rnaseq-data-for-absolute-beginners-part-5-from-degs-to-pathways-best-practices/) (ORA and GSEA with clusterProfiler).
