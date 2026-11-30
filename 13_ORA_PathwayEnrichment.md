# 13 · Over-Representation Analysis (ORA) and Pathway Databases

## Learning goals

- Compute an ORA p-value by hand (hypergeometric = one-sided Fisher exact test) and read the 2 × 2 table.
- Choose the **background (universe)** correctly, the most common source of false enrichment.
- Know the gene-set databases (GO, KEGG, Reactome, WikiPathways, MSigDB) and their quirks.
- Handle multiple testing, set-size limits, direction (up vs down), redundancy, and gene-length bias.
- Know when ORA is the wrong tool and GSEA (chapter 14) is better.

---

## 1. The test

Universe **N** genes, **n** of them "hits" (e.g. DE at padj < 0.05), a gene set with **K** members in the universe, **k** of which are hits.

|  | in set | not in set | total |
|---|---|---|---|
| hit | **k** | n − k | n |
| not hit | K − k | N − K − n + k | N − n |
| total | K | N − K | N |

**p = P(X ≥ k)** with X ~ Hypergeometric(N, K, n), which is the same as a one-sided Fisher exact test. Report also the **expected** overlap K·n/N and the **fold enrichment** k / expected, because a tiny p-value on a huge set with fold 1.2 is not biology.

## 2. The background (universe)

The universe must be the genes that **could have been hits**: genes tested (after filtering) in RNA-seq, genes on the array, genes targeted by the panel or screen, genes with a peak nearby in ChIP-seq.

Using the whole genome inflates every set whose genes are simply **expressed** in your tissue. In the exercise, all 20 "tissue" sets come out significant with the genome as background and **none** with the correct one.

Also restrict each gene set to the universe before counting (K = |set ∩ universe|).

## 3. Other biases and choices

| Issue | What happens | Fix |
|---|---|---|
| **Gene-length bias** (RNA-seq) | long genes get more reads and reach significance more easily, so "long-gene" sets look enriched | `goseq` (probability weighting function); or use GSEA on `stat` |
| Up and down mixed | opposite changes in one pathway dilute or mask it | run ORA for up and down separately, or use GSEA |
| Threshold choice | results depend on padj/LFC cut-offs | sensitivity check; GSEA avoids the threshold |
| **Set size limits** | tiny sets → unstable; huge sets ("biological process") → trivial | typical 10/15 – 500 |
| **Redundancy** | GO parent/child terms repeat the same genes | `simplify()` (clusterProfiler), REVIGO, enrichment maps, report representatives |
| Multiple testing | hundreds–thousands of tests | BH within a library; g:Profiler uses g:SCS |
| Identifier mismatch | symbols vs Ensembl vs Entrez; mouse vs human | map IDs explicitly (chapter 05); check how many genes mapped |
| Non-independence | genes in a pathway are correlated | interpret p-values as a ranking, not exact error rates |

## 4. Gene-set databases

| Database | Content | Notes |
|---|---|---|
| **Gene Ontology** (BP, MF, CC) | hierarchical terms; evidence codes | very redundant; IEA (electronic) annotations can be excluded |
| **KEGG** | metabolic and signalling pathways | licence restrictions for downloads |
| **Reactome** | curated reactions/pathways, hierarchical | open, well maintained |
| **WikiPathways** | community-curated pathways | open |
| **MSigDB** | collections: **H (Hallmark, 50 sets)**, C2 (curated: KEGG, Reactome…), C5 (GO), C7 (immunologic), C8 (cell types)… | Hallmarks reduce redundancy; good first choice |
| DisGeNET, HPO, OMIM, **PanelApp** | disease–gene / phenotype–gene sets | useful in clinical genetics |
| TF targets (DoRothEA/CollecTRI), ChEA | regulators | regulator activity: decoupler, VIPER |

Always record the **database version/date**: annotations change between releases.

## 5. Tools & alternatives

| Need | R | Python | Web |
|---|---|---|---|
| ORA (any gene sets) | `clusterProfiler::enricher`, `enrichGO`, `enrichKEGG`, `ReactomePA` | `gseapy.enrich` (offline), `gseapy.enrichr`, `gprofiler-official` | g:Profiler, Enrichr, DAVID, Metascape, WebGestalt |
| Length-bias correction | `goseq` | — | — |
| Gene sets | `msigdbr`, `org.*.eg.db`, `GO.db` | `gseapy.Msigdb`, GMT files | MSigDB download |
| Redundancy / plots | `clusterProfiler::simplify`, `enrichplot` (dotplot, emapplot, cnetplot) | `gseapy.dotplot`, `gseapy.enrichment_map` | REVIGO, Cytoscape EnrichmentMap |
| Regulators | `decoupleR`, `viper`, `RTN` | `decoupler` | ChEA3 |

## 6. Exercises — `exercises/13_ora/`

`ex13_ora.py` / `.R` simulate a 20,000-gene genome with 50 % expressed, 300 null sets, 20 "tissue" sets (all members expressed, no DE signal), 5 truly enriched sets and 1,500 DE genes. Then:

1. Compute ORA by hand and check hypergeometric = Fisher (2 × 2 table printed).
2. **Background:** genome → 25 significant (20 false "tissue" sets); expressed genes → only the 5 true sets.
3. Up and down separately.
4. Redundancy with a GO-like child term (Jaccard).
5. Python: same p-values as `gseapy.enrich` (correlation 1.0000).

## Further reading

- Khatri, Sirota & Butte (2012) *Ten years of pathway analysis: current approaches and outstanding challenges.* PLoS Comput Biol.
- Timmons, Szkop & Gallagher (2015) *Multiple sources of bias confound functional enrichment analysis of global -omics data.* Genome Biol.
- Young et al. (2010) *Gene ontology analysis for RNA-seq: accounting for selection bias* (goseq). Genome Biol.
- Wu et al. (2021) *clusterProfiler 4.0.* The Innovation.
- ngs101 — [Part 5: From DEGs to Pathways](https://ngs101.com/how-to-analyze-rnaseq-data-for-absolute-beginners-part-5-from-degs-to-pathways-best-practices/). It describes ORA (Fisher's exact / hypergeometric) and lists its limitations: it needs predefined cut-offs, treats all genes as equally important, and ignores the magnitude of expression change.
- Tommy Tang — [List columns for DESeq2 + GO enrichment](https://divingintogeneticsandgenomics.com/post/list-column-rnaseq/). Its `enrichGO` example passes an explicit `universe` of background genes.
