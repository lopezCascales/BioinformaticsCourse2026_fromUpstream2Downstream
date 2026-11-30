# 17 · CITE-seq: RNA + Surface Protein in the Same Cell

## Learning goals

- Explain how CITE-seq works (antibody-derived tags, ADTs) and what makes ADT counts different from RNA counts.
- Normalise ADTs with **CLR** (and know what Seurat's `margin` means) and with **dsb** (empty droplets + isotype controls).
- Demultiplex **hashtags (HTOs)** into samples, doublets and negatives.
- Combine RNA and protein for clustering and annotation (WNN, totalVI), and know when protein matters most.

---

## 1. The assay

Antibodies against surface proteins are conjugated to oligonucleotides carrying a PCR handle, an **antibody barcode** and a **poly-A tail**, so they are captured by the same beads as mRNA. Each cell then yields:

| Library | Content | Typical size |
|---|---|---|
| Gene expression (GEX) | mRNA UMIs | ~20,000 genes |
| **ADT** | antibody counts per cell | 10–200+ proteins (TotalSeq panels) |
| **HTO** (cell hashing) | sample hashtag counts | 2–12 hashtags |
| Isotype controls | non-binding antibodies of the same isotype | 2–4 |

**Why ADTs need their own normalisation:** proteins are abundant, so counts are high and less sparse than RNA. There is a large **ambient background** (free antibody in every droplet, visible in empty droplets), **non-specific binding** that scales with cell size/stickiness, and a panel of only a few dozen features, so "library size" is dominated by a few highly expressed proteins.

## 2. Normalisation

| Method | How | Caveats |
|---|---|---|
| **CLR, margin = 2** (Seurat, per **cell**) | log1p(x / geometric mean of that cell's ADTs) | sensitive to panel composition: a cell positive for many markers lowers the others |
| **CLR, margin = 1** (per **feature**) | log1p(x / geometric mean of that protein across cells) | depends on cell-type composition. This is the argument default of `NormalizeData(..., "CLR")`, while Seurat's multimodal vignettes (and Tommy's glossary) use margin = 2, so **always state the margin**. Tommy's Part 3 post walks through the implementation |
| **dsb** (Mulè et al. 2022) | (1) z-score each protein against **empty droplets**; (2) remove a per-cell technical component = mean of [background mean from a 2-component mixture, isotype controls] | needs the **raw/unfiltered** matrix (empty droplets); values = SDs above ambient |
| totalVI (scvi-tools) | probabilistic model of RNA + protein with background/foreground | GPU helpful; joint latent space |
| log1p, arcsinh (cytometry style) | simple | no ambient/technical correction |

In the exercise, dsb's technical component correlates with the simulated cell factor at r = 0.92. Negative cells sit at ~1–2 SD above empty droplets and positive cells far above. CD4 (dim on monocytes) is the hardest protein for every method.

## 3. Cell hashing (HTO) demultiplexing

1. CLR-normalise HTOs (margin = 1).
2. For each hashtag, model the **background** (Seurat `HTODemux`: k-means, then an NB fit on the low cluster; threshold = 99 % quantile).
3. Above threshold for 1 hashtag → **singlet** (sample assigned); ≥ 2 → **doublet** (cross-sample); 0 → **negative**.

Alternatives: `MULTIseqDemux`, `hashsolo` (scanpy), `demuxEM`, GMM-Demux. Combine with genetic demultiplexing (souporcell/vireo) when donors differ.

## 4. Using both modalities

- **Annotation:** proteins are the cytometry "ground truth" for immune cells (CD3/CD4/CD8, CD19, CD14/CD16, CD45RA/RO, CD56).
- **Clustering:** weighted nearest neighbours (**Seurat WNN**) learns per cell how much to trust RNA vs protein; **totalVI**/**MultiVI** learn a joint latent space; MOFA+ for factor analysis (chapter 21).
- **When protein matters most:** CD4 vs CD8 T cells, naive vs memory (CD45RA/RO), and activation markers with poor mRNA–protein correlation. In the exercise, RNA alone gives ARI = 0 between CD4 and CD8 T cells, and adding ADT gives 1.0.

## 5. QC specific to CITE-seq

- ADT library depth and fraction of reads in cells.
- Antibodies with no positive population (failed conjugate, or the epitope is absent in the tissue).
- **Ambient-dominated** antibodies (high in empty droplets).
- Isotype counts high in a subset of cells → sticky/dead cells.
- Titrate antibodies: over-staining raises background, under-staining loses positives.

## 6. Tools & alternatives

| Need | R | Python |
|---|---|---|
| Preprocessing | Cell Ranger (feature barcoding), CITE-seq-Count | alevin-fry / Salmon (`--features`), kb-python |
| CLR / dsb | Seurat `NormalizeData(normalization.method = "CLR", margin = 2)`, **dsb** | muon `prot.pp.clr`, `prot.pp.dsb` |
| HTO demux | Seurat `HTODemux`, `MULTIseqDemux` | `scanpy.external.pp.hashsolo`, demuxEM |
| Joint analysis | Seurat **WNN**, `MOFA2` | **totalVI** (scvi-tools), muon (MOFA+, WNN) |
| Containers | Seurat multi-assay, SCE `altExps` | **MuData** |

## 7. Exercises — `exercises/17_citeseq/`

`ex17_citeseq.py` / `.R` simulate 2,000 cells and 6,000 empty droplets with 8 proteins + 2 isotypes, an ambient profile, a per-cell technical factor, 3 hashtags (6 % doublets, 4 % negatives), and RNA where CD4 and CD8 T cells differ in only 3 weak genes.

1. Normalise ADTs with log1p, CLR margin 1, CLR margin 2 and **dsb by hand**; compare positive vs negative separation (d′) per protein.
2. **HTO demultiplexing** (CLR + background threshold): accuracy ~0.99 with a confusion table.
3. Clustering with RNA only, ADT only and RNA + ADT: only protein separates CD4 from CD8.

## Further reading

- Stoeckius et al. (2017) *Simultaneous epitope and transcriptome measurement in single cells* (CITE-seq). Nat Methods.
- Mulè, Martins & Tsang (2022) *Normalizing and denoising protein expression data from droplet-based single cell profiling* (dsb). Nat Commun.
- Hao et al. (2021) *Integrated analysis of multimodal single-cell data* (Seurat WNN). Cell.
- Gayoso et al. (2021) *Joint probabilistic modeling of single-cell multi-omic data with totalVI.* Nat Methods.
- Tommy Tang — CITE-seq series: [Part 2: From Alevin output to Seurat](https://divingintogeneticsandgenomics.com/post/cite-seq-downstream-analysis-from-alevin-output-to-seurat-visualization/), [Part 3: CLR normalization](https://divingintogeneticsandgenomics.com/post/details-in-centered-log-ratio-clr-normalization-for-cite-seq-protein-count-data/), [Part 4: dsb with empty droplets](https://divingintogeneticsandgenomics.com/post/part-4-cite-seq-normalization-using-empty-droplets-with-the-dsb-package/), and the [CITE-seq glossary entry](https://divingintogeneticsandgenomics.com/learn/glossary/cite-seq/)
