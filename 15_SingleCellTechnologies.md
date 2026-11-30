# 15 · Single-Cell Technologies

## Learning goals

- Compare the main single-cell platforms (droplet, plate, combinatorial indexing, fixed RNA, nuclei) and know what each one measures.
- Explain **cell barcodes, UMIs, whitelists, ambient RNA, empty droplets, doublets, saturation**: the vocabulary of every QC report.
- Know the feature-barcoding extensions: CITE-seq (chapter 17), cell hashing, CRISPR screens (Perturb-seq), VDJ, multiome, spatial.
- Implement the core preprocessing logic (barcode correction, UMI collapsing, cell calling).

---

## 1. Platforms

| Platform | Examples | Coverage | Throughput | Strengths / limits |
|---|---|---|---|---|
| **Droplet, 3′ or 5′ tag** | 10x Chromium 3′/5′, Drop-seq, inDrop | 3′ (or 5′) end + UMI | 10³–10⁵ cells/run | standard; no isoforms; dropouts; 5′ is compatible with VDJ |
| **Fixed RNA / probe-based** | 10x Flex | probe hybridisation | very high, multiplexed | works on fixed/FFPE samples; only probed genes |
| **Plate, full-length** | **Smart-seq2/3**, FLASH-seq | full transcript (Smart-seq3 + UMI) | 10²–10³ | isoforms, SNVs, high sensitivity; costly per cell |
| **Combinatorial indexing** | sci-RNA-seq, SPLiT-seq / Parse | 3′ | 10⁵–10⁶ | no special instrument; fixed cells |
| **Single-nucleus (snRNA-seq)** | any of the above on nuclei | nuclear RNA (more introns) | — | frozen tissue, neurons, adipocytes; count introns (pre-mRNA reference) |
| **Multiome** | 10x Multiome (RNA + ATAC same nucleus) | — | — | links accessibility to expression (chapters 19, 21) |
| **Spatial** | Visium/Visium HD (spots/bins), Xenium, MERFISH, CosMx (imaging) | — | — | tissue context; spot data needs deconvolution |
| **Long-read single-cell** | MAS-Iso-seq, ONT + 10x | full-length isoforms | — | isoforms per cell type |

## 2. Anatomy of a 10x 3′ read pair

```
Read 1: [16 bp cell barcode][12 bp UMI][polyT...]       Read 2: cDNA (gene)        + i7/i5 sample index
```

| Concept | Meaning | Typical QC |
|---|---|---|
| **Cell barcode** | identifies the droplet/bead; must be on the **whitelist** (correct 1 mismatch) | % valid barcodes > 90 % |
| **UMI** | identifies the original molecule; collapses PCR duplicates | reads per UMI; UMI errors merged (directional) |
| **Empty droplets** | droplets with only **ambient RNA** (from lysed cells) | barcode-rank "knee" plot; **EmptyDrops** |
| **Ambient RNA** | free RNA added to every droplet | SoupX, CellBender, DecontX; high in tissues with lysis |
| **Doublets/multiplets** | 2+ cells in one droplet; Poisson loading; ~0.8 % per 1,000 recovered cells (10x guide) | scDblFinder, scrublet, DoubletFinder; hashing |
| **Sequencing saturation** | 1 − unique molecules / reads | > 50–70 % before deeper sequencing gains little |
| **Median genes/UMIs per cell** | sensitivity | depends on cell type (neutrophils low) |
| **Reads mapped confidently to transcriptome** | library/reference quality | low → wrong reference, gDNA |

## 3. Feature barcoding and multiplexing

| Technique | Adds | Used for |
|---|---|---|
| **CITE-seq / TotalSeq ADTs** | antibody-derived tags → surface protein per cell | immunophenotyping (chapter 17) |
| **Cell hashing (HTOs)**, MULTI-seq, CellPlex | sample barcodes | pool samples in one lane, detect cross-sample doublets |
| **Genetic demultiplexing** | natural SNPs | `demuxlet`, `souporcell`, `vireo`, `Freemuxlet`: pool donors without hashing |
| **Perturb-seq / CROP-seq** | sgRNA capture | CRISPR screen readout per cell |
| **VDJ** | TCR/BCR full-length | clonotypes (5′ kit) |

## 4. Choosing a design

- **Biological replicates are donors/animals, not cells.** Plan ≥ 3 per condition for differential analysis (pseudobulk, chapter 16).
- Pool samples with hashing or genetic demultiplexing to avoid confounding condition with lane/chip.
- Fresh vs fixed vs frozen nuclei: decide by sample logistics and cell types (e.g. neurons → nuclei).
- Target cells and depth: rare populations need more cells; depth ~20–50k reads/cell is common for 3′ GEX.

## 5. Tools & alternatives

| Step | Main | Alternatives |
|---|---|---|
| FASTQ → count matrix | **Cell Ranger** | **STARsolo**, **alevin-fry** (salmon), kallisto \| bustools (kb-python), zUMIs (plate) |
| Empty droplets | EmptyDrops (`DropletUtils`), Cell Ranger cell calling | CellBender (also removes ambient) |
| Ambient RNA | SoupX, CellBender | DecontX (`celda`) |
| Doublets | scDblFinder (R), scrublet (Python) | DoubletFinder, solo (scvi-tools) |
| Demultiplexing | `HTODemux`/`MULTIseqDemux` (Seurat), `hashsolo` (scanpy) | demuxlet, souporcell, vireo |
| UMI tools | umi_tools | fgbio (bulk UMIs) |
| Data containers | AnnData `.h5ad` (Python), Seurat / SingleCellExperiment (R) | MuData (multimodal) |

## 6. Exercises — `exercises/15_sc_technologies/`

`ex15_droplets.py` / `.R` simulate reads from cells and empty droplets (ambient molecules), with PCR copies and sequencing errors, then implement:

1. **Barcode correction** against a whitelist (hash of all 1-mismatch neighbours; ambiguous → discarded).
2. **UMI collapsing** (unique UMIs, then umi_tools-style directional merging of 1-mismatch UMIs).
3. **Cell calling** with the knee of the barcode-rank curve (all true cells recovered, no empties).
4. **Sequencing saturation.**
5. Expected **multiplet rate** from Poisson loading at 2k/10k/20k cells loaded.

## Further reading

- Zheng et al. (2017) *Massively parallel digital transcriptional profiling of single cells* (10x Chromium). Nat Commun.
- Lun et al. (2019) *EmptyDrops: distinguishing cells from empty droplets.* Genome Biol.
- Young & Behjati (2020) *SoupX removes ambient RNA contamination.* GigaScience.
- Stoeckius et al. (2018) *Cell Hashing with barcoded antibodies.* Genome Biol.
- Smith, Heger & Sudbery (2017) *UMI-tools.* Genome Res.
- ngs101 — [scRNA-seq Part 1: From FASTQ to Count Matrix](https://ngs101.com/how-to-analyze-single-cell-rna-seq-data-complete-beginners-guide-part-1-from-fastq-to-count-matrix/) (Cell Ranger outputs, filtered matrix in HDF5)
- Tommy Tang — [Single-Cell RNA-seq sanity checks and pitfalls](https://divingintogeneticsandgenomics.com/learn/guides/assay/scrna-seq/) and the CITE-seq series, starting with [Part 1: Salmon/Alevin preprocessing](https://divingintogeneticsandgenomics.com/categories/cite-seq/)
