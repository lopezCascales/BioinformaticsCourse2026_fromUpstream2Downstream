# 31 · Clinical microbiology genomics

> **Why this chapter:** microbiology is one of the departments BRIGHTcore supports, and SARS-CoV-2 sequencing is
> on its service list. The core questions are different from human genetics: *what is it?* (species),
> *which strain/clone?* (typing, outbreaks), *what will it resist?* (AMR), *how much?* (metagenomics).
> **Exercises:** `exercises/31_microbiology/ex31_microbiology.py` and `.R`.

---

## 1. Assays

| Assay | What you get | Typical use |
|---|---|---|
| **Isolate WGS** (Illumina 100–300× short reads; ± ONT/PacBio for closed genomes and plasmids) | De novo assembly | Typing, AMR, virulence, outbreak |
| **16S rRNA amplicon** | Genus-level community composition | Microbiome research, culture-negative infections |
| **Shotgun metagenomics** | All DNA in the sample | Pathogen detection without culture, AMR in communities |
| **Viral amplicon** (ARTIC tiling PCR for SARS-CoV-2) | Consensus genome | Lineage surveillance, outbreak tracing |
| **Targeted panels / long-read 16S** | Species-level ID | Rapid diagnostics |

---

## 2. Species identification with k-mers (exercise part 1)

**MinHash (Mash)**: keep the *s* smallest hash values of all k-mers (a "sketch"); the shared fraction of two
sketches estimates the Jaccard index *J*, and the **Mash distance** `D = −ln(2J/(1+J))/k` approximates
1 − ANI. Species boundary ≈ **95 % ANI**.

Lessons from the exercise:
- Raw reads contain **error k-mers** (each sequencing error creates up to k novel k-mers). Removing k-mers seen
  once (count ≥ 2) lowers the distance to the true species from 0.032 to 0.003.
- *E. coli* vs *Shigella*: both above 95 % ANI — some "species" are clinically defined, not genomically; use
  specific markers.
- Reference database quality decides everything (contaminated or mislabelled genomes in RefSeq/GTDB).

Tools: **Mash**, sourmash, **Kraken2/Bracken** (reads, metagenomics), GTDB-Tk, **fastANI/skani**,
rMLST, MALDI-TOF in the routine lab.

---

## 3. Typing: MLST and cgMLST (exercise parts 2 and 4)

- **7-gene MLST**: each housekeeping locus has numbered alleles; the 7-number profile maps to a **sequence type
  (ST)**. Exact matching only — one SNP = a **novel allele**, ST "unknown" until curated (exercise: recA).
  Tools: `mlst` (Seemann), PubMLST, Enterobase, SRST2 (reads).
- **cgMLST / wgMLST**: thousands of core genes, allele calls per locus (chewBBACA, Ridom SeqSphere+, BioNumerics);
  **allele distance** between isolates; clusters at species-specific thresholds (single linkage).
  Missing loci (assembly gaps) are ignored pairwise. Exercise: ward isolates within ≤ 6 alleles form a cluster,
  unrelated ones differ by hundreds.
- **SNP-based** phylogeny (Snippy, CFSAN SNP pipeline, Gubbins to remove recombination) for finer resolution.
- Genomic relatedness **supports** outbreak hypotheses; it does not prove transmission — combine with
  epidemiology (time, place, patient contact).

---

## 4. Antimicrobial resistance (exercise part 3)

- Acquired genes (blaCTX-M, blaKPC, mecA, vanA…) found by alignment to curated databases (**AMRFinderPlus**
  (NCBI), **ResFinder**/PointFinder, CARD/RGI) with identity and coverage thresholds.
- **Point mutations** (gyrA/parC for quinolones, rpoB for rifampicin in *M. tuberculosis*) need gene-specific
  rules (TB: WHO mutation catalogue, TBProfiler, Mykrobe).
- Truncated genes (exercise: 32 % of blaKPC) → not functional? Report carefully.
- K-mer coverage collapses with divergence (2 % divergence → 61 % of 21-mers); identity from alignment is robust.
- **Genotype ≠ phenotype**: expression, porins, efflux, regulatory mutations; validation compares genotypic
  predictions with phenotypic AST (very major / major error rates — the microbiology version of sensitivity
  and specificity).
- Plasmids carry many AMR genes: short-read assemblies fragment them; long reads or hybrid assembly
  (Unicycler, Flye + polishing) resolve them; MOB-suite for plasmid reconstruction.

---

## 5. SARS-CoV-2 and other viruses (R exercise part 2)

ARTIC tiling amplicons (~400 bp, overlapping, two primer pools) → map to Wuhan-Hu-1 → **trim primers**
(ivar trim / samtools ampliconclip — primer sequence does not reflect the virus) → consensus with ivar or
medaka (ONT) → mask positions < 10–20× with N → **lineage** with Pangolin / Nextclade.
QC: % genome covered (≥ 90 % non-N typical), amplicon dropouts (primer-site mutations cause recurrent
dropouts), mixed sites (co-infection/contamination), negative controls.

---

## 6. Metagenomics in diagnostics

Host depletion, very low pathogen read numbers, **contamination** from reagents ("kitome") and index hopping
→ always run negative extraction controls and set thresholds relative to them; report with read counts and
genome coverage, not just a classifier label. Tools: Kraken2/Bracken, Centrifuge, MetaPhlAn, CZ ID.

---

## 7. Interview questions

1. *Two *K. pneumoniae* isolates differ by 8 cgMLST alleles. Same outbreak?* → Possibly; compare with the
   species-specific threshold, check data quality (missing loci), and epidemiological link.
2. *The pipeline finds blaKPC but the isolate is carbapenem-susceptible in the lab.* → Check identity/coverage,
   truncation, low-level expression, mixed culture, sample swap; record as a discrepancy for validation.
3. *Why trim primers in amplicon data?* → Primer-derived bases reflect the primer, not the template, and hide
   mutations under the primer sites.
4. *How do you validate a microbiology WGS pipeline under ISO 15189?* → Reference strains (ATCC/NCTC),
   repeatability, reproducibility across runs, concordance with previous typing (PFGE/MLST) and with AST,
   defined QC thresholds (coverage, assembly N50, contamination check), chapter 27.

---

## 8. Tools

| Task | Tools |
|---|---|
| QC / assembly | fastp, **Shovill/SPAdes**, Unicycler (hybrid), Flye + medaka (ONT), QUAST, CheckM |
| Species ID | Mash, sourmash, Kraken2/Bracken, fastANI/skani, GTDB-Tk |
| Typing | mlst, chewBBACA, SeqSphere+, Snippy, Gubbins, IQ-TREE |
| AMR / virulence | AMRFinderPlus, ResFinder/PointFinder, CARD-RGI, VFDB, TBProfiler |
| Viral | ivar, ARTIC fieldbioinformatics, Pangolin, Nextclade, nf-core/viralrecon |
| Pipelines | nf-core/bacass, nf-core/mag, Bactopia |
