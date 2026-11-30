# 07 · Short vs Long Reads: Understanding the Reads

## Learning goals

- Explain how each platform produces reads and what its **error profile** looks like.
- Know what read length buys you: placement in repeats/duplications, **phasing**, **structural variants**, repeat expansions, isoforms, direct methylation.
- Choose a platform for a clinical or research question, and the matching aligner/caller.
- Read long-read QC (read N50, Q-scores, yield).

---

## 1. Platforms

| Platform | Chemistry | Read length | Accuracy | Typical error | Notes |
|---|---|---|---|---|---|
| **Illumina** (NovaSeq X, NextSeq, MiSeq) | sequencing by synthesis (4- or 2-colour) | 2 × 50–300 bp, paired | Q30+ (≥ 99.9 %) | substitutions; quality drops at 3′ | cheapest per base; standard for WES/WGS/RNA |
| Element AVITI, MGI/DNBSEQ, Ultima | SBS variants / flow-based (Ultima) | short | Q30–Q40 | Ultima: homopolymer indels | cost competitors (chapter 08) |
| **PacBio HiFi** (Revio, Sequel IIe) | circular consensus sequencing (CCS) | 15–25 kb | Q30+ | residual indels in homopolymers | accurate long reads; Iso-Seq for full-length transcripts; 5mC from kinetics |
| **Oxford Nanopore** (R10.4.1, PromethION/MinION) | current through a pore, basecalled (Dorado) | 1 kb – >1 Mb (ultra-long) | Q15–Q25 (sup models), duplex higher | indels, **homopolymers** | longest reads, real-time, portable; native 5mC/5hmC/6mA |

**Basecalling matters for nanopore:** the model (fast/hac/sup) and its version decide accuracy, and modified-base calling has to be requested at basecalling time.

## 2. What read length buys

| Problem | Short reads | Long reads |
|---|---|---|
| Segmental duplications, pseudogenes (*SMN1/2*, *PMS2*, *CYP21A2*, *GBA*) | reads inside a copy get **MAPQ 0** | reads span unique anchors |
| **Phasing** (cis/trans of two variants, compound heterozygosity) | needs parents (trio) or statistics | read-backed phasing over 100 kb – Mb blocks |
| **Structural variants** (≥ 50 bp), inversions, insertions | indirect: discordant pairs, split reads, depth | read spans the event |
| Repeat expansions (*FMR1*, *C9orf72*, *HTT*, *RFC1*) | estimates (ExpansionHunter) | size and interruptions directly |
| Isoforms | inferred from junctions | full-length transcripts (Iso-Seq, ONT cDNA/direct RNA) |
| Methylation | needs bisulfite/EM-seq (chapter 18) | **native** from the same reads |
| Genome assembly | fragmented | telomere-to-telomere (T2T) |
| Cost, throughput, small variant accuracy | **best** | HiFi now comparable for SNVs; ONT improving |

## 3. Error profiles in practice

- Illumina: mostly **substitutions**, rising towards read ends; the 2-colour chemistries add **poly-G** artefacts (chapter 08).
- ONT/PacBio: errors are mostly **indels**, concentrated in **homopolymers** (in the exercise, ONT's simulated error rate is ~10 % inside homopolymers vs ~2 % elsewhere). Indel calls in homopolymers need extra care and orthogonal confirmation.
- Use **platform-matched models** everywhere: minimap2 preset (`map-ont`, `map-hifi`, `splice`), and Clair3/DeepVariant model trained for that chemistry and basecaller version.

## 4. Long-read QC

| Metric | Meaning |
|---|---|
| Yield (Gb), depth | coverage = yield / genome size |
| **Read N50** | half of all bases are in reads ≥ this length (chapter 26, P11) |
| Mean / median Q | basecaller-reported. Real accuracy needs an alignment to a reference (% identity) |
| Mapping rate, % identity | from the alignment |
| Phase-block N50, switch error | phasing quality |
| Tools | NanoPlot, NanoComp, cramino, pycoQC, seqkit stats; chopper/Filtlong to filter |

## 5. Choosing

| Goal | Typical choice |
|---|---|
| Diagnostic WES / panels, SNV + small indels | Illumina (+ MLPA/Sanger for confirmation) |
| WGS with SVs, repeats, phasing, methylation in one test | long-read WGS (HiFi or ONT) or combined short + long |
| Unsolved rare disease after WES/WGS | long reads for SVs/repeat expansions/pseudogenes; RNA-seq for splicing |
| Isoforms | PacBio Kinnex/Iso-Seq, ONT cDNA |
| Fast diagnostics (e.g. neonatal, infection) | ONT adaptive sampling / real-time |

## 6. Tools & alternatives

| Step | Short reads | Long reads |
|---|---|---|
| Alignment | BWA-MEM2, Bowtie2, STAR (RNA) | **minimap2** (presets), pbmm2 (PacBio), Winnowmap (repeats), NGMLR |
| Small variants | GATK, DeepVariant, DRAGEN | **Clair3**, DeepVariant (HiFi/ONT models), PEPPER |
| SVs | Manta, DELLY, GRIDSS | **Sniffles2**, cuteSV, pbsv, SVIM |
| Phasing | trio, statistical (SHAPEIT) | **WhatsHap**, HiPhase, LongPhase |
| Repeats | ExpansionHunter | TRGT (HiFi), Straglr, STRique |
| Methylation | Bismark (bisulfite) | **modkit** (ONT), pb-CpG-tools (PacBio) |
| QC | FastQC, MultiQC | NanoPlot, cramino, NanoComp |

## 7. Exercises — `exercises/07_reads/`

`ex07_short_vs_long.py` / `.R` simulate a 1 Mb diploid region with a 20 kb segmental duplication (two identical copies), 1,000 het SNPs and a 3 kb heterozygous deletion, sequenced at 30× by Illumina 2 × 150, PacBio HiFi and ONT. Then:

1. **Error profile**: substitutions vs indels, homopolymer vs elsewhere, approximate Q.
2. **Placement**: 96 % of Illumina fragments touching the duplication can't be placed uniquely, vs ~15 % of long reads.
3. **Phasing**: union-find over het SNPs linked by reads. Illumina phase-block N50 is ~0.5 kb vs ~1 Mb for long reads.
4. **SV evidence**: reads spanning the deletion (0 short, ~25 long).

## Further reading

- Logsdon, Vollger & Eichler (2020) *Long-read human genome sequencing and its applications.* Nat Rev Genet.
- Wenger et al. (2019) *Accurate circular consensus long-read sequencing* (HiFi). Nat Biotechnol.
- Li (2018) *Minimap2: pairwise alignment for nucleotide sequences.* Bioinformatics.
- Martin et al. (2023) *WhatsHap* / Smolka et al. (2024) *Sniffles2.* Nat Biotechnol.
- ngs101 — [The Complete Guide to NGS Data Types and Formats](https://ngs101.com/the-complete-guide-to-ngs-data-types-and-formats-from-raw-reads-to-analysis-ready-files/) (FAST5/POD5, PacBio BAM: read lengths and error profiles per platform) and [How to Choose the Best Genome Aligner](https://ngs101.com/how-to-choose-the-best-genome-aligner-for-a-specific-ngs-dataset-a-beginners-guide-to-read-mapping-tools/) (minimap2 presets; NGMLR for SVs)
