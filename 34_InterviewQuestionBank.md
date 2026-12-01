# 34 · Interview question bank with model answers

> Collected from public interview-preparation pages (see *Sources*), rewritten in my own words, adapted to a
> Belgian hospital/core-facility setting and linked to the chapters where the full explanation lives.
> **New exercises:** `exercises/26_coding/p13_crispr_guides`, `p14_motif_search`, `p15_alignment_dp`, `p16_classic_algorithms` (.py/.R) and
> `exercises/34_questions/ex34_multiple_testing` (.py/.R), `ex34_parametric_vs_nonparametric.py`.
>
> How to use: cover the answer, say yours out loud in ≤ 90 seconds, then compare. The model answers are
> skeletons — fill them with **your** examples.

---

## A. Coding: what they actually test

One published bioinformatics-engineer exam uses a **multi-level** problem on real data: count CRISPR guides in
screen reads, first naively, then using the read structure, then tolerating sequencing errors. They judge
efficiency reasoning, use of the data's structure, clear explanation, and handling the unknown — not memorised
library calls. That is exactly BRIGHTcore's "methodology over specific functions".

| Problem | File | What to say while coding |
|---|---|---|
| Count guides in reads (4 levels) | `26_coding/p13_crispr_guides` | Naive = reads × guides × length (0.6 min here, hours at real scale); anchor on flanks + dict = linear (0.06 s); 1 mismatch via **pigeonhole**: split spacer in two halves, one half must match exactly → index halves, verify Hamming ≤ 1, discard ambiguous. Short anchors match by chance (the 5-nt anchor lost ~0.1 % of reads) |
| Motif search | `26_coding/p14_motif_search` | IUPAC → regex; **lookahead** for overlapping hits; reverse strand reported in + coordinates; palindromes match on both strands (count sites, not records); PWM for near-matches |
| Global vs local alignment | `26_coding/p15_alignment_dp` | Same DP; local floors at 0 and starts traceback at the max cell; O(nm); affine gaps = 3 matrices; real aligners use seed-and-extend |
| GC per record, broken FASTA | `04_interview/ex1_gc_fasta` | Wrapped lines, lowercase, N, empty records, sequence before header — never say "that would not happen" |
| Reverse complement, k-mers, merge intervals | 04, 26 P4, 22 | Translate table; sliding window; sort + sweep |
| Parse VCF/GTF/BED/SAM | 09, 26 P2/P4/P9 | 0- vs 1-based, multi-allelics, header lines, FLAG bits |

---

## B. Statistics

**Explain multiple-testing correction; when Bonferroni vs FDR?** (`ex34_multiple_testing`)
> With 10 000 tests at p < 0.05 you expect ~500 false positives from nulls alone (simulation: 473 FP, FDR 53 %).
> Bonferroni/Holm control the **family-wise error rate** — probability of *any* FP (simulated FWER 0.04) — at a
> heavy power cost (4 %): right for a few confirmatory tests. Benjamini–Hochberg controls the **expected
> proportion** of false discoveries (realised FDR 0.047 ≈ q·π₀) with ~10× more power: right for discovery
> (DE genes, peaks). BY for arbitrary dependence; Storey q-values estimate π₀. Always look at the p-value
> histogram: flat + spike at 0 is healthy; U-shaped or skewed means a mis-specified test.

**How do you handle missing data, batch effects and technical artefacts?**
> Missing: understand the mechanism (MCAR/MAR/MNAR — in proteomics missingness is often low-abundance, MNAR),
> report it, impute only with justification and sensitivity analysis. Batch: design first (balance conditions
> across batches); model batch as a covariate (`~ batch + condition`) rather than "removing" it before testing;
> ComBat/removeBatchEffect for visualisation; a fully confounded design cannot be rescued (ch. 02).

**Others to rehearse:** p-value definition, power and sample size (ch. 27 §3), why counts are negative binomial
(ch. 12), permutation tests (ch. 14), confidence interval for a proportion (ch. 27), PCA vs clustering (10–11).

---

## C. NGS and domain questions

**Walk me through an NGS pipeline from FASTQ to variants.** (ch. 06, 23, 25)
> FASTQ QC (FastQC/MultiQC, adapters, quality) → trimming if needed → alignment (BWA-MEM2) → sort, mark
> duplicates, BQSR → QC (coverage of targets, insert size, contamination, sex, identity) → HaplotypeCaller gVCF →
> joint genotyping → filtering → normalisation → annotation (VEP, gnomAD, ClinVar) → interpretation (ACMG) →
> report. Everything versioned, containerised, logged, with QC gates that stop bad samples.

**How do you run differential expression?** (ch. 12) — counts not TPM; design with replicates; DESeq2/edgeR
(NB GLM, shrinkage); check PCA, dispersion, p-value histogram; LFC shrinkage for ranking; enrichment with the
right background (13–14).

**What is the distribution of scRNA-seq data; how do you integrate datasets?** (ch. 16) — sparse counts, roughly
negative binomial / Poisson for UMI data with technical zeros explained by depth; normalise (size factors,
log1p or Pearson residuals / SCTransform); integrate with Harmony, scVI, Seurat anchors; check both batch mixing
and conservation of biology; DE between conditions with **pseudobulk** per donor.

**A single-cell matrix of 1 M cells does not fit in RAM. Three strategies.**
> (1) Keep it **sparse** and **on disk**: AnnData backed mode / Zarr / HDF5 (`backed="r"`), process in chunks;
> (2) **out-of-core / distributed** engines: Dask-backed AnnData, BPCells or DelayedArray/HDF5Array in R;
> (3) **reduce**: subsample or geometric sketching for exploration, pseudobulk for DE, HVG subset before PCA,
> train scVI with minibatches; (bonus) bigger node or GPU (rapids-singlecell). Never densify.

**Scale a Snakemake/Nextflow pipeline from 50 to 5 000 samples.** (ch. 25, 32)
> Executor for the cluster/cloud (SLURM, AWS Batch/HealthOmics, Google Batch) instead of local; per-rule
> resources from measured efficiency with retries on OOM; avoid many tiny jobs (group/batch them) and huge
> fan-in steps (hierarchical merging, e.g. joint genotyping by intervals); object storage + staging; caching and
> `-resume`; containers pinned by digest; monitoring and cost tracking; test on 5 → 50 → 500 first.

**Global vs local alignment?** → P15. **Which databases do you use?** → Ensembl/RefSeq (transcripts, MANE),
gnomAD, ClinVar, OMIM, ClinGen, COSMIC/OncoKB/CIViC, UniProt, dbSNP, GIAB; know their versions and builds.

**Central dogma / basic biology** — be crisp, but expect it to be quick for a PhD-level role.

**Outside this course (be honest if asked):** spatial transcriptomics segmentation (Xenium/CosMx transcripts
between cells), protein language models / AlphaFold, scGPT-type foundation models. Answer with principles:
validation against ground truth, uncertainty, when a simpler method is enough.

---

## D. Clinical and behavioural (the part that decides between good candidates)

**Why clinical diagnostics rather than pure research?**
> Give a concrete moment that made you care about patients; show you understand that clinical work means
> validated, controlled, traceable analyses, and multidisciplinary teamwork; be positive about research (the
> role includes it) rather than criticising it.

**Explain a technical problem with a test to a clinician.**
> Start from the decision they need to make; plain language ("the region was not read well enough to exclude a
> variant there"); state uncertainty honestly without alarm; involve the clinical scientist/lab geneticist who
> signs the report; agree next steps (orthogonal test, new sample); stay within your scope — no clinical advice.

**The wet lab changes its library-prep kit. What do you do?** (ch. 27 §6)
> Treat wet lab + pipeline as one test; get involved before the change; joint verification plan under change
> control with known samples (GIAB, previous positives); compare QC metrics (coverage uniformity, duplicates,
> insert size, GC bias) and calls against the old kit; adjust thresholds only with evidence; document in the
> validation file for the accreditation.

**You find a bug that may have affected reported results.**
> Do not silently fix or re-run. Escalate immediately to the responsible lab geneticist/manager; consider pausing
> affected reporting; use version records to find every affected sample (this is why provenance matters);
> clinicians and lab leadership decide on amended reports and patient communication; log it as a non-conformity
> in the quality system; fix through change control with a regression test that reproduces the bug.

**How do you keep genomic data secure?** (Belgium/EU)
> Genetic and health data are **special-category data under the GDPR (art. 9)**; hospital rules, the Belgian
> patient-rights framework and the DPO apply. Minimum necessary access (groups, permissions — ch. 32), data stays
> in approved environments, pseudonymised IDs in file names, no identifiers in logs, screenshots, tickets or
> e-mails, separate clinical care from research use (consent, ethics approval), report breaches and near misses
> immediately.

**How do version control and change control make results reproducible?**
> Each result traceable to pipeline version, container digest, reference and database versions; Git with code
> review and tagged releases; separate development/test/production; formal change control is a quality process,
> not the same as merging a pull request; no shortcuts for "urgent" fixes.

**A wet-lab colleague doubts your computational result.**
> Take it seriously — their intuition often finds real problems (swapped samples, wrong annotation). Show the
> evidence (QC, IGV screenshots, controls), look for the discrepancy together, propose an orthogonal check;
> the goal is the right answer, not winning.

**Quick analysis now vs reproducible pipeline?**
> Agree on purpose: an exploratory one-off can be quick but still scripted and versioned; anything that will be
> repeated or reported goes into the pipeline. Make the trade-off explicit to the requester.

**Messy or unexpected results?** → Check the boring things first (sample identity, metadata, versions, QC),
reproduce on a subset, test assumptions, talk to the lab; document what you found.

**How do you keep up to date?** → Specific sources (journals, preprints, GA4GH/GIAB updates, nf-core/Snakemake
releases, conferences like ESHG/ECCB, BeNeLux bioinformatics community), and one recent example you applied.

**Most challenging project / walk me through a project.** → Your presentation; structure: question, data,
your decisions and trade-offs, failures, measurable outcome (ch. 33 §3).

---

## E. Pitfalls interviewers report

- Listing tools on the CV you cannot defend → be ready to explain any tool you name, or remove it.
- Revising algorithm puzzles when the test is file handling (and vice versa) → BRIGHTcore said methodology:
  parsing, QC logic, edge cases.
- Saying broken input "would not happen".
- Giving numbers without their biological/clinical meaning (a z-score, a VAF, a recall).
- Bluffing when pushed past your knowledge → reason out loud from principles and say what you would check.
- Not asking questions about the role (ch. 33 §6).

---

## F. Theory questions to answer in 60 seconds (added from the zubairkhalid.com guide)

**BLAST/FASTA vs Smith-Waterman.** SW is exact (optimal local alignment, O(nm)); BLAST is a heuristic: find
short exact **seed words** (word size 11 for nucleotides, 3 for proteins), extend them without and then with
gaps, keep hits above a score threshold, report **E-values** (expected number of chance hits of that score in
a database of that size). Larger word size = faster, less sensitive (misses divergent homologs); gap penalties
and substitution matrix change which alignments score. E-value depends on database size: same hit, bigger DB,
larger E.

**BLOSUM vs PAM.** Both are log-odds substitution matrices for proteins. **PAM** extrapolates from closely
related sequences with an evolutionary model (PAM250 = more divergent); **BLOSUM** is counted directly from
conserved blocks clustered at a given identity (BLOSUM62 = blocks ≤ 62 % identical; BLAST default).
Rule: **higher BLOSUM number / lower PAM number for closer sequences** (BLOSUM80 ≈ PAM120 region for close,
BLOSUM45 / PAM250 for distant). DNA usually uses simple match/mismatch scores.

**Align by hand (practise once on paper).** `GATTACA` vs `GCATGCU`, match +1, mismatch −1, gap −1: fill the
first row/column with 0, −1, −2…, each cell = max(diagonal + s, up − 1, left − 1), trace back from the
bottom-right. Check your matrix with `p15_alignment_dp.py` (change the scores at the top).

**Parametric vs nonparametric** (`ex34_parametric_vs_nonparametric.py`). The t-test assumes approximately normal
means (Welch drops equal variances); Wilcoxon/Mann-Whitney uses ranks. In the simulation with n = 8: normal data
→ power 0.79 vs 0.77; heavy tails → 0.35 vs 0.47; skewed → 0.30 vs 0.54, both keeping type I ≤ 0.05.
With 3 vs 3 Wilcoxon can never reach p < 0.05 (minimum p = 0.10). For counts use a count model (NB GLM).

**Classic algorithms** (`26_coding/p16_classic_algorithms`): k-mer counting with a hash table (0.008 s vs 0.67 s
for a list scan on 20 kb), canonical k-mers (min of k-mer and reverse complement), suffix array + binary search
(basis of BWT/FM-index aligners like BWA/Bowtie), LCS by DP (alignment without gap costs).

**Graph questions.** Assembly: de Bruijn graph of (k−1)-mers, genome = Eulerian path; repeats longer than k
collapse into tangles; **high heterozygosity creates "bubbles"** (two alleles = two parallel paths) → fragmented,
duplicated haplotigs and an assembly larger than the haploid genome (purge_dups; long reads, trio/Hi-C phasing).
Graph traversal (BFS/DFS) also appears as connected components = clusters (ch. 31 cgMLST union-find).

**Biology scenario: knockout vs wild type.** The knocked-out gene may still show reads (exons not deleted,
truncated transcript, or reduced by NMD); direct targets change, then secondary effects; compensation by
paralogues; check the KO in the data itself (coverage over the deleted exon in IGV) before interpreting DE.

**Design a two-group analysis from scratch.** QC → explore (distributions, PCA, outliers, batch) → choose test by
data type and design (paired? counts? n?) → effect size + CI, not only p → multiple testing → visualise at each
step → state assumptions and what happens if violated.

---

## Sources

- STEM Skills Lab — Bioinformatics interview preparation: <https://stemskillslab.com/bioinformatics-interview-preparation/>
- Epic Bio engineering — bioinformatics engineer coding interview (CRISPR guide counting):
  <https://epicbio.medium.com/engineeringinterviewblogpost-63cccd202672>
- Hire-Omics — Common interview questions for bioinformatics roles in 2026:
  <https://hire-omics.com/articles/common-interview-questions-for-bioinformatics-roles-in-2026-technical-behavioral-and-domain-specific-examples>
- Healthcare Interview Prep — Clinical bioinformatics question bank (8 public questions; NHS context adapted
  here to Belgium/EU): <https://www.healthcareinterviewprep.co.uk/question-banks/clinical-bioinformatics-interview-questions-answers>
- Zubair Khalid — The bioinformatics technical interview prep (text provided by the reader; section F):
  <https://www.zubairkhalid.com/blog/careers/the-bioinformatics-technical-interview-prep-10-coding-and-statistics-questions-you-must-master>
- Not readable (access blocked): the r/bioinformatics thread on technical interview questions.
