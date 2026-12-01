# 33 · From the job ad to the interview: map, stories and strategy

> Use this chapter in the last week. It links every line of the BRIGHTcore (gen)omics bioinformatician ad to
> course chapters, tells you what evidence to show, and gives a plan for the presentation, the Q&A and the
> 40-minute coding exercise (8 December, 9:00).

---

## 1. Requirement → chapter → what to prove

| Ad says | Chapters | Be ready to say / show |
|---|---|---|
| Develop new pipelines, add features to existing ones | 25, 32, 26 | Modular steps, config, tests, versioning, containers; how you add a feature without breaking validated behaviour |
| **Validation in an ISO 17025 / 15189 environment** | **27**, 25, 06 | Acceptance criteria up front, GIAB + hap.py stratified, CIs, repeatability/reproducibility, LoD, change control, traceability |
| Contacts with partners, analyse their needs | 03, 33 §4 | Requirements questions: intended use, sample type, turnaround, reportable range, what decision depends on the result |
| Manage projects, present progress | 33 §3 | Planning, milestones, risks, communication with wet lab and clinicians |
| Research, supervising students | — | A concrete example of mentoring/teaching; how you structure a student project |
| ≥ 1 omics technology, demonstrable | 12–21, 23–24 | Your own project: data, decisions, pitfalls you solved |
| R or Python | all; 26 | Clean, tested code; you will show it live |
| **Workflow management + containerisation** | **25**, 32 | Snakemake/Nextflow, conda vs Docker vs Apptainer, digests, why HPC uses Apptainer |
| UNIX, bash | **32**, 05 | Strict mode, pipes, awk, find/xargs, permissions, SLURM |
| + Relational databases | **28** | Schema for samples/variants, joins, indexes, transactions, parameterised queries |
| + Long-read data | 07 | Phasing, SVs, repeats, pseudogenes, methylation from ONT/PacBio |
| + SV and CNV in genome/exome | **24**, 29, 30 | Read depth + CBS, B-allele frequency, split/discordant reads, exome CNV with reference panels, optical mapping |
| + System administration | **32** | Storage tiers, backups/restore tests, permissions, monitoring, cron |
| Focus: genetics | 23, 24, 09, 27 | ACMG/AMP, trio analysis, CNV classification |
| Focus: **oncology** | **29** | VAF/purity, LoD, FFPE, TMB/MSI, fusions, clonality |
| Focus: **fertility** | **30** | NIPT z-scores/NCV/FF, PPV, PGT-A mosaicism |
| Focus: immune-mediated diseases | 29 §6, 16–17 | HLA typing, IG/TCR repertoire; single-cell / CITE-seq for immunology research |
| Focus: **microbiology** | **31** | Species ID, MLST/cgMLST outbreak, AMR, SARS-CoV-2 amplicons |
| Attention to detail, diagnostic QC | 06, 27, 32 | Sample identity checks, coverage gaps, never trust exit code 0 alone |
| Communication in English | 33 §3 | Explain a technical result to a clinician in two sentences |

---

## 2. Your stories (STAR: Situation, Task, Action, Result)

Prepare 6 short stories from **your own** experience (1–2 minutes each). Fill this table before Tuesday:

| Theme | Prompt | Your story (fill in) |
|---|---|---|
| Quality / detail | A time you found an error others had missed (sample swap, wrong reference build, batch confounding) | |
| Validation / testing | How you proved that your code/pipeline gives correct results | |
| Pipeline / software | Something you built that others use; how you made it robust and maintainable | |
| Collaboration | Working with wet-lab people or clinicians who did not speak "bioinformatics" | |
| Problem solving | A failing analysis you debugged under time pressure | |
| Learning fast | A technology you had to master quickly (e.g. long reads, a new workflow tool) | |
| Disagreement | When you pushed back on a request (e.g. underpowered design) and how it ended | |
| Supervision | Helping a student or colleague grow | |

Close each story with the **result** and what you would do differently — they value reflection.

---

## 3. The 15-minute presentation (10 slides)

They asked for: the project from a bioinformatics perspective, **your contributions**, challenges and conclusions.

| Slide | Content | Time |
|---|---|---|
| 1 | Title + one-sentence question the project answers | 0:30 |
| 2 | Biological/clinical context: why it matters (one figure) | 1:30 |
| 3 | Data: technology, samples, design (replicates, batches, controls) | 1:30 |
| 4 | Pipeline overview diagram (tools, versions, workflow manager, containers) — mark **what you built** | 2:00 |
| 5 | QC: what you checked and what you rejected (they love this) | 1:30 |
| 6 | Key analysis decision 1 and why (alternatives considered) | 1:30 |
| 7 | Challenge → how you solved it (with evidence: before/after plot, test) | 2:00 |
| 8 | Results (1–2 clear figures, effect sizes, uncertainty) | 2:00 |
| 9 | Validation / reproducibility: how you know it is right; what you would need for diagnostics | 1:30 |
| 10 | Conclusions + what you would do next + link to their work (clinical pipelines, accreditation) | 1:00 |

Tips: one message per slide; large fonts; say "I" for your contributions; rehearse with a timer twice;
have backup slides (parameters, extra QC) for Q&A. Bring the presentation on laptop **and** USB, plus HDMI/USB-C adapter.

Likely Q&A on your project: *Why this tool and not X? How did you choose thresholds? What if you had 10× more
samples? How would this run in a clinical setting? What failed?*

---

## 4. Technical questions they may ask (and where the answer is)

- How would you validate a new pipeline / a version upgrade? → 27 §7
- Exome CNV calling: how and what are the limits? → 24
- What is a BED vs VCF coordinate, how do you normalise indels? → 09
- Short vs long reads for a gene with a pseudogene (PMS2, SMN1, CYP21A2)? → 07, 27 §7
- Somatic variant at low VAF — real or artefact? → 29 §7
- NIPT fetal fraction too low — what now? → 30 §4
- Two bacterial isolates — same outbreak? → 31 §7
- Snakemake vs Nextflow; Docker vs Apptainer; why pin by digest? → 25
- Design a database for variants and in-house frequencies → 28 §8
- Job fails with OOM on the cluster → 32 §2
- How do you detect a sample swap? → 27 §5, 06
- Batch effects in a multi-run study → 02

Requirements questions to ask a "partner" with a new need (they may role-play this):
intended use (research vs diagnostic), sample type and number, turnaround time, which result changes a decision,
what is already done elsewhere, required sensitivity/LoD, reportable genes/regions, data storage/retention,
who signs the report.

---

## 5. The 40-minute coding exercise

**Method beats libraries** (their words). Process to show out loud:

1. **Restate** the problem and the input/output formats; ask about edge cases (0- vs 1-based? headers? missing values? multi-allelics?).
2. **Look at the data** (`head`, line counts, unique values) before coding.
3. **Plan** in 3–5 bullet comments; choose data structures (dict/set for lookup, sort + sweep for intervals — chapter 22).
4. **Write small functions** with a tiny test each (`assert`), then the main.
5. **Run on the real input**, sanity-check the numbers (totals add up? expected ranges?).
6. **Handle bad input** explicitly (malformed lines → warn and count, do not crash silently).
7. **Explain complexity** and what you would add with more time (tests, CLI, logging, packaging).

Practise: chapter 26 P1–P12 with a 40-minute timer, at least 4 of them before Tuesday, in the language you will
use. Have a clean environment on your laptop (Python 3 + pandas/numpy or R + data.table) and **no reliance on
internet**. Know your editor shortcuts.

---

## 6. Questions you can ask them

- How is the bioinformatics work split between the five team members; how are new pipelines prioritised?
- Which workflow manager and container technology do you use on the accredited cluster?
- How do you handle validation and change control in practice — templates, CI, who signs off?
- Which projects would the new person start with (e.g. long reads, CNV, a new assay)?
- How much of the role is diagnostics vs research; is there room to publish or supervise students?
- How do you interact with the clinical geneticists and the wet-lab application specialists?

---

## 7. Last-week plan (1–7 December)

| Day | Focus |
|---|---|
| Tue 1 | Ch 27 (validation) + 23 (variants) + P1–P2 timed |
| Wed 2 | Ch 24 (CNV) + 07 (long reads) + P3–P4 timed |
| Thu 3 | Ch 29 (oncology) + 30 (NIPT) + draft presentation |
| Fri 4 | Ch 25 + 32 (pipelines, cluster) + 28 (SQL) + rehearse presentation |
| Sat 5 | Ch 31 (microbiology) + P5–P8 timed |
| Sun 6 | STAR stories written; full mock: 15-min talk + 40-min problem |
| Mon 7 | Light review of chapter summaries; pack laptop, adapter, USB; sleep |
