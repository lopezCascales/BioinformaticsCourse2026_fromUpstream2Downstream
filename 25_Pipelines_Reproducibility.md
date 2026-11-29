# 25 · Pipelines, Reproducibility and Software Quality

> In a diagnostic lab (ISO 15189), a pipeline is a **medical device-like process**: versioned, validated, tested and traceable. A bioIT team will ask how you make your work reproducible.

## Learning goals

- Turn a script into a **tool**: CLI, logging, input validation, exit codes, provenance.
- Write **unit tests** for the tricky parts (edges, empty input, off-by-one).
- Wrap tools in a **workflow manager** (Snakemake, Nextflow) and pin software with **conda/containers**.
- Explain version control, code review, CI, and what "validated pipeline" means in a clinical setting.

---

## 1. Layers of reproducibility

| Layer | Question | Tools |
|---|---|---|
| Code | Which exact code produced this? | **git** (tags, releases), code review (pull requests) |
| Software environment | Which versions of every tool/library? | conda/mamba (`environment.yml`), **Docker / Apptainer (Singularity)**, `renv` (R), `uv`/`pip-tools` lockfiles (Python) |
| Workflow | In which order, with which parameters? | **Snakemake**, **Nextflow** (nf-core), WDL/Cromwell, CWL |
| Data | Which inputs, which reference build/annotation release? | checksums (md5/sha256), sample sheets, reference bundles, LIMS |
| Results | Can someone trace a reported variant back to its run? | provenance files, MultiQC, run IDs, audit trail |

## 2. From script to tool

A script that "works on my laptop" becomes a tool when it has:

- **A CLI** (`argparse`/`click` in Python; `optparse`/`argparse`/`docopt` in R) with `--help` and `--version`.
- **Input validation** that fails early with a clear message, e.g. "BED end < start at line 12" or "chromosome names don't match (`chr7` vs `7`)".
- **Logging** to stderr (not `print`), with levels (INFO, WARNING, ERROR).
- **Exit codes**: 0 = success, non-zero = failure, so the workflow manager stops.
- **Deterministic output**: sorted, with fixed random seeds.
- **Provenance**: tool version, parameters, input checksums, date.
- **Tests** for the pure functions (the logic), separate from file I/O.

## 3. Testing

| Kind | What | Example |
|---|---|---|
| Unit | one function, edge cases | `low_runs` with all-good, all-bad, gaps at edges, non-consecutive positions, threshold exactly 20 |
| Integration / end-to-end | the CLI on tiny inputs with known output | `main([...])` writes the expected `gaps.bed` |
| Regression | output unchanged after a refactor | compare checksums against a stored "golden" result |
| Validation (clinical) | sensitivity/specificity vs truth | GIAB samples, known positive controls (chapter 23) |

Python: `pytest`; R: `testthat`; workflows: `nf-test` (Nextflow), `snakemake --generate-unit-tests`. Run tests automatically on every push with **CI** (GitHub Actions, GitLab CI).

## 4. Workflow managers

| | Snakemake | Nextflow |
|---|---|---|
| Language | Python-like rules, **file-based** (output ← input) | Groovy DSL2, **dataflow** channels |
| Community pipelines | Snakemake workflow catalog | **nf-core** (sarek, rnaseq, raredisease, …) |
| Execution | local, SLURM, cloud via executors/plugins | local, SLURM, AWS Batch, Google, Kubernetes |
| Software | `conda:` / `container:` per rule | `container` / `conda` per process |
| Resume | rebuilds only missing/outdated outputs | `-resume` with work-dir caching |

Both handle parallelism, re-running only what changed, and clusters. In this chapter's exercise, the same tool runs from a `Snakefile` and from `main.nf`.

## 5. Containers and environments

- **Docker** for building; **Apptainer/Singularity** on HPC (no root needed).
- Pin versions (`samtools=1.21`, `python:3.12-slim@sha256:…`), never `latest`.
- **BioContainers** provide a container for every bioconda package.
- R: `renv::snapshot()` writes `renv.lock`; Python: `uv lock`, `pip freeze`, conda `--explicit` lockfiles.

## 6. Clinical context

- **Validation before use**, documented (accuracy, precision, LoD, reproducibility). **Change control**: any update to a tool, reference or parameter triggers a risk assessment and revalidation.
- **Traceability**: sample → run → pipeline version → report.
- **Data protection** (GDPR): pseudonymised IDs, access control, no patient data in test fixtures or git.
- Standards: ISO 15189 (medical laboratories), and IVDR in the EU for in-house software that counts as an in-vitro diagnostic device.

## 7. Tools & alternatives

| Need | Main | Alternatives |
|---|---|---|
| Version control | git + GitHub/GitLab | — |
| Environments | conda/mamba, pixi | `renv` (R), `uv`/poetry (Python), Spack (HPC) |
| Containers | Docker, Apptainer | Podman, BioContainers, Wave (Seqera) |
| Workflows | Snakemake, Nextflow/nf-core | WDL + Cromwell/miniwdl, CWL, Galaxy (GUI) |
| Tests | pytest, testthat | nf-test, `bats` (shell), `unittest` |
| CI | GitHub Actions, GitLab CI | Jenkins |
| Notebooks → reports | Quarto, R Markdown, Jupyter | papermill (parameterised notebooks) |
| Linting / style | `ruff`, `black` (Python); `lintr`, `styler` (R) | `shellcheck` (bash), `snakefmt` |

## 8. Exercises — `exercises/25_pipelines/`

A small clinical-style tool: **coverage gaps for a gene panel**. Given per-base depth (`samtools depth -a`) and a panel BED, it reports per-exon mean depth, % bases ≥ 20×, and merged gap regions to send for Sanger fill-in.

| File | What it shows |
|---|---|
| `make_test_data.py` | Creates a 4-exon panel and 3 samples; S3 has a GC dropout in BRCA2 exon 2 |
| `panel_coverage.py` | CLI (`argparse`), logging, validation, exit codes, `--merge-distance`, provenance JSON with SHA-256 checksums |
| `test_panel_coverage.py` | 9 pytest tests: edges, inclusive threshold, BED half-open, missing positions = 0×, merging, bad input, end-to-end |
| `panel_coverage.R` | Same logic in R, `--test` mode; produces an identical `gaps.bed` |
| `Snakefile` + `config.yaml` | Per-sample rule + cohort summary; `snakemake -n` to dry-run |
| `main.nf` | Nextflow DSL2 version |
| `environment.yml`, `Dockerfile` | Pinned environment; the image runs the tests while it builds |

```bash
python make_test_data.py
python -m pytest -q test_panel_coverage.py
python panel_coverage.py --depth data/S3.depth.tsv --targets data/panel.bed --merge-distance 10 --out results/S3
snakemake -n            # if installed
```

**YOUR TURN**
1. Add a `--genes` option that only reports targets whose name starts with given genes.
2. Make the output sorted in natural chromosome order (chr1, chr2, …, chr10, chrX), and add a test for it.
3. Add a GitHub Actions workflow (`.github/workflows/test.yml`) that runs pytest on every push.
4. Replace the per-base depth input with `mosdepth --by panel.bed --thresholds 20` output. What changes?

## Further reading

- Tommy Tang — [Reproducible Computing in Bioinformatics: Lessons from My Latest Talk](https://divingintogeneticsandgenomics.com/post/repro-comp/)
- Tommy Tang — [build your own singularity image](https://divingintogeneticsandgenomics.com/post/build-your-own-singularity-image/) and [Use docopt to write command line R utilities](https://divingintogeneticsandgenomics.com/post/use-docopt-to-write-command-line-r-utilities/)
- [crazyhottommy/pyflow-ChIPseq](https://github.com/crazyhottommy/pyflow-ChIPseq): a Snakemake pipeline to process ChIP-seq files from GEO or in-house data.
- ngs101 — [Scientific Programming tutorials](https://ngs101.com/tutorials/#sci-programming) (HPC/Slurm, Docker, databases, environment management).
- Mölder et al. (2021) *Sustainable data analysis with Snakemake.* F1000Research.
- Ewels et al. (2020) *The nf-core framework for community-curated bioinformatics pipelines.* Nat Biotechnol.
- Roy et al. (2018) *Standards and guidelines for validating next-generation sequencing bioinformatics pipelines* (AMP/CAP). J Mol Diagn.
