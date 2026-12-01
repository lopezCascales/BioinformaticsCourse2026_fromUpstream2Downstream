# 32 · Working on a production Unix cluster: bash, SLURM and system administration

> **Why this chapter:** the team "mainly work[s] in a local Belac-accredited unix cluster environment"; bash and
> UNIX are required and "system administration" is a plus. In an accredited environment the cluster is part
> of the measuring system: data integrity, access control, traceability and reproducibility are audited.
> **Exercises:** `exercises/32_cluster/ex32_bash.sh`, `ex32_slurm_array.sh`, `ex32_job_efficiency.py` / `.R`.

---

## 1. Defensive bash (ex32_bash.sh)

```bash
set -euo pipefail        # stop on errors, on unset variables, and on failures INSIDE pipes
IFS=$'\n\t'              # file names with spaces do not split
umask 027                # new files are not world-readable
trap 'rm -rf "$WORK"' EXIT                    # always clean up
trap 'echo "ERROR line $LINENO: $BASH_COMMAND" >&2' ERR
```

| Habit | Why |
|---|---|
| `"$var"` always quoted | `S3 rerun_R1.fastq.gz` breaks unquoted loops |
| `find ... -print0 \| xargs -0` / `while IFS= read -r -d ''` | Never `for f in $(ls)` |
| Write to `tmp` then `mv` | Atomic results: a killed job never leaves a half-written "valid" file |
| `md5sum`/`sha256sum` manifests + `-c` | Detect corruption after transfers (exercise step 2) |
| `gzip -t`, `samtools quickcheck` | Truncated files are the most common silent failure |
| `pipefail` | Without it `false \| cat` succeeds → silent data loss (step 8) |
| Log with timestamps to stderr | stdout is data, stderr is diagnostics |
| `shellcheck` | Catches most of the above automatically |
| `find -size -1k` | Means "0 blocks", not "< 1 kB" — use `-size -1000c` (the exercise's gotcha) |

Text tools you should be fluent in: `grep -c/-v/-w/-F`, `awk` (`NR%4==2` for FASTQ sequences, field sums),
`sed -n`, `cut`, `sort -k1,1 -k2,2n`, `uniq -c`, `join`, `comm`, `paste`, `zcat`/`zless`, `tee`, `xargs -P`,
`parallel`, `rsync -av --checksum`, `tmux`/`screen`.

---

## 2. SLURM essentials

| Command | Use |
|---|---|
| `sbatch script.sh` | Submit a batch job (`#SBATCH` directives in the header) |
| `sbatch --array=1-96%10` | 96 tasks, max 10 running at once; `$SLURM_ARRAY_TASK_ID` picks the sample |
| `squeue -u $USER`, `scancel` | Monitor / cancel |
| `sacct -j ID -o JobID,State,Elapsed,TotalCPU,MaxRSS,ExitCode` | What actually happened |
| `seff ID` | Quick efficiency summary |
| `srun --pty bash` / `salloc` | Interactive session on a compute node (never run heavy work on the login node) |
| `--dependency=afterok:ID` | Chain jobs (but prefer a workflow manager) |
| `sinfo`, `scontrol show job ID` | Partitions, node states, job details |

The array template (`ex32_slurm_array.sh`) shows: reading the sample from a sheet by task ID, using
`$SLURM_CPUS_PER_TASK` for threads, `%x_%A_%a` log names, **idempotency** (skip if output exists), and the
`read ... || true` trick (with `set -e`, `read` at end-of-file would kill the script silently).

In practice Snakemake (`--executor slurm`, profiles) or Nextflow (`process.executor = 'slurm'`) submit the jobs
for you; you still must understand resources, logs and failure states.

### Right-sizing resources (ex32_job_efficiency)

`CPU efficiency = TotalCPU / (Elapsed × AllocCPUS)`, `memory efficiency = MaxRSS / ReqMem`.
The exercise finds FastQC and MarkDuplicates using ~12–15 % of 8 requested cores (waste: they are mostly single-
threaded), BWA at 86 %, and HaplotypeCaller with one **OUT_OF_MEMORY**: you do **not** lower its memory
because the completed jobs look small — the failures are the large samples. Use retries with increasing
resources (`attempt` in Snakemake, `errorStrategy 'retry'` + `memory { 8.GB * task.attempt }` in Nextflow).
A job with 5 % CPU efficiency over 26 h is not a tool problem: suspect I/O (shared filesystem) or a bad node.

---

## 3. System-administration knowledge that helps

| Topic | What to know |
|---|---|
| **Users and permissions** | Groups per project/department; `chmod 750`/`640`; setgid directories (`chmod g+s`) so new files inherit the group; ACLs (`setfacl`) for exceptions; no world-readable patient data |
| **Storage** | Tiers: fast scratch (not backed up, purged), project space (quota), archive; `df -h`, `du -sh`, `quota`, `lfs quota` (Lustre); inode limits (millions of small files hurt) |
| **Backups and retention** | Backups are only real if a **restore** was tested; legal retention periods for diagnostic data (raw data vs VCF vs reports); CRAM instead of BAM to save space |
| **Software** | Environment modules / Lmod, conda/mamba, **containers** (Apptainer on HPC — no root daemon), pinned versions, no "latest" |
| **Automation** | `cron`/systemd timers for nightly jobs (demultiplexing triggers, backups, cleanup); log rotation; monitoring (disk alerts!) |
| **Networking / transfer** | `ssh` keys, `rsync`, `scp`, checksums; firewall rules; SFTP for external partners |
| **Security** | Least privilege, patching, audit logs, MFA, GDPR (pseudonymised sample IDs in file names, never names/MRNs) |
| **Change management** | In an ISO 15189/17025 environment OS/software updates are changes too (chapter 27): plan, test, document |

---

## 4. Interview questions

1. *A pipeline step sometimes produces an empty VCF but the workflow says success. Why?* → Missing
   `pipefail`/exit-code checks, output written before failure (no atomic write), tool returning 0 on error;
   fix with strict mode, validation of outputs (`bcftools view -h`, record counts), and tests.
2. *Your array job of 300 samples: 12 failed with OUT_OF_MEMORY.* → Inspect MaxRSS of completed vs failed,
   relate to input size (depth, file size), set memory as a function of input or retry with more.
3. *How do you make sure nobody outside the genetics group can read the BAMs?* → Group ownership + setgid
   project directory + `umask 027` + 750/640 permissions; check with `namei -l path`.
4. *Disk is 95 % full on a Friday evening.* → `du -sh` per project / `ncdu`, remove intermediate files
   (temp BAMs, workflow `work/` dirs) not deliverables; then prevention: monitoring, temp() outputs in Snakemake,
   `cleanup` in Nextflow, retention policy.
