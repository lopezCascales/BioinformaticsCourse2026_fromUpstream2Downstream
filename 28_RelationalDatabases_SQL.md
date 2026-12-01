# 28 · Relational databases and SQL for a sequencing lab

> **Why this chapter:** "relational databases" is listed as a plus in the job ad. In a diagnostic core you meet
> them as the LIMS (sample tracking), the in-house variant database (local allele frequencies, previous
> classifications), run/QC dashboards and audit trails.
> **Exercises:** `exercises/28_sql/ex28_sql.py` (sqlite3) and `ex28_sql.R` (DBI + RSQLite).

---

## 1. Why a database instead of files?

| Need | Flat files (TSV/VCF) | Relational DB |
|---|---|---|
| Many users writing at once | Race conditions | Transactions, locking |
| "Every BRCA2 variant we ever reported, in which patients" | grep over thousands of VCFs | One indexed query |
| Consistency (no call for a sample that does not exist) | Hope | **Constraints**: PRIMARY KEY, FOREIGN KEY, UNIQUE, CHECK, NOT NULL |
| Audit trail (who changed a classification, when) | Hard | History tables, triggers |
| Analysis of large matrices | Good (Parquet, HDF5, Zarr) | Poor — keep big numeric data out of the DB |

Rule of thumb: **metadata, results and decisions** go in a DB; **bulk data** (BAM, CRAM, count matrices)
stay in files, and the DB stores their path and checksum.

---

## 2. Designing the schema (normalisation)

The exercise uses five tables:

```
patients (patient_id PK, mrn UNIQUE, sex CHECK)
   1 ── n
samples  (sample_id PK, patient_id FK, run_id FK, assay, qc_pass)
   n ── 1
runs     (run_id PK, instrument, run_date, pipeline_version)

samples n ── m variants   via   calls (sample_id FK, variant_id FK, gt, depth, vaf CHECK 0..1,
                                       PK (sample_id, variant_id))
variants (variant_id PK, chrom, pos, ref, alt, gene, UNIQUE(chrom,pos,ref,alt))
```

- **One fact in one place** (third normal form): the instrument belongs to the run, not repeated in every
  sample row; the variant definition is stored once, calls reference it.
- **Normalise variants before inserting** (left-align, split multi-allelics — chapter 9). Otherwise the
  `UNIQUE(chrom,pos,ref,alt)` key lets the same variant exist twice and your in-house frequency is wrong.
- Use a **surrogate key** (`variant_id`) for joins and a **natural unique key** to prevent duplicates.
- Store genome build explicitly (a `reference` column or one DB per build).
- **Never delete diagnostic decisions**: keep a classification history table (`variant_id, class, who, when`).

---

## 3. SQL you must be able to write on a whiteboard

```sql
-- join + aggregate
SELECT r.instrument, COUNT(*) AS n, SUM(1 - s.qc_pass) AS qc_fail
FROM samples s JOIN runs r ON r.run_id = s.run_id
GROUP BY r.instrument;

-- filter on aggregates: HAVING (WHERE filters rows before grouping)
SELECT run_id, AVG(depth) FROM calls JOIN samples USING (sample_id)
GROUP BY run_id HAVING AVG(depth) < 100;

-- CTE + in-house allele frequency
WITH n AS (SELECT COUNT(*) AS n FROM samples WHERE qc_pass = 1)
SELECT variant_id, SUM(CASE gt WHEN '1/1' THEN 2 ELSE 1 END) * 1.0 / (2 * n.n) AS af
FROM calls JOIN samples USING (sample_id), n
WHERE qc_pass = 1 GROUP BY variant_id;

-- latest row per group: window function
SELECT * FROM (SELECT *, ROW_NUMBER() OVER (PARTITION BY instrument ORDER BY run_date DESC) rk FROM runs)
WHERE rk = 1;

-- rows in A without a match in B: anti-join
SELECT s.sample_id FROM samples s LEFT JOIN calls c USING (sample_id) WHERE c.sample_id IS NULL;
```

Pitfalls interviewers like:
- `INNER JOIN` silently drops samples with no calls; `LEFT JOIN` keeps them with NULLs.
- Joining on a non-unique key **multiplies rows** (same trap as pandas/dplyr — chapter 5).
- `COUNT(*)` counts rows, `COUNT(col)` ignores NULLs, `COUNT(DISTINCT col)` counts unique values.
- Integer division: `SUM(x) / COUNT(*)` can be integer in SQLite/PostgreSQL → multiply by `1.0`.
- `NULL = NULL` is not TRUE; use `IS NULL`.

---

## 4. Indexes (exercise section 5)

Without an index, `WHERE variant_id = ?` scans the table; with a **B-tree index** it is a logarithmic search.
In the exercise: ~1170 ms → 8 ms for 2000 lookups. Check with `EXPLAIN QUERY PLAN` (SQLite) or
`EXPLAIN ANALYZE` (PostgreSQL). Indexes cost space and slow down inserts: index the columns you filter and join on.
Genomic range queries (`pos BETWEEN a AND b` per chromosome) need a composite index `(chrom, pos)`; for
overlap queries on intervals, use binning schemes (UCSC bin), PostgreSQL range types or keep them in tabix/BED.

---

## 5. Integrity and transactions (exercise section 6)

- `PRAGMA foreign_keys = ON` — SQLite does not enforce foreign keys by default.
- A load of a run's calls must be **atomic**: either everything is inserted or nothing (`BEGIN ... COMMIT` /
  `ROLLBACK`; `with con:` in Python, `dbWithTransaction()` in R).
- `CHECK (vaf BETWEEN 0 AND 1)` stops impossible values at the door — the cheapest QC you will ever write.

---

## 6. Security: parameterised queries (exercise section 7)

`f"... WHERE gene = '{x}'"` with `x = "BRCA1' OR '1'='1"` returns **all** rows. Always pass values as
parameters (`?` in sqlite3/RSQLite, `%s` in psycopg, `$1` in RPostgres). Patient data in a DB also means:
role-based access, encryption at rest, backups tested by restoring, logging who queried what (GDPR).

---

## 7. Which database?

| System | When |
|---|---|
| **SQLite** | Single file, no server; local tools, tests, pipelines writing a results DB |
| **PostgreSQL** | Multi-user production (LIMS backends, variant DBs); rich types, JSONB, window functions |
| MySQL / MariaDB | Common in existing LIMS / web apps |
| **DuckDB** | Analytical queries on Parquet/CSV without loading; columnar, very fast aggregates |
| Graph/NoSQL (Neo4j, MongoDB) | Rarely needed; mention only if the data is truly a graph/document |

Accessing from code: Python `sqlite3`, `psycopg`, SQLAlchemy, `pandas.read_sql`; R `DBI` + `RSQLite`/
`RPostgres`, `dbplyr` (write dplyr, get SQL). Version the schema with migrations (Alembic, Flyway, sqitch).

---

## 8. Interview questions

1. *Design a database to store variants from all diagnostic samples and compute in-house frequencies.*
   → the schema above; normalised variants; frequencies from QC-passed, **unrelated** samples (remove
   relatives and duplicates of the same patient!), per assay (exome vs panel denominators differ).
2. *A query got slow as the table grew to 50 M rows.* → `EXPLAIN`, add/adjust indexes, avoid functions on
   indexed columns in WHERE, paginate, pre-aggregate.
3. *How do you keep track of reclassifications?* → append-only history table + latest-per-variant view
   (window function), never UPDATE in place without audit.
4. *Two pipelines write to the same DB at once.* → transactions, unique constraints for idempotent loads
   (`INSERT ... ON CONFLICT DO NOTHING`), one load per run ID.
