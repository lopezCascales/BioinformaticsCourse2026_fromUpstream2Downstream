# 05 · Processing Files and Tables

## Learning goals

- Move between **wide** (gene × sample) and **long / tidy** (one row per gene–sample) tables.
- Join tables safely, detecting rows that **don't** match (anti-joins).
- Map identifiers (Ensembl ↔ symbol), handling version suffixes and one-to-many mappings.
- Read large or compressed files efficiently, and choose a sensible storage format.
- Do quick work on the command line with `awk`, `cut`, `sort`, `join`.

---

## 1. Wide vs long

```
WIDE (matrix)                    LONG (tidy)
gene    S1  S2  S3               gene   sample  count
GAPDH   900 850 910              GAPDH  S1      900
TP53    12  30  25               GAPDH  S2      850
                                 ...
```

- **Wide** is what DE tools want (`DESeq2`, `pydeseq2`, `limma`): genes × samples.
- **Long** is what plotting and group-by summaries want (`ggplot2`, `seaborn`, `dplyr`).

| Operation | R (tidyverse) | R (data.table) | Python (pandas) | Python (polars) |
|---|---|---|---|---|
| wide → long | `pivot_longer()` | `melt()` | `df.melt()` | `df.unpivot()` |
| long → wide | `pivot_wider()` | `dcast()` | `df.pivot_table()` | `df.pivot()` |

## 2. Joins

| Join | Keeps |
|---|---|
| inner | only keys present in both |
| left | all rows of the left table |
| full / outer | all keys from both |
| **anti** | rows of the left table **without** a match — *your debugging tool* |

**Always check after a join:**
1. Row count before vs after. If it **grew**, the key is duplicated on the right (one-to-many).
2. Anti-join both ways: what failed to match, and why (case, whitespace, version suffix, `chr1` vs `1`).
3. `validate="one_to_one"` (pandas) or `relationship = "one-to-one"` (dplyr ≥ 1.1) to make the join fail loudly.

## 3. Identifier mapping

- **Ensembl versions:** `ENSG00000141510.18` → strip `.18` before joining (`sub("\\..*$", "", id)`).
- **One-to-many:** a symbol can map to several Ensembl IDs (e.g. PAR genes, readthrough loci). Decide explicitly: keep the highest-expressed, sum counts, or keep Ensembl IDs and only label with symbols. Never let a join silently duplicate rows.
- **Excel damage:** `SEPT2`, `MARCH1`, `DEC1` become dates. HGNC renamed many of these (e.g. `SEPTIN2`), but old files still contain broken names. Never open gene lists in Excel without forcing text columns.
- Mapping sources: Ensembl BioMart (`biomaRt`, `pybiomart`), `org.Hs.eg.db`/`AnnotationDbi`, `mygene`, g:Profiler `g:Convert`, the GTF itself (most reproducible — same release as your quantification).

## 4. Large and compressed files

| Need | R | Python | CLI |
|---|---|---|---|
| Fast CSV/TSV read | `data.table::fread`, `vroom`, `readr` | `polars.read_csv`, `pandas.read_csv(engine="pyarrow")` | `csvtk`, `xsv`/`qsv` |
| Read `.gz` directly | `fread("x.tsv.gz")` | `pd.read_csv("x.tsv.gz")` | `zcat`, `zgrep` |
| Out of memory | `arrow::open_dataset`, `DuckDB` | `polars.scan_csv` (lazy), `duckdb`, `pd.read_csv(chunksize=)` | `awk` streaming |
| Columnar storage | `arrow::write_parquet` | `df.to_parquet()` | `duckdb` |
| Matrices + metadata | `SummarizedExperiment`, `.rds` | `AnnData` (`.h5ad`), `zarr` | — |

Rules of thumb:
- Text (TSV) for exchange and archiving; **Parquet** for big tables you re-read; **h5ad/rds** for matrices with annotations.
- Store categorical columns as categories/factors: much less memory.
- Never trust column types guessed from the first rows; set `dtype`/`colClasses` for IDs (leading zeros, chromosome `X`).

## 5. Command line essentials

```bash
cut -f1,3 table.tsv                         # columns 1 and 3
awk -F'\t' '$3 > 100' table.tsv             # filter rows
awk -F'\t' 'NR>1 {s[$2]+=$3} END {for (k in s) print k, s[k]}' long.tsv   # group-by sum
sort -k1,1 a.tsv > a.s; sort -k1,1 b.tsv > b.s; join -t $'\t' a.s b.s     # join (needs sorted)
zcat big.tsv.gz | head                       # peek at compressed files
grep -v '^#' file.gtf | awk '$3=="gene"' | wc -l    # count genes in a GTF
```

Specialised tools: `csvtk`, `datamash` (group-by stats), `bioawk` (FASTA/FASTQ/BED-aware awk), `seqkit` (sequences), `bedtools` (intervals, chapter 09), `jq` (JSON).

## 6. Pitfalls

- Sample columns in a different order from the metadata rows: always reorder by ID, never by position.
- `stringsAsFactors`/automatic type inference turning IDs into numbers.
- Windows line endings (`\r`) making the last column fail to match (`dos2unix`, `sed 's/\r$//'`).
- Duplicated header lines after concatenating files with `cat`.

## 7. Exercises — `exercises/05_tables/`

The scripts first **write** messy input files into `data/` (counts with Ensembl versions, an annotation table with a duplicated symbol and a missing gene, a sample sheet with whitespace), then:

1. Strip versions and map IDs → symbols; detect unmapped genes with an anti-join.
2. Resolve the duplicated symbol explicitly (sum counts) and show that a naive join would duplicate rows.
3. Wide → long, join with the sample sheet, group-by summaries per condition.
4. Long → wide again and check it equals the original matrix (round-trip test).
5. Write `.tsv.gz` and Parquet (Python) and compare file sizes.

`ex05_cli.sh` repeats steps 1–3 with `awk`, `sort`, `join` and `cut` only.

## Further reading

- Wickham (2014) *Tidy Data.* J Stat Softw.
- Broman & Woo (2018) *Data Organization in Spreadsheets.* Am Stat.
- Ziemann et al. (2016) *Gene name errors are widespread in the scientific literature.* Genome Biol.
- Tommy Tang — [Be careful when left_join tables with duplicated rows](https://divingintogeneticsandgenomics.com/post/be-careful-when-left-join-tables-with-duplicated-rows/)
- Tommy Tang — [How to separate a comma delimited string into multiple lines in R and python](https://divingintogeneticsandgenomics.com/post/how-to-separate-a-comma-delimited-string-into-multiple-lines-in-r-and-python/)
- Tommy Tang — [Merge featureCount table from RNAseq](https://divingintogeneticsandgenomics.com/post/merge-featurecount-table-from-rnaseq/)
- Tommy Tang — [How to level up: from dealing with one sample to a lot of samples](https://divingintogeneticsandgenomics.com/post/real-life-bioinformatics-skill-deal-with-one-sample-to-a-lot-of-samples/)
- [crazyhottommy/getting-started-with-genomics-tools-and-resources](https://github.com/crazyhottommy/getting-started-with-genomics-tools-and-resources) — Unix, R and Python tools
