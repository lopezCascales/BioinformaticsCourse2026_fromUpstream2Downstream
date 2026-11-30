#!/usr/bin/env bash
# Chapter 05 — the same table work on the command line.
# Run after ex05_tables.py (needs data/counts.tsv, data/annotation.tsv, data/samplesheet.tsv)
# Run: bash ex05_cli.sh
set -euo pipefail
cd "$(dirname "$0")"

echo "== 1. Strip Ensembl versions (keep header)"
awk -F'\t' -v OFS='\t' 'NR==1 {print; next} {sub(/\.[0-9]+$/, "", $1); print}' \
    data/counts.tsv > data/counts.noversion.tsv
head -3 data/counts.noversion.tsv

echo "== 2. Join with annotation (join needs both inputs sorted on the key)"
tail -n +2 data/counts.noversion.tsv | sort -t $'\t' -k1,1 > /tmp/c.sorted
tail -n +2 data/annotation.tsv       | sort -t $'\t' -k1,1 > /tmp/a.sorted
join -t $'\t' /tmp/a.sorted /tmp/c.sorted > data/joined.tsv    # gene_id symbol S1..S4
echo "joined rows: $(wc -l < data/joined.tsv)"

echo "== Anti-join: genes without annotation"
join -t $'\t' -v 2 /tmp/a.sorted /tmp/c.sorted | cut -f1

echo "== 3. Sum duplicated symbols (group-by in awk)"
awk -F'\t' -v OFS='\t' '{for (i=3; i<=NF; i++) s[$2,i]+=$i; n[$2]=NF}
     END {for (g in n) {line=g; for (i=3; i<=n[g]; i++) line=line OFS s[g,i]; print line}}' \
    data/joined.tsv | sort

echo "== Wide -> long for one symbol"
awk -F'\t' -v OFS='\t' 'NR==1 {for (i=2; i<=NF; i++) h[i]=$i; next}
     $1=="ENSG00000141510" {for (i=2; i<=NF; i++) print $1, h[i], $i}' data/counts.noversion.tsv

echo "== Which samples are 'treat'? (trailing spaces stripped)"
awk -F'\t' 'NR>1 {gsub(/ +$/, "", $1); if ($2=="treat") print $1}' data/samplesheet.tsv

# YOUR TURN
# 1. Compute the mean count per gene with awk and keep genes with mean > 200.
# 2. Use `datamash -H groupby 2 sum 3` (install datamash) on a long table.
