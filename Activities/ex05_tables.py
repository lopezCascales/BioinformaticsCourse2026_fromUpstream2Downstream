"""Chapter 05 — Processing files and tables (pandas).
Run: python ex05_tables.py
Requires: pandas (pyarrow optional for Parquet)
"""
import os
import numpy as np
import pandas as pd

os.makedirs("data", exist_ok=True)
rng = np.random.default_rng(5)

# ---------------------------------------------------------------
# 0. Write messy inputs (the kind of files you receive)
# ---------------------------------------------------------------
genes = ["ENSG00000111640.15", "ENSG00000141510.18", "ENSG00000146648.20",
         "ENSG00000105974.12", "ENSG00000999999.1", "ENSG00000280071.3"]
samples = ["S1", "S2", "S3", "S4"]
counts = pd.DataFrame(rng.poisson(200, (len(genes), 4)), index=genes, columns=samples)
counts.index.name = "gene_id"
counts.to_csv("data/counts.tsv", sep="\t")

pd.DataFrame({
    "gene_id": ["ENSG00000111640", "ENSG00000141510", "ENSG00000146648",
                "ENSG00000105974", "ENSG00000280071"],          # ENSG00000999999 missing
    "symbol":  ["GAPDH", "TP53", "EGFR", "CAV1", "GAPDH"],      # GAPDH twice (one-to-many)
}).to_csv("data/annotation.tsv", sep="\t", index=False)

pd.DataFrame({"sample": ["S1 ", "S2", "S3", "S4"],                # trailing space!
              "condition": ["ctrl", "ctrl", "treat", "treat"]}
             ).to_csv("data/samplesheet.tsv", sep="\t", index=False)

# ---------------------------------------------------------------
# 1. Read with explicit types and clean keys
# ---------------------------------------------------------------
counts = pd.read_csv("data/counts.tsv", sep="\t", index_col="gene_id")
annot = pd.read_csv("data/annotation.tsv", sep="\t", dtype=str)
sheet = pd.read_csv("data/samplesheet.tsv", sep="\t", dtype=str)
sheet["sample"] = sheet["sample"].str.strip()

counts.index = counts.index.str.replace(r"\.\d+$", "", regex=True)   # strip versions
assert counts.index.is_unique

# anti-join: which genes have no annotation?
unmapped = counts.index.difference(annot["gene_id"])
print("Unmapped genes:", list(unmapped))

# ---------------------------------------------------------------
# 2. One-to-many mapping, handled explicitly
# ---------------------------------------------------------------
dup = annot[annot["symbol"].duplicated(keep=False)]
print("Symbols mapping to >1 Ensembl ID:\n", dup.to_string(index=False))

joined = counts.join(annot.set_index("gene_id"), how="inner")
by_symbol = joined.groupby("symbol")[samples].sum()               # decision: sum counts
print(f"\nRows: {len(counts)} Ensembl -> {len(joined)} mapped -> {len(by_symbol)} symbols")

# Make the join fail loudly if a key is duplicated:
try:
    counts.reset_index().merge(annot.assign(gene_id=annot.gene_id.replace(
        "ENSG00000280071", "ENSG00000111640")), on="gene_id", validate="one_to_one")
except pd.errors.MergeError as e:
    print("validate='one_to_one' caught it:", str(e)[:60], "...")

# ---------------------------------------------------------------
# 3. Wide -> long, join metadata, group-by
# ---------------------------------------------------------------
long = (by_symbol.reset_index()
        .melt(id_vars="symbol", var_name="sample", value_name="count")
        .merge(sheet, on="sample", how="left", validate="many_to_one"))
assert long["condition"].notna().all(), "sample sheet did not match all columns"
summary = long.groupby(["symbol", "condition"])["count"].agg(["mean", "std"]).round(1)
print("\n", summary)

# ---------------------------------------------------------------
# 4. Long -> wide round trip
# ---------------------------------------------------------------
back = long.pivot(index="symbol", columns="sample", values="count")[samples]
assert back.equals(by_symbol), "round trip failed"
print("\nRound trip wide -> long -> wide: OK")

# ---------------------------------------------------------------
# 5. Storage formats
# ---------------------------------------------------------------
big = pd.DataFrame(rng.poisson(50, (20000, 12)),
                   index=[f"ENSG{i:011d}" for i in range(20000)],
                   columns=[f"S{j}" for j in range(12)])
big.to_csv("data/big.tsv", sep="\t"); big.to_csv("data/big.tsv.gz", sep="\t")
sizes = {f: os.path.getsize(f"data/{f}") // 1024 for f in ["big.tsv", "big.tsv.gz"]}
try:
    big.to_parquet("data/big.parquet"); sizes["big.parquet"] = os.path.getsize("data/big.parquet") // 1024
except ImportError:
    pass
print("File sizes (KB):", sizes)

# ---------------------------------------------------------------
# YOUR TURN
# 1. Instead of summing duplicated symbols, keep the Ensembl ID with the highest mean.
# 2. Read data/big.tsv.gz with polars (pip install polars) and time it vs pandas.
# 3. Convert by_symbol + sheet into an AnnData and save it as .h5ad (chapter 16).
# ---------------------------------------------------------------
