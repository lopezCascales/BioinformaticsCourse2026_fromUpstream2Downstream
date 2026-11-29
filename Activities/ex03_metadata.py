"""Chapter 03 — Cleaning messy metadata (Python)
Run: python ex03_metadata.py
Requires: pandas
"""
import re
import numpy as np
import pandas as pd

meta = pd.DataFrame({
    "sample_id": ["S01", "S02", "s03 ", "S04", "S05", "S06", "S07", "S08"],
    "study":     ["GSE1", "GSE1", "GSE2", "GSE2", "GSE3", "GSE3", "GSE4", "GSE5"],
    "stage":     ["Stage II", "stage_2", "II", "Stage IIIa", "3", "stage iv", "NA", ""],
    "sex":       ["Female", "F", "female", "M", "male", None, "Male ", "unknown"],
    "age":       ["54", "61 years", "47", "n/a", "70", "38", "59y", "66"],
})
print(meta, "\n")

MISSING = {"", "na", "n/a", "unknown", "none", "null"}
ROMAN = {"i": 1, "ii": 2, "iii": 3, "iv": 4}


def clean_text(s: pd.Series) -> pd.Series:
    s = s.astype("string").str.strip().str.lower()
    return s.where(~s.isin(MISSING))


def harmonise_sex(s):
    return clean_text(s).map({"f": "female", "female": "female",
                              "m": "male", "male": "male"})


def harmonise_stage(s):
    def one(v):
        if pd.isna(v):
            return np.nan
        v = re.sub(r"stage|[ _]", "", v)
        v = re.sub(r"[abc]$", "", v)
        n = int(v) if v.isdigit() else ROMAN.get(v)
        return f"stage_{n}" if n else np.nan
    return clean_text(s).map(one)


def harmonise_age(s):
    return pd.to_numeric(clean_text(s).str.replace(r"[^0-9.]", "", regex=True),
                         errors="coerce")


clean = meta.assign(
    sample_id=meta["sample_id"].str.strip().str.upper(),
    stage=harmonise_stage(meta["stage"]),
    sex=harmonise_sex(meta["sex"]),
    age=harmonise_age(meta["age"]),
)
print(clean, "\n")

# Validation
assert not clean["sample_id"].duplicated().any()
assert clean["stage"].dropna().isin([f"stage_{i}" for i in range(1, 5)]).all()

counts_cols = ["S01", "S02", "S03", "S04", "S05", "S06", "S07", "S09"]
print("In metadata but not in counts:", sorted(set(clean.sample_id) - set(counts_cols)))
print("In counts but not in metadata:", sorted(set(counts_cols) - set(clean.sample_id)))
print("\nMissing values:\n", clean.isna().sum())
print("\nStage x study:\n", pd.crosstab(clean.stage.fillna("NA"), clean.study))

# ---------------------------------------------------------------
# YOUR TURN
# 1. Map a 'tissue' column to UBERON IDs with a dictionary.
# 2. Use difflib.get_close_matches to suggest mappings for unrecognised values
#    and save them to a CSV for human review.
# 3. Read real metadata from GEO with GEOparse (pip install GEOparse) and clean it.
# ---------------------------------------------------------------
