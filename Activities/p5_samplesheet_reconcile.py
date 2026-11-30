"""Problem 5 (≈30 min) — Reconcile a LIMS export with the sequencer sample sheet.
Report: samples missing on either side, duplicated IDs, index mismatches, and sex mismatches
between LIMS and a sex-check result. Normalise IDs first (case, whitespace, leading zeros?).
Run: python p5_samplesheet_reconcile.py
"""
import io
import pandas as pd

LIMS = """sample_id,patient,index,sex
DNA-001,PAT-A,ACGTACGT,F
DNA-002,PAT-B,TGCATGCA,M
dna-003 ,PAT-C,GGGGCCCC,F
DNA-004,PAT-D,CCCCGGGG,M
DNA-006,PAT-F,AATTCCGG,F
"""
SHEET = """Sample_ID,index
DNA-001,ACGTACGT
DNA-002,TGCATGCA
DNA-003,GGGGCCCC
DNA-004,CCCCGGGA
DNA-005,TTTTAAAA
DNA-005,TTTTAAAA
"""
SEXCHECK = """sample_id,inferred_sex
DNA-001,F
DNA-002,F
DNA-003,F
DNA-004,M
"""


def norm_id(s):
    return s.str.strip().str.upper()


def reconcile(lims, sheet, sexcheck):
    lims = lims.assign(sample_id=norm_id(lims.sample_id))
    sheet = sheet.rename(columns={"Sample_ID": "sample_id"}).assign(sample_id=lambda d: norm_id(d.sample_id))
    report = []
    for name, df in (("LIMS", lims), ("sample sheet", sheet)):
        for sid in df.sample_id[df.sample_id.duplicated()].unique():
            report.append(("DUPLICATE", sid, f"in {name}"))
    l_ids, s_ids = set(lims.sample_id), set(sheet.sample_id)
    report += [("MISSING_IN_SHEET", s, "in LIMS only") for s in sorted(l_ids - s_ids)]
    report += [("MISSING_IN_LIMS", s, "on sample sheet only") for s in sorted(s_ids - l_ids)]
    m = lims.merge(sheet.drop_duplicates("sample_id"), on="sample_id", suffixes=("_lims", "_sheet"))
    for _, r in m[m.index_lims != m.index_sheet].iterrows():
        report.append(("INDEX_MISMATCH", r.sample_id, f"LIMS {r.index_lims} vs sheet {r.index_sheet}"))
    sx = lims.merge(sexcheck.assign(sample_id=norm_id(sexcheck.sample_id)), on="sample_id")
    for _, r in sx[sx.sex != sx.inferred_sex].iterrows():
        report.append(("SEX_MISMATCH", r.sample_id, f"declared {r.sex}, inferred {r.inferred_sex} -> possible swap"))
    return pd.DataFrame(report, columns=["issue", "sample_id", "detail"])


rep = reconcile(pd.read_csv(io.StringIO(LIMS)), pd.read_csv(io.StringIO(SHEET)), pd.read_csv(io.StringIO(SEXCHECK)))
print(rep.to_string(index=False))

# ---------------------------------------------------------------- tests
issues = set(zip(rep.issue, rep.sample_id))
assert ("DUPLICATE", "DNA-005") in issues
assert ("MISSING_IN_SHEET", "DNA-006") in issues and ("MISSING_IN_LIMS", "DNA-005") in issues
assert ("INDEX_MISMATCH", "DNA-004") in issues and ("SEX_MISMATCH", "DNA-002") in issues
assert ("MISSING_IN_SHEET", "DNA-003") not in issues          # 'dna-003 ' normalised correctly
print("all tests passed")
# Talking points: never 'fix' silently — report and stop the run; who owns the truth (LIMS);
# make the check part of the pipeline's first step.
