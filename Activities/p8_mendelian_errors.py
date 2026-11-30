"""Problem 8 (≈30 min) — Mendelian error rate per trio; flag possible sample swaps / wrong parentage.
Input: long table family, sample, role (proband/mother/father), sex, variant, genotype (0/0, 0/1, 1/1, ./.)
Rules: autosomes -> child must get one allele from each parent.
       chrX in a male proband -> his single X comes from the mother (father irrelevant).
No-calls are skipped (not errors). Report errors / informative sites per trio.
Run: python p8_mendelian_errors.py
"""
import random
from collections import defaultdict

import pandas as pd


def alleles(gt):
    return None if "." in gt else tuple(int(a) for a in gt.replace("|", "/").split("/"))


def is_mendelian(child, mother, father, chrom, child_sex):
    c, m, f = alleles(child), alleles(mother), alleles(father)
    if chrom == "chrX" and child_sex == "M":
        if c is None or m is None:
            return None
        hemi = set(c)                       # male X may be written 1/1 or 1
        return len(hemi) == 1 and next(iter(hemi)) in m
    if None in (c, m, f):
        return None
    a, b = c
    return (a in m and b in f) or (b in m and a in f)


def simulate(seed=8):
    rng = random.Random(seed)
    rows = []
    variants = [f"chr{rng.randint(1, 22)}:{rng.randint(1, 10**8)}" for _ in range(400)] + \
               [f"chrX:{rng.randint(1, 10**8)}" for _ in range(50)]
    for fam, swapped in [("FAM1", False), ("FAM2", False), ("FAM3", True)]:
        for v in variants:
            chrom = v.split(":")[0]
            m = (rng.random() < 0.4, rng.random() < 0.4)
            f = (rng.random() < 0.4, rng.random() < 0.4)
            if chrom == "chrX":
                f = (f[0],)
                child = (rng.choice(m),)
            else:
                child = (rng.choice(m), rng.choice(f))
            if swapped and chrom != "chrX":        # unrelated 'father'
                f = (rng.random() < 0.4, rng.random() < 0.4)
            g = lambda t: "/".join(str(int(x)) for x in sorted(t)) if len(t) == 2 else str(int(t[0]))
            for role, sex, gt in [("proband", "M", child), ("mother", "F", m), ("father", "M", f)]:
                s = g(gt)
                if rng.random() < 0.005 and len(gt) == 2:      # genotyping error
                    s = rng.choice(["0/0", "0/1", "1/1"])
                if rng.random() < 0.02:
                    s = "./."
                rows.append((fam, f"{fam}_{role}", role, sex, v, s))
    return pd.DataFrame(rows, columns=["family", "sample", "role", "sex", "variant", "gt"])


def mendel_report(df):
    out = []
    for fam, d in df.groupby("family"):
        w = d.pivot(index="variant", columns="role", values="gt")
        sex = d.loc[d.role == "proband", "sex"].iloc[0]
        res = [is_mendelian(r.proband, r.mother, r.father, v.split(":")[0], sex) for v, r in w.iterrows()]
        informative = [x for x in res if x is not None]
        errors = sum(not x for x in informative)
        rate = errors / len(informative)
        out.append(dict(family=fam, sites=len(informative), errors=errors, error_rate=round(rate, 3),
                        flag="CHECK PARENTAGE / SAMPLE SWAP" if rate > 0.05 else ""))
    return pd.DataFrame(out)


df = simulate()
print(mendel_report(df).to_string(index=False))

# ---------------------------------------------------------------- tests
assert is_mendelian("0/1", "0/0", "1/1", "chr1", "M") is True
assert is_mendelian("1/1", "0/1", "0/0", "chr1", "M") is False
assert is_mendelian("0/1", "./.", "0/0", "chr1", "M") is None
assert is_mendelian("1", "0/1", "0", "chrX", "M") is True          # male X from mother
assert is_mendelian("1", "0/0", "1", "chrX", "M") is False         # can't come from father
rep = mendel_report(df).set_index("family")
assert rep.loc["FAM3", "flag"] and not rep.loc["FAM1", "flag"]
print("all tests passed")
# Talking points: expected background error rate from genotyping errors (~0.1-1%), de novo
# variants are 'Mendelian errors' too (~1-2 coding per exome); confirm with somalier relate / IBD.
