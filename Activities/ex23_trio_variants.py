"""Chapter 23 — From a trio VCF to a short candidate list, with simplified ACMG points.
Run: python ex23_trio_variants.py
Requires: pandas, pysam (VariantFile). Input: data/trio.vcf (SYNTHETIC teaching data)

Proband is MALE (relevant for chrX). Steps:
  1. Parse + split multi-allelic records
  2. Genotype-level QC (DP, GQ, allele balance)
  3. Population frequency filter
  4. Inheritance: de novo, AR homozygous, compound heterozygous, X-linked hemizygous
  5. Simplified ACMG/AMP points (Tavtigian et al. 2020 Bayesian framework)
  6. Benchmark calls vs a truth set (precision / recall / F1, like hap.py)
"""
import pandas as pd
import pysam

SAMPLES = ["PROBAND", "MOTHER", "FATHER"]

# ---------------------------------------------------------------
# 1. Parse (one row per ALT allele = split multi-allelics)
# ---------------------------------------------------------------
rows = []
with pysam.VariantFile("data/trio.vcf") as vcf:
    for rec in vcf:
        for ai, alt in enumerate(rec.alts, start=1):
            row = dict(chrom=rec.chrom, pos=rec.pos, ref=rec.ref, alt=alt,
                       filter=";".join(rec.filter.keys()) or "PASS",
                       **{k: rec.info.get(k) for k in
                          ["GENE", "CSQ", "HGVSc", "AF_GNOMAD", "CLNSIG", "REVEL", "LOEUF", "MOI"]})
            for s in SAMPLES:
                call = rec.samples[s]
                gt = call["GT"]
                # dosage of THIS alt allele (0, 1, 2; hemizygous calls have one allele)
                row[f"{s}_dose"] = sum(1 for a in gt if a == ai)
                row[f"{s}_ploidy"] = len(gt)
                ad = call["AD"]
                row[f"{s}_DP"] = call["DP"]
                row[f"{s}_GQ"] = call["GQ"]
                row[f"{s}_AB"] = ad[ai] / sum(ad) if sum(ad) else 0.0
            rows.append(row)
v = pd.DataFrame(rows)
v["id"] = v.chrom + ":" + v.pos.astype(str) + ":" + v.ref + ">" + v.alt
print(f"{len(v)} allele records ({v.groupby(['chrom','pos']).ngroups} VCF lines)\n")

# ---------------------------------------------------------------
# 2. Genotype QC on the proband (+ parents must be callable for de novo)
# ---------------------------------------------------------------
def het_ab_ok(ab):
    return 0.25 <= ab <= 0.75

v["qc_fail"] = ""
v.loc[v["filter"] != "PASS", "qc_fail"] += "FILTER;"
v.loc[v.PROBAND_DP < 10, "qc_fail"] += "DP<10;"
v.loc[v.PROBAND_GQ < 20, "qc_fail"] += "GQ<20;"
het = (v.PROBAND_dose == 1) & (v.PROBAND_ploidy == 2)
v.loc[het & ~v.PROBAND_AB.apply(het_ab_ok), "qc_fail"] += "AB;"
print("QC failures:\n", v.loc[v.qc_fail != "", ["id", "GENE", "qc_fail"]].to_string(index=False), "\n")
v = v[v.qc_fail == ""].copy()

# ---------------------------------------------------------------
# 3. Frequency filter: AD/XL < 0.1 %, AR < 1 %  (absent = -1)
# ---------------------------------------------------------------
af = v.AF_GNOMAD.where(v.AF_GNOMAD >= 0, 0)
max_af = v.MOI.map({"AD": 0.001, "XL": 0.001, "AR": 0.01})
print("Removed as too common:", list(v.loc[af > max_af, "GENE"] + " " + v.loc[af > max_af, "HGVSc"]), "\n")
v = v[af <= max_af].copy()

# ---------------------------------------------------------------
# 4. Inheritance patterns (proband is male)
# ---------------------------------------------------------------
def parent_callable(r, p):
    return r[f"{p}_DP"] >= 10 and r[f"{p}_GQ"] >= 20

def inheritance(r):
    pd_, m, f = r.PROBAND_dose, r.MOTHER_dose, r.FATHER_dose
    if r.chrom == "chrX" and r.PROBAND_ploidy == 1 and pd_ == 1:
        return "X-linked hemizygous (maternal)" if m >= 1 else "X-linked hemizygous (de novo?)"
    if pd_ == 1 and m == 0 and f == 0:
        if parent_callable(r, "MOTHER") and parent_callable(r, "FATHER"):
            return "de novo"
        return "de novo? (parent low coverage)"
    if pd_ == 2 and m == 1 and f == 1:
        return "AR homozygous"
    if pd_ == 1:
        return "inherited het (" + ("maternal" if m else "paternal") + ")"
    return "other"

v["inheritance"] = v.apply(inheritance, axis=1)

# compound het: >= 2 hets in the same AR gene, at least one from each parent
v["comp_het"] = False
for gene, g in v[(v.MOI == "AR") & (v.PROBAND_dose == 1)].groupby("GENE"):
    if (g.MOTHER_dose > 0).any() and (g.FATHER_dose > 0).any() and len(g) >= 2:
        v.loc[g.index, "comp_het"] = True
v.loc[v.comp_het, "inheritance"] = "AR compound het"

def fits_moi(r):
    if r.MOI == "AD":
        return r.inheritance.startswith("de novo")      # assuming unaffected parents
    if r.MOI == "AR":
        return r.inheritance in ("AR homozygous", "AR compound het")
    if r.MOI == "XL":
        return r.inheritance.startswith("X-linked")
    return False

v["fits"] = v.apply(fits_moi, axis=1)
print(v[["GENE", "HGVSc", "CSQ", "MOI", "inheritance", "fits"]].to_string(index=False), "\n")
cand = v[v.fits].copy()

# ---------------------------------------------------------------
# 5. Simplified ACMG/AMP points  (EDUCATIONAL — not a clinical classifier)
#    very strong = 8, strong = 4, moderate = 2, supporting = 1; benign negative
#    P >= 10, LP 6-9, VUS 0-5, LB -1..-6, B <= -7
# ---------------------------------------------------------------
LOF = {"stop_gained", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant"}

def acmg(r):
    ev = []
    # PVS1: null variant where LoF is the disease mechanism. For AR genes LoF is the mechanism
    # by definition; for AD/XL we use LOEUF < 0.6 as a crude haploinsufficiency proxy.
    if r.CSQ in LOF and (r.MOI == "AR" or r.LOEUF < 0.6):
        ev.append(("PVS1", 8))
    # PM2 (ClinGen SVI: applied at supporting strength). Recessive genes tolerate higher AF.
    pm2_max = 0.001 if r.MOI == "AR" else 0.0001
    if r.AF_GNOMAD < pm2_max:                             # -1 = absent also passes
        ev.append(("PM2_Supporting", 1))
    if r.inheritance == "de novo":
        ev.append(("PS2_Moderate", 2))                    # de novo, parentage NOT confirmed
    if r.inheritance == "AR compound het":
        ev.append(("PM3", 2))                             # in trans with a pathogenic variant
    if r.inheritance == "AR homozygous":
        ev.append(("PM3_Supporting", 1))                  # homozygous counts less than in trans
    if r.REVEL >= 0.7:
        ev.append(("PP3", 1))
    if r.REVEL >= 0 and r.REVEL < 0.29:
        ev.append(("BP4", -1))
    pts = sum(p for _, p in ev)
    cls = ("Pathogenic" if pts >= 10 else "Likely pathogenic" if pts >= 6 else
           "VUS" if pts >= 0 else "Likely benign" if pts >= -6 else "Benign")
    return pd.Series({"evidence": ",".join(e for e, _ in ev), "points": pts, "class": cls})

cand = cand.join(cand.apply(acmg, axis=1))
cols = ["GENE", "HGVSc", "CSQ", "inheritance", "CLNSIG", "evidence", "points", "class"]
print("Candidates:\n", cand[cols].sort_values("points", ascending=False).to_string(index=False))
print("""
Notes:
 - CFTR c.3200G>A gets PM3 because it is in trans with a (likely) pathogenic frameshift.
 - SCN1A de novo: PS2 becomes Strong (4 points) once maternity/paternity are confirmed -> LP.
 - ClinVar 'Pathogenic' is NOT an ACMG criterion by itself (PP5 was retired by ClinGen SVI):
   review the submitted evidence (functional PS3, case data PS4, segregation PP1) instead.""")

# ---------------------------------------------------------------
# 6. Benchmarking a caller against a truth set (GIAB-style)
# ---------------------------------------------------------------
truth = {"chr1:100:A>G", "chr1:200:C>T", "chr1:300:G>A", "chr1:400:T>C", "chr1:500:AT>A",
         "chr1:600:G>GC", "chr1:700:C>A", "chr1:800:CAG>C"}
calls = {"chr1:100:A>G", "chr1:200:C>T", "chr1:300:G>A", "chr1:400:T>C", "chr1:500:AT>A",
         "chr1:650:G>T", "chr1:800:CAG>C", "chr1:900:A>T"}

def is_snv(k):
    ref, alt = k.split(":")[2].split(">")
    return len(ref) == len(alt) == 1

print("\nBenchmark (exact allele match):")
for label, sel in [("SNV", is_snv), ("INDEL", lambda k: not is_snv(k))]:
    t, c = {k for k in truth if sel(k)}, {k for k in calls if sel(k)}
    tp, fp, fn = len(t & c), len(c - t), len(t - c)
    prec, rec = tp / (tp + fp), tp / (tp + fn)
    print(f"  {label:<5} TP={tp} FP={fp} FN={fn}  precision={prec:.2f} recall={rec:.2f} "
          f"F1={2*prec*rec/(prec+rec):.2f}")

# ---------------------------------------------------------------
# YOUR TURN
# 1. Re-run step 2 with DP >= 20. Which candidate disappears? Is that acceptable for WES?
# 2. The SKI de novo failed QC (DP 4). What would you do in the lab? (Hint: Sanger / re-sequence)
# 3. Add a check for Mendelian errors (e.g. proband 1/1 with a 0/0 parent).
# 4. Real tools: bcftools +mendelian, slivar (inheritance expressions), Exomiser (phenotype ranking).
# ---------------------------------------------------------------
