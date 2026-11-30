"""Problem 10 (≈35 min) — Merge single-sample VCFs into a genotype matrix; find variants that
segregate with disease in a family (all affected carry it, no unaffected is homozygous-alt... or
carries it, for a dominant model). Missing site in a sample's VCF != hom-ref unless you have gVCF!
Run: python p10_merge_vcfs_segregation.py
"""
from collections import OrderedDict

VCFS = {
    "II-1": "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\nchr2\t500\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\nchr3\t70\t.\tG\tA\t.\tPASS\t.\tGT\t1/1\n",
    "II-2": "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\nchr2\t500\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\nchr5\t10\t.\tT\tC\t.\tPASS\t.\tGT\t0/1\n",
    "I-1":  "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\nchr5\t10\t.\tT\tC\t.\tPASS\t.\tGT\t0/1\n",
    "I-2":  "chr3\t70\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\n",
    "II-3": "chr2\t500\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\nchr3\t70\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\n",
}
AFFECTED = {"II-1": True, "II-2": True, "I-1": True, "I-2": False, "II-3": False}
# Callable regions per sample (as a gVCF would tell you). Outside them: unknown.
NOT_COVERED = {("II-3", "chr1:100")}


def parse(text):
    out = {}
    for line in text.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.split("\t")
        out[f"{f[0]}:{f[1]}:{f[3]}>{f[4]}"] = f[9].split(":")[0]
    return out


def merge(vcfs, not_covered):
    calls = {s: parse(t) for s, t in vcfs.items()}
    sites = sorted({k for c in calls.values() for k in c},
                   key=lambda k: (int(k.split(":")[0][3:]), int(k.split(":")[1])))
    matrix = OrderedDict()
    for site in sites:
        pos = ":".join(site.split(":")[:2])
        matrix[site] = {s: calls[s].get(site, "./." if (s, pos) in not_covered else "0/0") for s in vcfs}
    return matrix


def carrier(gt):
    return None if gt.startswith(".") else any(a != "0" for a in gt.split("/"))


def dominant_segregation(matrix, affected):
    hits = []
    for site, gts in matrix.items():
        ok = True
        for s, gt in gts.items():
            c = carrier(gt)
            if c is None:
                continue                       # unknown: don't reject, but report
            if affected[s] != c:
                ok = False
                break
        if ok:
            hits.append((site, [s for s, g in gts.items() if g.startswith(".")]))
    return hits


m = merge(VCFS, NOT_COVERED)
samples = list(VCFS)
print("site".ljust(16), "  ".join(s.ljust(4) for s in samples), " AC/AN")
for site, gts in m.items():
    called = [g for g in gts.values() if not g.startswith(".")]
    ac = sum(a != "0" for g in called for a in g.split("/")); an = 2 * len(called)
    print(site.ljust(16), "  ".join(gts[s].ljust(4) for s in samples), f" {ac}/{an}")
hits = dominant_segregation(m, AFFECTED)
print("\nSegregates (dominant model):", hits)

# ---------------------------------------------------------------- tests
assert m["chr1:100:A>G"]["II-3"] == "./."         # not covered -> unknown, not hom-ref
assert m["chr5:10:T>C"]["II-1"] == "0/0"
assert [h[0] for h in hits] == ["chr1:100:A>G"]    # carried by all 3 affected, II-3 unknown
assert hits[0][1] == ["II-3"]
print("all tests passed")
# Talking points: without gVCF/joint calling you can't tell 0/0 from no-coverage (that's why
# joint genotyping exists, chapter 23); use bcftools merge / GLnexus in practice; penetrance.
