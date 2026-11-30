"""Create a small panel BED and per-base depth files for 3 samples (S3 has a capture dropout).
Run: python make_test_data.py"""
import os
import numpy as np

rng = np.random.default_rng(25)
os.makedirs("data", exist_ok=True)
targets = [("chr7", 117480000, 117480250, "CFTR_ex1"), ("chr7", 117504200, 117504400, "CFTR_ex2"),
           ("chr13", 32315400, 32315700, "BRCA2_ex2"), ("chr17", 43044200, 43044500, "BRCA1_ex24")]
with open("data/panel.bed", "w") as fh:
    for t in targets:
        fh.write("\t".join(map(str, t)) + "\n")

for sample, mean in [("S1", 120), ("S2", 60), ("S3", 90)]:
    with open(f"data/{sample}.depth.tsv", "w") as fh:
        for chrom, s, e, name in targets:
            pos = np.arange(s + 1, e + 1)
            edge = np.minimum(pos - s, e - pos + 1)                 # coverage drops at exon edges
            d = rng.poisson(mean * np.clip(edge / 40, 0.15, 1))
            if sample == "S3" and name == "BRCA2_ex2":
                d[100:160] = rng.poisson(4, 60)                       # GC-rich dropout
            for p, x in zip(pos, d):
                fh.write(f"{chrom}\t{p}\t{x}\n")
print("wrote data/panel.bed and data/S{1,2,3}.depth.tsv")
