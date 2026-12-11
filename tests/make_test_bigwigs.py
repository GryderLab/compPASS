#!/usr/bin/env python3
"""Make unstranded coverage bigWigs from the test BAMs (bedtools genomecov + pyBigWig) to exercise -i bigwig."""
import os, subprocess, sys, io
import pandas as pd, pyBigWig
here = os.path.dirname(os.path.abspath(__file__))
src, dst = os.path.join(here, "data"), os.path.join(here, "output", "bigwig_input")
for s in ["DMSO_chr19", "CDK9i_chr19"]:
    bam = os.path.join(src, s, s + ".bam"); os.makedirs(os.path.join(dst, s), exist_ok=True)
    hdr = subprocess.run(["samtools", "view", "-H", bam], capture_output=True, text=True, check=True).stdout
    chroms = [(f[1][3:], int(f[2][3:])) for f in (l.split("\t") for l in hdr.splitlines() if l.startswith("@SQ"))]
    bg = subprocess.run(["bedtools", "genomecov", "-ibam", bam, "-bg"], capture_output=True, text=True, check=True).stdout
    d = pd.read_csv(io.StringIO(bg), sep="\t", header=None, names=["c", "s", "e", "v"])
    bw = pyBigWig.open(os.path.join(dst, s, s + ".bw"), "w"); bw.addHeader(chroms)
    for c, _ in chroms:
        x = d[d.c == c]
        if len(x): bw.addEntries(x.c.tolist(), x.s.tolist(), ends=x.e.tolist(), values=x.v.astype(float).tolist())
    bw.close()
print("test bigWigs written to", dst)
