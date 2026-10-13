#!/usr/bin/env python3
"""compPASS v1.0 - window signal from bigWig input (unstranded coverage or strand-specific nascent RNA).

Writes a table in the same layout as `bedtools multicov` over the segmented gene reference
(7 annotation columns + one value per sample), with values already expressed as RPM-equivalents,
so the rest of the pipeline is unchanged (pass read counts 1000000,1000000).

A sample is given either as one bigWig (unstranded, e.g. ChIP-seq / CUT&Tag coverage) or as
PLUS.bw,MINUS.bw (strand-specific, e.g. PRO-seq / GRO-seq / TT-seq). For strand-specific input the
TSS, gene-body and post-TES windows use the sense strand; the upstream window uses the sense strand
(--upstream sense, default) or sense + antisense/divergent signal (--upstream both, which mimics
unstranded ChIP data). Negative values in minus-strand files are taken as absolute values.

Normalization (--norm):
  total  (default) window signal / total signal in the bigWig(s) x 1e6. For 3'-end count tracks this is
         reads per million; for coverage tracks the read-length factor cancels.
  none   values are used as they are (bigWigs already scaled, e.g. spike-in normalized; the sum over a
         window should then be in read-count units, e.g. divide coverage by fragment length with --divide).

Usage:
  python3 bigwig_window_signal.py --segments SEG.bed --samples ctrl.bw case.bw --out coverage.bed
  python3 bigwig_window_signal.py --segments SEG.bed --samples ctrl_plus.bw,ctrl_minus.bw case_plus.bw,case_minus.bw \
          --upstream sense --out coverage.bed
"""
import argparse, sys
import numpy as np, pandas as pd
try:
    import pyBigWig
except ImportError:
    sys.exit("pyBigWig is required for bigWig input (conda install -c bioconda pybigwig)")


def open_sample(spec):
    parts = spec.split(",")
    if len(parts) == 1:
        return {"type": "unstranded", "bw": pyBigWig.open(parts[0])}
    if len(parts) == 2:
        return {"type": "stranded", "+": pyBigWig.open(parts[0]), "-": pyBigWig.open(parts[1])}
    sys.exit(f"cannot parse sample '{spec}': give FILE.bw or PLUS.bw,MINUS.bw")


def total_signal(s):
    if s["type"] == "unstranded":
        return abs(s["bw"].header()["sumData"])
    return abs(s["+"].header()["sumData"]) + abs(s["-"].header()["sumData"])


def window_sum(bw, chrom, start, end):
    chroms = bw.chroms()
    if chrom not in chroms:
        return 0.0
    start, end = max(0, int(start)), min(int(end), chroms[chrom])
    if end <= start:
        return 0.0
    v = bw.stats(chrom, start, end, type="sum", exact=True)[0]
    return 0.0 if v is None else abs(v)


def sample_values(s, seg, upstream):
    out = np.zeros(len(seg))
    for i, r in enumerate(seg.itertuples(index=False)):
        if s["type"] == "unstranded":
            out[i] = window_sum(s["bw"], r.chr, r.start, r.end)
        else:
            sense, anti = r.strand, ("-" if r.strand == "+" else "+")
            v = window_sum(s[sense], r.chr, r.start, r.end)
            if r.region == "Promoter" and upstream == "both":
                v += window_sum(s[anti], r.chr, r.start, r.end)
            out[i] = v
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--segments", required=True, help="segmented gene reference (make_segmented_bed.sh output)")
    ap.add_argument("--samples", nargs=2, required=True, metavar=("CONTROL", "CASE"))
    ap.add_argument("--upstream", choices=["sense", "both"], default="sense")
    ap.add_argument("--norm", choices=["total", "none"], default="total")
    ap.add_argument("--divide", type=float, default=1.0, help="divide window sums by this (with --norm none)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    seg = pd.read_csv(a.segments, sep="\t", header=None, dtype={0: str, 3: str, 4: str, 5: str, 6: str},
                      names=["chr", "start", "end", "strand", "gene", "region", "ov"])
    table = seg.copy()
    for k, spec in enumerate(a.samples):
        s = open_sample(spec)
        v = sample_values(s, seg, a.upstream)
        if a.norm == "total":
            tot = total_signal(s)
            if tot <= 0:
                sys.exit(f"bigWig {spec} has no signal")
            v = v / tot * 1e6
        else:
            v = v / a.divide
        table[f"s{k}"] = np.round(v, 4)
        print(f" - {spec}: {s['type']}, summed signal in windows = {v.sum():,.1f}", file=sys.stderr)
    table.to_csv(a.out, sep="\t", header=False, index=False)


if __name__ == "__main__":
    main()
