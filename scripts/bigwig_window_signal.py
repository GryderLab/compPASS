#!/usr/bin/env python3
"""compPASS v2.0 - window signal from bigWig input: unstranded coverage (ChIP-seq, CUT&RUN) or strand-specific
nascent RNA (ChRO-seq, PRO-seq, GRO-seq, TT-seq; forward/plus and reverse/minus bigWigs).

Writes a table in the same layout as `bedtools multicov` over the segmented gene reference (7 annotation columns +
one value per sample), with values already expressed per million, so the rest of the pipeline is unchanged (the
pipeline passes read counts 1000000,1000000).

A sample is given either as one bigWig (unstranded) or as PLUS.bw,MINUS.bw (strand-specific). Negative values (as
written for the minus strand by the proseq2.0 / ChRO-seq pipelines) are taken as absolute values.

Strand-specific input
  The TSS, gene-body and post-TES windows use the sense strand. The upstream (promoter) window uses
    --upstream both       sense + antisense (divergent) signal: all Pol II upstream of the TSS, as in Pol II ChIP (default
                          in nascent mode)
    --upstream sense      sense strand only
    --upstream antisense  antisense (divergent) strand only
  --strand checks that the forward file holds plus-strand RNA: the sense fraction of gene-body signal must be > 0.5.
    auto (default)  swap forward/reverse if the sense fraction is below 0.5 (e.g. PRO-seq read-strand tracks that
                    were not reverse-complemented) and report it
    same | swap     force the orientation
  The sense fraction, the strand decision and the totals are written to --qc.

Normalization (--norm)
  total (default)  window signal / total signal x 1e6. Totals are EXACT sums over all intervals (v1.0 used the bigWig
                   header sumData, which is a zoom-level approximation, typically 1-5% off for coverage tracks).
                   For 3'-end count tracks (one count per read) this is reads per million; for coverage tracks the
                   read-length factor cancels. Chromosomes in --exclude-chroms (e.g. chrM) are left out of the total.
  none             values used as they are (bigWigs already scaled, e.g. spike-in normalized); window sums are divided
                   by --divide (e.g. fragment length for coverage tracks).

Usage
  python3 bigwig_window_signal.py --segments SEG.bed --samples ctrl.bw case.bw --out coverage.bed
  python3 bigwig_window_signal.py --segments SEG.bed --samples ctrl_plus.bw,ctrl_minus.bw case_plus.bw,case_minus.bw \
          --upstream both --exclude-chroms chrM --qc nascent_qc.tsv --out coverage.bed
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
        return {"type": "unstranded", "spec": spec, "bw": pyBigWig.open(parts[0])}
    if len(parts) == 2:
        return {"type": "stranded", "spec": spec, "+": pyBigWig.open(parts[0]), "-": pyBigWig.open(parts[1])}
    sys.exit(f"cannot parse sample '{spec}': give FILE.bw or PLUS.bw,MINUS.bw")


def exact_total(bw, exclude):
    """sum of |value| x width over all intervals (exact), skipping excluded chromosomes"""
    tot = 0.0
    for c in bw.chroms():
        if c in exclude:
            continue
        iv = bw.intervals(c)
        if not iv:
            continue
        a = np.asarray(iv, dtype=np.float64)
        tot += float(np.abs((a[:, 1] - a[:, 0]) * a[:, 2]).sum())
    return tot


def window_sums(bw, seg):
    chroms = bw.chroms()
    out = np.zeros(len(seg))
    for i, (c, s, e) in enumerate(zip(seg.chr.values, seg.start.values, seg.end.values)):
        if c not in chroms:
            continue
        s, e = max(0, int(s)), min(int(e), chroms[c])
        if e <= s:
            continue
        v = bw.stats(c, s, e, type="sum", exact=True)[0]
        out[i] = 0.0 if v is None else abs(v)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--segments", required=True, help="segmented gene reference (make_segmented_bed.sh output)")
    ap.add_argument("--samples", nargs=2, required=True, metavar=("CONTROL", "CASE"))
    ap.add_argument("--upstream", choices=["sense", "both", "antisense"], default="sense")
    ap.add_argument("--strand", choices=["auto", "same", "swap"], default="auto")
    ap.add_argument("--norm", choices=["total", "none"], default="total")
    ap.add_argument("--divide", type=float, default=1.0, help="divide window sums by this (with --norm none)")
    ap.add_argument("--exclude-chroms", default="", help="comma-separated chromosomes left out of the normalization total")
    ap.add_argument("--qc", default="", help="write per-sample totals, sense fraction and strand decision here")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    exclude = {c for c in a.exclude_chroms.split(",") if c}
    seg = pd.read_csv(a.segments, sep="\t", header=None, dtype={0: str, 3: str, 4: str, 5: str, 6: str},
                      names=["chr", "start", "end", "strand", "gene", "region", "ov"])
    plus_gene = (seg.strand.values == "+")
    is_prom = (seg.region.values == "Promoter"); is_gb = (seg.region.values == "Gene Body")
    table = seg.copy(); qc = []
    for k, spec in enumerate(a.samples):
        s = open_sample(spec)
        if s["type"] == "unstranded":
            v = window_sums(s["bw"], seg)
            tot = exact_total(s["bw"], exclude) if a.norm == "total" else np.nan
            q = {"sample": spec, "type": "unstranded", "total_signal": tot}
        else:
            P, M = window_sums(s["+"], seg), window_sums(s["-"], seg)
            sense = np.where(plus_gene, P, M); anti = np.where(plus_gene, M, P)
            frac = sense[is_gb].sum() / max(sense[is_gb].sum() + anti[is_gb].sum(), 1e-12)
            swap = (a.strand == "swap") or (a.strand == "auto" and frac < 0.5)
            if swap:
                sense, anti = anti, sense
                print(f" - {spec}: forward/reverse swapped (gene-body sense fraction as given {frac:.3f}; strand={a.strand})",
                      file=sys.stderr)
            elif frac < 0.7:
                print(f" - WARNING {spec}: gene-body sense fraction is only {frac:.3f}; check the strand orientation",
                      file=sys.stderr)
            v = sense.copy()
            if a.upstream == "both":
                v[is_prom] = sense[is_prom] + anti[is_prom]
            elif a.upstream == "antisense":
                v[is_prom] = anti[is_prom]
            tot = (exact_total(s["+"], exclude) + exact_total(s["-"], exclude)) if a.norm == "total" else np.nan
            q = {"sample": spec, "type": "stranded", "total_signal": tot,
                 "genebody_sense_fraction_as_given": round(frac, 4), "strand_swapped": swap,
                 "genebody_sense_fraction_used": round(1 - frac if swap else frac, 4)}
        if a.norm == "total":
            if tot <= 0:
                sys.exit(f"bigWig {spec} has no signal")
            v = v / tot * 1e6
        else:
            v = v / a.divide
        table[f"s{k}"] = np.round(v, 4)
        q.update({"normalization": a.norm, "excluded_chroms": ",".join(sorted(exclude)), "upstream": a.upstream,
                  "signal_in_windows_per_million": round(float(v.sum()), 1)})
        qc.append(q)
        print(f" - {spec}: {s['type']}, total {tot:,.0f}, summed signal in windows = {v.sum():,.1f}", file=sys.stderr)
    table.to_csv(a.out, sep="\t", header=False, index=False)
    if a.qc:
        pd.DataFrame(qc).to_csv(a.qc, sep="\t", index=False)


if __name__ == "__main__":
    main()
