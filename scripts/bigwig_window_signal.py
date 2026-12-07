#!/usr/bin/env python3
"""compPASS v3.0 - window signal from bigWig input: unstranded coverage (ChIP-seq, CUT&RUN) or strand-specific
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

Nascent windows (v3.0)
  --anchor tss (default) with --nascent-windows P0,T0,G0: windows placed at those offsets from the annotated TSS
  (e.g. -800,0,200 for a sharper TSSR 0..+200); without --nascent-windows the segment windows are used as given.
Anchored nascent windows (v3.0; --anchor peak, strand-specific input only)
  Nascent RNA resolves the promoter-proximal pause peak (~+30 to +90 bp) that Pol II ChIP-seq blurs over ~300 bp, and it
  shows where transcription actually starts. With --anchor peak, each gene's windows are placed relative to its observed
  pause peak (strongest sense signal within --anchor-search bp of the annotated TSS, summed over both samples, 25-bp
  moving sum; genes without signal use --anchor-default bp downstream of the annotated TSS):
     upstream  [peak + P0, peak + T0)   (sense + antisense with --upstream both)
     TSSR      [peak + T0, peak + G0)   (sense)
     gene body [peak + G0, TES)         (sense)
     post-TES  TES .. TES + 4 kb        (sense, unchanged)
  with --nascent-windows P0,T0,G0 (default -920,-150,260 with --anchor peak; see README). The windows actually
  used are written to the coverage table, and the per-gene anchors to --anchors-out.
  --seg-offsets pro_start,tssr_start,tssr_end gives the offsets used to build the segment file (to recover the TSS).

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


def sense_profile(s, chrom, start, end, strand):
    """summed |signal| per bp on the gene's strand, for a stranded sample dict"""
    bw = s[strand]
    out = np.zeros(end - start)
    if chrom not in bw.chroms() or start < 0 or end > bw.chroms()[chrom]:
        return out
    iv = bw.intervals(chrom, start, end) or []
    for st, en, v in iv:
        out[max(st, start) - start:min(en, end) - start] += abs(v)
    return out


def anchor_windows(seg, a, swaps):
    """move Promoter/TSSR/Gene Body rows of every gene onto its observed pause peak (stranded input only)"""
    specs = a.samples
    samples = [open_sample(x) for x in specs]
    for x, spec in zip(samples, specs):
        if x["type"] == "stranded" and swaps.get(spec):
            x["+"], x["-"] = x["-"], x["+"]
    peak = a.anchor == "peak"
    if peak and any(x["type"] != "stranded" for x in samples):
        sys.exit("--anchor peak needs strand-specific (PLUS.bw,MINUS.bw) input")
    p0, t0, g0 = [int(v) for v in (a.nascent_windows or "-920,-150,260").split(",")]
    if not p0 < t0 < g0:
        sys.exit(f"--nascent-windows needs P0 < T0 < G0 (got {a.nascent_windows})")
    pro_start, tssr_start, tssr_end = [int(v) for v in a.seg_offsets.split(",")]
    S, k = a.anchor_search, np.ones(25)
    seg = seg.copy(); rows = []
    for b in range(0, len(seg), 4):
        blk = seg.iloc[b:b + 4]; reg = dict(zip(blk.region.values, blk.index.values))
        st = blk.strand.iloc[0]; c = blk.chr.iloc[0]
        tr = seg.loc[reg["TSSR"]]; gb = seg.loc[reg["Gene Body"]]
        if st == "+":
            tss = int(tr.start) - tssr_start; tes = int(gb.end)
        else:
            tss = int(tr.end) + tssr_start; tes = int(gb.start)
        if not peak:
            prof = np.zeros(1); off = 0
        else:
            prof = (sum(sense_profile(x, c, tss - S, tss + S, "+") for x in samples) if st == "+"
                    else sum(sense_profile(x, c, tss - S, tss + S, "-") for x in samples)[::-1])
            off = int(np.argmax(np.convolve(prof, k, mode="same"))) - S if prof.sum() > 0 else a.anchor_default
        pk = tss + off if st == "+" else tss - off
        if st == "+":
            win = {"Promoter": (pk + p0, pk + t0), "TSSR": (pk + t0, pk + g0), "Gene Body": (pk + g0, max(tes, pk + g0 + 1))}
        else:
            win = {"Promoter": (pk - t0, pk - p0), "TSSR": (pk - g0, pk - t0), "Gene Body": (min(tes, pk - g0 - 1), pk - g0)}
        for r, (x0, x1) in win.items():
            seg.loc[reg[r], "start"] = max(0, x0); seg.loc[reg[r], "end"] = max(1, x1)
        rows.append((blk.gene.iloc[0], c, st, tss, off, prof.sum()))
    if not peak:
        print(f" - nascent windows from the annotated TSS: P0,T0,G0 = {p0},{t0},{g0}", file=sys.stderr)
        return seg
    if a.anchors_out:
        pd.DataFrame(rows, columns=["gene", "chr", "strand", "annotated_tss", "pause_peak_offset_bp", "signal_in_search"]).to_csv(
            a.anchors_out, sep="\t", index=False)
    offs = np.array([r[4] for r in rows]); sig = np.array([r[5] for r in rows]) > 0
    print(f" - anchored windows on observed pause peaks: median offset +{np.median(offs[sig]):.0f} bp "
          f"({sig.sum():,} genes with signal; {(np.abs(offs[sig] - a.anchor_default) > 100).mean() * 100:.0f}% more than 100 bp "
          f"from +{a.anchor_default}); windows P0,T0,G0 = {p0},{t0},{g0}", file=sys.stderr)
    return seg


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
    ap.add_argument("--anchor", choices=["tss", "peak"], default="tss",
                    help="tss: windows on the annotated TSS (segment windows as given unless --nascent-windows); "
                         "peak: nascent windows anchored on each gene's observed pause peak")
    ap.add_argument("--nascent-windows", default="", help="P0,T0,G0 offsets from the anchor (peak default -920,-150,260)")
    ap.add_argument("--anchor-search", type=int, default=300)
    ap.add_argument("--anchor-default", type=int, default=40)
    ap.add_argument("--seg-offsets", default="-800,-30,300", help="pro_start,tssr_start,tssr_end used to build SEG")
    ap.add_argument("--anchors-out", default="")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    exclude = {c for c in a.exclude_chroms.split(",") if c}
    seg = pd.read_csv(a.segments, sep="\t", header=None, dtype={0: str, 3: str, 4: str, 5: str, 6: str},
                      names=["chr", "start", "end", "strand", "gene", "region", "ov"])
    # strand orientation of stranded samples, decided on the annotated windows
    swaps, fracs = {}, {}
    plus0 = (seg.strand.values == "+"); gb0 = (seg.region.values == "Gene Body")
    for spec in a.samples:
        s = open_sample(spec)
        if s["type"] == "stranded":
            P, M = window_sums(s["+"], seg[gb0]), window_sums(s["-"], seg[gb0])
            sense = np.where(plus0[gb0], P, M).sum(); anti = np.where(plus0[gb0], M, P).sum()
            fracs[spec] = sense / max(sense + anti, 1e-12)
            swaps[spec] = (a.strand == "swap") or (a.strand == "auto" and fracs[spec] < 0.5)
    if a.anchor == "peak" or (a.nascent_windows and a.nascent_windows != a.seg_offsets):
        seg = anchor_windows(seg, a, swaps)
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
            frac, swap = fracs[spec], swaps[spec]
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
