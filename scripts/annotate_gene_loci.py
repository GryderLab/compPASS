#!/usr/bin/env python3
"""compPASS v3.0 - flag genes whose compPASS windows overlap other genes, and describe local gene density.

For every gene in a compPASS segment file (four windows per gene: Promoter -800..-30, TSSR -30..+300,
Gene Body +300..TES, TESR TES..+4 kb; see compass_config_file.sh), counts the OTHER annotated genes that
overlap each window on the same (sense) and on the opposite (antisense) strand, and derives locus flags:

  ov_<window>_<sense|antisense>  number of other genes overlapping that window (window = promoter, tssr, genebody, tesr)
  bidirectional_promoter   Y if an opposite-strand gene starts within BIDIR_BP upstream of the TSS (head-to-head pair)
  tss_in_sense_gene        Y if the TSS lies inside another gene on the same strand (nested/intragenic TSS: read-through
                           Pol II from the host gene reaches the promoter and TSS windows)
  tss_in_antisense_gene    Y if the TSS lies inside another gene on the opposite strand
  tandem_downstream        Y if a same-strand gene overlaps the TESR window (downstream gene in tandem)
  convergent_downstream    Y if an opposite-strand gene overlaps the TESR window (tail-to-tail pair)
  overlap_sense            Y if any window overlaps another gene on the same strand
  overlap_antisense        Y if any window overlaps another gene on the opposite strand
  overlap_any              Y if either
  locus_class              isolated | antisense_only | sense_overlap
  tss_density_100kb        other gene TSSs within +/-50 kb of the TSS (local gene density)
  tss_density_1Mb          other gene TSSs within +/-500 kb of the TSS
  dist_upstream_gene       bp from the start of the promoter window to the nearest other gene upstream (0 = overlapping)
  dist_downstream_gene     bp from the end of the TESR window to the nearest other gene downstream (0 = overlapping)
  overlapping_genes        names of the other genes that overlap any window (at most 10)
  With --mane (NCBI MANE summary file, e.g. references/MANE.GRCh38.v1.5.summary.txt.gz):
  mane_tss_match / mane_tes_match  Y if the gene's TSS / TES lies within --mane-tss-bp / --mane-tes-bp (300 / 1000 bp)
                           of the MANE Select transcript of the same symbol (N if no MANE Select transcript)
  annotation_mismatch      Y unless both match (genes without well-supported TSS/TES annotation); with -x it combines
                           with the overlap flags, e.g. -x any,annotation_mismatch (isolated genes with MANE-concordant ends)

"Other genes" come from an annotation (default: the compPASS all-length RefSeq reference gene_coord_hg38.tsv).
A gene never counts against itself (same symbol). Small RNAs that are processed from host-gene introns rather than
transcribed from their own promoter (miRNA, snoRNA, scaRNA genes) and any annotation shorter than --min-length are
ignored, so host genes are not flagged for the small RNAs they carry.

GeneIDs follow compPASS: a gene symbol that occurs at more than one locus is written SYMBOL|chr:start
(start of the four-window block), exactly as in the compPASS output tables.

Usage:
  python3 annotate_gene_loci.py --segments references/gene_2K_coord_hg38_segments.bed \
      --annotation references/gene_coord_hg38.tsv --out references/gene_2K_coord_hg38_loci.tsv
  (--annotation also accepts BED6 (chr start end name score strand) or a GTF; for a GTF, gene records are used)
"""
import argparse, bisect, gzip, re, sys
from collections import defaultdict
import numpy as np
import pandas as pd

SMALL_RNA = re.compile(r"^(MIR\d+[A-Z]?\d*(-\d+)?|SNOR[AD]\d+[A-Z]*\d*(-\d+)?|SCARNA\d+[A-Z]?)$")
WINDOWS = [("Promoter", "promoter"), ("TSSR", "tssr"), ("Gene Body", "genebody"), ("TESR", "tesr")]


def read_annotation(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        first = fh.readline()
    if path.endswith((".gtf", ".gtf.gz")) or (len(first.split("\t")) >= 9 and "gene_" in first):
        rows = []
        with op(path, "rt") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or f[2] != "gene":
                    continue
                m = re.search(r'gene_name "([^"]+)"', f[8]) or re.search(r'gene_id "([^"]+)"', f[8])
                rows.append((f[0], int(f[3]) - 1, int(f[4]), m.group(1), f[6]))
        return pd.DataFrame(rows, columns=["chr", "start", "end", "name", "strand"])
    if first.upper().startswith("CHROMOSOME"):   # compPASS gene reference
        d = pd.read_csv(path, sep="\t")
        d = d.iloc[:, :5]; d.columns = ["chr", "start", "end", "strand", "name"]
        return d[["chr", "start", "end", "name", "strand"]]
    d = pd.read_csv(path, sep="\t", header=None, comment="#")   # BED6
    d = d.iloc[:, [0, 1, 2, 3, 5]]; d.columns = ["chr", "start", "end", "name", "strand"]
    return d


def read_segments(path):
    s = pd.read_csv(path, sep="\t", header=None, dtype={0: str, 3: str, 4: str, 5: str, 6: str},
                    names=["chr", "start", "end", "strand", "gene", "region", "ov"])
    if len(s) % 4:
        sys.exit("segment file does not have four rows per gene")
    s["block"] = np.repeat(np.arange(len(s) // 4), 4)
    first = s.iloc[::4]
    dup = set(first.gene[first.gene.duplicated(keep=False)])
    bstart = s.groupby("block").start.transform("min")
    s["GeneID"] = np.where(s.gene.isin(dup), s.gene + "|" + s.chr + ":" + bstart.astype(str), s.gene)
    return s, len(dup)


class Index:
    """Per-chromosome, per-strand interval lookup (sorted starts + bounded scan)."""
    def __init__(self, ann):
        self.d = {}
        for (c, st), g in ann.groupby(["chr", "strand"]):
            g = g.sort_values("start")
            self.d[(c, st)] = (g.start.values, g.end.values, g.name.values, int((g.end - g.start).max()))
        self.tss = {}
        for c, g in ann.groupby("chr"):
            t = np.where(g.strand == "+", g.start, g.end)
            o = np.argsort(t)
            self.tss[c] = (t[o], g.name.values[o])

    def overlap(self, c, strand, s, e):
        if (c, strand) not in self.d or e <= s:
            return []
        st, en, nm, maxlen = self.d[(c, strand)]
        lo = bisect.bisect_left(st, s - maxlen); hi = bisect.bisect_left(st, e)
        return [(st[i], en[i], nm[i]) for i in range(lo, hi) if en[i] > s]

    def tss_count(self, c, pos, flank, exclude):
        if c not in self.tss:
            return 0
        t, nm = self.tss[c]
        lo = np.searchsorted(t, pos - flank); hi = np.searchsorted(t, pos + flank, side="right")
        return len(set(nm[lo:hi]) - {exclude})

    def nearest(self, c, strand_any, pos, direction, exclude):
        """distance from pos to the nearest other gene in genomic direction (+1 right, -1 left), either strand."""
        best = None
        for st in ("+", "-"):
            if (c, st) not in self.d:
                continue
            s_, e_, nm, maxlen = self.d[(c, st)]
            if direction > 0:
                i = bisect.bisect_left(s_, pos)
                for j in range(i, min(i + 200, len(s_))):
                    if nm[j] != exclude:
                        dd = s_[j] - pos; best = dd if best is None or dd < best else best; break
                # genes starting before pos but ending after it overlap (distance 0)
                lo = bisect.bisect_left(s_, pos - maxlen)
                for j in range(lo, i):
                    if e_[j] > pos and nm[j] != exclude:
                        best = 0; break
            else:
                i = bisect.bisect_right(s_, pos)
                lo = bisect.bisect_left(s_, pos - maxlen)
                cand = [pos - e_[j] if e_[j] <= pos else 0 for j in range(lo, i) if nm[j] != exclude]
                if cand:
                    dd = min(cand); best = dd if best is None or dd < best else best
        return -1 if best is None else int(best)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--segments", required=True)
    ap.add_argument("--annotation", required=True, help="other genes: compPASS reference .tsv, BED6 or GTF")
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-length", type=int, default=200, help="ignore annotated genes shorter than this (bp)")
    ap.add_argument("--keep-small-rna", action="store_true", help="do not ignore miRNA/snoRNA/scaRNA genes")
    ap.add_argument("--bidir-bp", type=int, default=1000, help="head-to-head distance for bidirectional promoters")
    ap.add_argument("--pairs-out", default="", help="v3.0: also write every (gene, window, other gene) overlap here; used by "
                    "overlap_activity.py to keep only overlaps with genes that are actually transcribed")
    ap.add_argument("--mane", default="", help="NCBI MANE summary file (optional): adds MANE Select TSS/TES concordance flags")
    ap.add_argument("--mane-tss-bp", type=int, default=300)
    ap.add_argument("--mane-tes-bp", type=int, default=1000)
    a = ap.parse_args()

    seg, ndup = read_segments(a.segments)
    ann = read_annotation(a.annotation)
    n0 = len(ann)
    ann = ann[(ann.end - ann.start) >= a.min_length]
    if not a.keep_small_rna:
        ann = ann[~ann.name.astype(str).str.match(SMALL_RNA)]
    ann = ann[ann.strand.isin(["+", "-"])].copy()
    print(f" - annotation: {n0} genes, {len(ann)} used as potential overlapping genes "
          f"(>= {a.min_length} bp{'' if a.keep_small_rna else ', miRNA/snoRNA/scaRNA genes ignored'})", file=sys.stderr)
    idx = Index(ann)

    rows, pairs = [], []
    for _, b in seg.groupby("block", sort=True):
        b = b.set_index("region")
        gid = b.GeneID.iloc[0]; sym = b.gene.iloc[0]; c = b.chr.iloc[0]; s = b.strand.iloc[0]
        anti = "-" if s == "+" else "+"
        # TSS / TES in genomic coordinates
        if s == "+":
            tss = int(b.loc["TSSR", "start"]) + 30; tes = int(b.loc["Gene Body", "end"])
        else:
            tss = int(b.loc["TSSR", "end"]) - 30; tes = int(b.loc["Gene Body", "start"])
        r = {"GeneID": gid, "chr": c, "strand": s, "tss": tss, "tes": tes}
        names = set()
        for reg, key in WINDOWS:
            ws, we = int(b.loc[reg, "start"]), int(b.loc[reg, "end"])
            for lab, st in (("sense", s), ("antisense", anti)):
                hits = [h for h in idx.overlap(c, st, ws, we) if h[2] != sym]
                r[f"ov_{key}_{lab}"] = len({h[2] for h in hits})
                names |= {h[2] for h in hits}
                for h in hits:
                    pairs.append((gid, key, lab, h[2], c, int(h[0]), int(h[1]), st))
        # TSS inside another gene
        r["tss_in_sense_gene"] = "Y" if any(h[2] != sym for h in idx.overlap(c, s, tss, tss + 1)) else "N"
        r["tss_in_antisense_gene"] = "Y" if any(h[2] != sym for h in idx.overlap(c, anti, tss, tss + 1)) else "N"
        # head-to-head opposite-strand partner starting within bidir_bp upstream (or up to +300 downstream)
        if s == "+":
            ws, we = tss - a.bidir_bp, tss + 300
            partners = [h for h in idx.overlap(c, anti, ws, we) if h[2] != sym and ws <= h[1] <= we]  # '-' gene TSS = end
        else:
            ws, we = tss - 300, tss + a.bidir_bp
            partners = [h for h in idx.overlap(c, anti, ws, we) if h[2] != sym and ws <= h[0] <= we]  # '+' gene TSS = start
        r["bidirectional_promoter"] = "Y" if partners else "N"
        r["bidirectional_partner"] = ";".join(sorted({h[2] for h in partners})[:5])
        r["tandem_downstream"] = "Y" if r["ov_tesr_sense"] > 0 else "N"
        r["convergent_downstream"] = "Y" if r["ov_tesr_antisense"] > 0 else "N"
        sense_any = any(r[f"ov_{k}_sense"] > 0 for _, k in WINDOWS)
        anti_any = any(r[f"ov_{k}_antisense"] > 0 for _, k in WINDOWS)
        r["overlap_sense"] = "Y" if sense_any else "N"
        r["overlap_antisense"] = "Y" if anti_any else "N"
        r["overlap_any"] = "Y" if (sense_any or anti_any) else "N"
        r["locus_class"] = "sense_overlap" if sense_any else ("antisense_only" if anti_any else "isolated")
        r["tss_density_100kb"] = idx.tss_count(c, tss, 50_000, sym)
        r["tss_density_1Mb"] = idx.tss_count(c, tss, 500_000, sym)
        lo = int(b.start.min()); hi = int(b.end.max())
        if s == "+":
            r["dist_upstream_gene"] = idx.nearest(c, True, lo, -1, sym); r["dist_downstream_gene"] = idx.nearest(c, True, hi, +1, sym)
        else:
            r["dist_upstream_gene"] = idx.nearest(c, True, hi, +1, sym); r["dist_downstream_gene"] = idx.nearest(c, True, lo, -1, sym)
        r["overlapping_genes"] = ";".join(sorted(names)[:10])
        rows.append(r)
    out = pd.DataFrame(rows)
    if a.pairs_out:
        pd.DataFrame(pairs, columns=["GeneID", "window", "relation", "other_gene", "chr", "other_start", "other_end",
                                     "other_strand"]).drop_duplicates().to_csv(a.pairs_out, sep="\t", index=False)
    if a.mane:
        m = pd.read_csv(a.mane, sep="\t")
        m = m[m.MANE_status == "MANE Select"].copy()
        def nc2chr(x):
            n = str(x).split(".")[0].replace("NC_0000", "").lstrip("0")
            return {"23": "chrX", "24": "chrY"}.get(n, "chr" + n)
        m["chr"] = m.GRCh38_chr.map(nc2chr)
        m["m_tss"] = np.where(m.chr_strand == "+", m.chr_start - 1, m.chr_end)
        m["m_tes"] = np.where(m.chr_strand == "+", m.chr_end, m.chr_start - 1)
        m = m.drop_duplicates(["symbol", "chr"])
        sym = out.GeneID.str.split("|").str[0]
        j = pd.DataFrame({"symbol": sym, "chr": out.chr}).merge(m[["symbol", "chr", "m_tss", "m_tes"]], on=["symbol", "chr"], how="left")
        tss_ok = (j.m_tss - out.tss).abs().values <= a.mane_tss_bp
        tes_ok = (j.m_tes - out.tes).abs().values <= a.mane_tes_bp
        out["mane_tss_match"] = np.where(tss_ok, "Y", "N"); out["mane_tes_match"] = np.where(tes_ok, "Y", "N")
        out["annotation_mismatch"] = np.where(tss_ok & tes_ok, "N", "Y")
        print(f" - MANE Select: {j.m_tss.notna().sum():,} genes with a MANE transcript; TSS and TES concordant for "
              f"{(tss_ok & tes_ok).sum():,} ({100 * (tss_ok & tes_ok).mean():.1f}%)", file=sys.stderr)
    out.to_csv(a.out, sep="\t", index=False)
    n = len(out)
    def pct(col): return f"{(out[col] == 'Y').sum():,} ({100 * (out[col] == 'Y').mean():.1f}%)"
    print(f" - {n:,} genes ({ndup} symbols at more than one locus suffixed |chr:start)", file=sys.stderr)
    print(f"   overlap_any {pct('overlap_any')}, overlap_sense {pct('overlap_sense')}, overlap_antisense {pct('overlap_antisense')}, "
          f"bidirectional_promoter {pct('bidirectional_promoter')}, tss_in_sense_gene {pct('tss_in_sense_gene')}", file=sys.stderr)
    print(f"   locus_class: {out.locus_class.value_counts().to_dict()}", file=sys.stderr)


if __name__ == "__main__":
    main()
