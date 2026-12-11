#!/usr/bin/env python3
"""compPASS v3.0 - transcription-aware overlap flags.

An overlapping gene can only add Pol II to another gene's windows if it is transcribed. annotate_gene_loci.py flags
every annotated overlap; this script asks whether each overlapping partner gene is actually transcribed in the
samples, and adds to the locus table:

  active_overlap_sense, active_overlap_antisense, active_overlap_any      Y/N: at least one active partner
  active_ov_<window>_<sense|antisense>                                   active partners per window (promoter, tssr,
                                                                         genebody, tesr), as the ov_* counts
  active_locus_class      isolated | inactive_overlap (all partners silent) | active_antisense_only | active_sense_overlap
  active_overlapping_genes / inactive_overlapping_genes                  partner names
  partner_activity_undetermined   Y if a partner could not be measured and was counted as active (conservative)

Partner activity
  nascent RNA (--nascent PLUS.bw,MINUS.bw [...]; automatic in compPASS nascent mode, or COMPASS_ACTIVITY_NASCENT for
    ChIP-seq runs): density on the partner's own strand, in reads per million per kb (max over samples, or mean with
    --combine mean).
      antisense partners: the whole partner body (the strand separates the two genes).
      same-strand partners: the part of the partner outside the gene and its post-TES window (TSS .. TES + 4 kb), so
        the gene's own transcription and read-through are not counted; if less than --min-unique bp remain the
        partner cannot be separated from the gene and is counted active (partner_activity_undetermined = Y).
    --min-density auto (default): gene-body densities (TSS + 500 .. TES, sense strand) of all genes are bimodal
      (untranscribed / transcribed); a two-component Gaussian mixture on log10 density gives the density at which a
      gene is equally likely to be in either component. background: the 95th percentile of wrong-strand density over
      the bodies of genes with no annotated antisense gene. A number sets the threshold directly (RPM per kb).
    Also written for every gene: nascent_genebody_density, nascent_transcribed, and nascent_antisense_frac_<window>
    (antisense / (sense + antisense) signal in the gene's own TSSR, gene body and post-TES windows), which measures
    directly how much opposite-strand transcription sits in each window, annotated or not; high_antisense_signal = Y
    when the TSSR or gene-body share is >= --max-antisense-share (default 0.5, i.e. at least as much opposite-strand
    as sense signal). In the v3.0 evaluation this share, not whether an annotated partner is transcribed, predicted
    disagreement between Pol II ChIP-seq and nascent RNA calls (README, "Is the overlapping gene transcribed?").
  expression (--expression TABLE; COMPASS_EXPRESSION_TABLE for ChIP-seq runs): first column = gene symbol, value =
    max over the numeric columns (or --expression-columns); active if >= --min-expression (default 1, e.g. TPM).
    Partners missing from the table are counted active (undetermined).

Usage
  python3 overlap_activity.py --loci LOCI.tsv --pairs LOCI_pairs.tsv --nascent c_plus.bw,c_minus.bw t_plus.bw,t_minus.bw \
          --exclude-chroms chrM --out LOCI_activity.tsv --partners-out partner_activity.tsv
  python3 overlap_activity.py --loci LOCI.tsv --pairs LOCI_pairs.tsv --expression rnaseq_tpm.tsv --min-expression 1 \
          --out LOCI_activity.tsv
"""
import argparse, sys
import numpy as np, pandas as pd

WINDOWS = ("promoter", "tssr", "genebody", "tesr")
TESR_BP = 4000


def open_stranded(spec):
    import pyBigWig
    p = spec.split(",")
    if len(p) != 2:
        sys.exit(f"--nascent takes PLUS.bw,MINUS.bw pairs (got '{spec}')")
    return {"spec": spec, "+": pyBigWig.open(p[0]), "-": pyBigWig.open(p[1])}


def exact_total(bw, exclude):
    tot = 0.0
    for c in bw.chroms():
        if c in exclude:
            continue
        iv = bw.intervals(c)
        if iv:
            a = np.asarray(iv, dtype=np.float64)
            tot += float(np.abs((a[:, 1] - a[:, 0]) * a[:, 2]).sum())
    return tot


def region_sum(bw, c, s, e):
    ch = bw.chroms()
    if c not in ch:
        return 0.0
    s, e = max(0, int(s)), min(int(e), ch[c])
    if e <= s:
        return 0.0
    v = bw.stats(c, s, e, type="sum", exact=True)[0]
    return 0.0 if v is None else abs(v)


def strand_sum(smp, swap, c, s, e, strand):
    k = strand if not swap else ("-" if strand == "+" else "+")
    return region_sum(smp[k], c, s, e)


def mixture_threshold(d):
    """two-component Gaussian mixture on log10 gene-body density (genes with signal); returns the density at which a
    gene is equally likely to belong to the transcribed (upper) and the untranscribed (lower) component"""
    x = np.log10(d[np.isfinite(d) & (d > 0)])
    if len(x) < 200:
        return None, ""
    mu = np.percentile(x, [20, 80]).astype(float); sd = np.array([x.std(), x.std()]) / 2; w = np.array([0.5, 0.5])
    for _ in range(300):
        pdf = w / (sd * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((x[:, None] - mu) / sd) ** 2)
        r = pdf / pdf.sum(1, keepdims=True)
        n = r.sum(0); w = n / len(x); mu_new = (r * x[:, None]).sum(0) / n
        sd = np.sqrt((r * (x[:, None] - mu_new) ** 2).sum(0) / n) + 1e-6
        if np.allclose(mu_new, mu, atol=1e-6):
            mu = mu_new; break
        mu = mu_new
    lo, hi = np.argsort(mu)
    if mu[hi] - mu[lo] < 0.5 or min(w) < 0.05:
        return None, ""
    grid = np.linspace(mu[lo], mu[hi], 2001)
    p = w / (sd * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((grid[:, None] - mu) / sd) ** 2)
    post = p[:, hi] / p.sum(1)
    x0 = grid[np.argmax(post >= 0.5)]
    return float(10 ** x0), (f"two-component mixture of log10 gene-body density: untranscribed mode {10 ** mu[lo]:.3g}, "
                             f"transcribed mode {10 ** mu[hi]:.3g} ({100 * w[hi]:.0f}% of genes with signal)")


def subtract(iv, cut):
    """parts of interval iv=(s,e) outside cut=(s,e)"""
    s, e = iv
    cs, ce = cut
    out = []
    if s < cs:
        out.append((s, min(e, cs)))
    if e > ce:
        out.append((max(s, ce), e))
    return [(a, b) for a, b in out if b > a]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--loci", required=True, help="locus table from annotate_gene_loci.py")
    ap.add_argument("--pairs", required=True, help="pairs table from annotate_gene_loci.py --pairs-out")
    ap.add_argument("--out", required=True)
    ap.add_argument("--partners-out", default="", help="per-partner activity table")
    ap.add_argument("--nascent", nargs="*", default=[], help="PLUS.bw,MINUS.bw per sample (max over samples)")
    ap.add_argument("--combine", choices=["max", "mean"], default="max",
                    help="across samples: max (active in any sample; default) or mean (replicates of one condition)")
    ap.add_argument("--exclude-chroms", default="chrM")
    ap.add_argument("--strand", choices=["auto", "same", "swap"], default="auto")
    ap.add_argument("--min-density", default="auto",
                    help="auto (mixture fit), background (wrong-strand 95th percentile) or reads per million per kb")
    ap.add_argument("--min-unique", type=int, default=500)
    ap.add_argument("--max-antisense-share", type=float, default=0.5,
                    help="nascent: flag genes whose TSSR or gene body has at least this share of opposite-strand signal")
    ap.add_argument("--expression", default="")
    ap.add_argument("--expression-columns", default="", help="comma-separated value columns (default: all numeric)")
    ap.add_argument("--min-expression", type=float, default=1.0)
    a = ap.parse_args()
    if bool(a.nascent) == bool(a.expression):
        sys.exit("give either --nascent or --expression")

    loci = pd.read_csv(a.loci, sep="\t", keep_default_na=False, low_memory=False)
    pairs = pd.read_csv(a.pairs, sep="\t", keep_default_na=False)
    pairs = pairs[pairs.GeneID.isin(set(loci.GeneID))]
    span = loci.set_index("GeneID")[["chr", "strand", "tss", "tes"]]
    part = pairs[["other_gene", "chr", "other_start", "other_end", "other_strand"]].drop_duplicates().reset_index(drop=True)
    part["key"] = part.other_gene + "|" + part.chr + ":" + part.other_start.astype(str) + "-" + part.other_end.astype(str)
    pairs = pairs.merge(part[["other_gene", "chr", "other_start", "other_end", "key"]],
                        on=["other_gene", "chr", "other_start", "other_end"], how="left")
    info = {}

    if a.nascent:
        excl = set(x for x in a.exclude_chroms.split(",") if x)
        smps = [open_stranded(s) for s in a.nascent]
        rng = np.random.default_rng(0)
        iso = loci[(loci.locus_class == "isolated") & ((loci.tes - loci.tss).abs() > 5000)]
        iso = iso.iloc[rng.choice(len(iso), min(2000, len(iso)), replace=False)] if len(iso) else iso
        for s in smps:
            s["total"] = exact_total(s["+"], excl) + exact_total(s["-"], excl)
            sense = anti = 0.0
            for _, g in iso.iterrows():
                lo, hi = sorted((int(g.tss), int(g.tes)))
                other = "-" if g.strand == "+" else "+"
                sense += region_sum(s[g.strand], g.chr, lo, hi)
                anti += region_sum(s[other], g.chr, lo, hi)
            frac = sense / (sense + anti) if sense + anti > 0 else 1.0
            s["swap"] = a.strand == "swap" or (a.strand == "auto" and frac < 0.5)
            print(f" - {s['spec']}: total {s['total']:.0f}, sense fraction {frac:.3f}{' (strands swapped)' if s['swap'] else ''}")

        def density(c, parts, strand):
            """reads per million per kb on `strand` over the list of intervals, max over samples"""
            L = sum(e - b for b, e in parts)
            if L <= 0:
                return np.nan
            v = [sum(strand_sum(s, s["swap"], c, b, e, strand) for b, e in parts) / s["total"] * 1e6 / (L / 1e3) for s in smps]
            return max(v) if a.combine == "max" else float(np.mean(v))

        # every gene: sense-strand gene-body density, and the antisense fraction of signal in its own windows
        # (tssr -30..+300, genebody +300..TES, tesr TES..+4 kb), i.e. how much opposite-strand transcription sits there
        dens_gene, afrac = [], {w: [] for w in ("tssr", "genebody", "tesr")}
        for _, g in loci.iterrows():
            tss, tes, st = int(g.tss), int(g.tes), g.strand
            o = "-" if st == "+" else "+"
            sgn = 1 if st == "+" else -1
            body = sorted((tss + sgn * 500, tes)) if abs(tes - tss) > 1000 else sorted((tss, tes))
            dens_gene.append(density(g.chr, [tuple(body)], st))
            wins = {"tssr": sorted((tss - sgn * 30, tss + sgn * 300)), "genebody": sorted((tss + sgn * 300, tes)),
                    "tesr": sorted((tes, tes + sgn * TESR_BP))}
            for w, (lo, hi) in wins.items():
                if hi <= lo:
                    afrac[w].append(np.nan); continue
                se = sum(strand_sum(sm, sm["swap"], g.chr, lo, hi, st) / sm["total"] for sm in smps)
                an = sum(strand_sum(sm, sm["swap"], g.chr, lo, hi, o) / sm["total"] for sm in smps)
                afrac[w].append(an / (se + an) if se + an > 0 else np.nan)
        dens_gene = np.asarray(dens_gene, float)

        # wrong-strand background over gene bodies without an annotated antisense gene (reported; used with
        # --min-density background)
        cols = [f"ov_{w}_antisense" for w in WINDOWS if f"ov_{w}_antisense" in loci]
        bg = loci[(loci[cols].sum(axis=1) == 0) & ((loci.tes - loci.tss).abs() > 2000)]
        bg = bg.iloc[rng.choice(len(bg), min(3000, len(bg)), replace=False)]
        vals = []
        for _, g in bg.iterrows():
            lo, hi = (int(g.tss) + 500, int(g.tes)) if g.strand == "+" else (int(g.tes), int(g.tss) - 500)
            vals.append(density(g.chr, [(lo, hi)], "-" if g.strand == "+" else "+"))
        vals = np.asarray(vals, float)
        bg95 = float(np.nanpercentile(vals[vals > 0], 95)) if (vals > 0).any() else 0.0
        info["wrong_strand_background_p95"] = bg95
        if a.min_density == "auto":
            thr, how = mixture_threshold(dens_gene)
            if thr is None:
                thr, how = bg95, "95th percentile of wrong-strand gene-body density (mixture fit failed)"
        elif a.min_density == "background":
            thr, how = bg95, f"95th percentile of wrong-strand gene-body density ({len(vals)} genes without antisense genes)"
        else:
            thr, how = float(a.min_density), "user"
        info["threshold"], info["threshold_source"] = thr, how
        print(f" - activity threshold: {thr:.3f} reads per million per kb ({how}); wrong-strand background "
              f"(95th percentile): {bg95:.3f}")

        # antisense partners: whole body on the partner strand. Same-strand partners: outside the gene's TSS..TES+4kb
        dens_full = {}
        for _, p in part.iterrows():
            dens_full[p.key] = density(p.chr, [(int(p.other_start), int(p.other_end))], p.other_strand)
        pd_val, undet = [], []
        for _, r in pairs.iterrows():
            if r.relation == "antisense":
                pd_val.append(dens_full[r.key]); undet.append(False)
                continue
            g = span.loc[r.GeneID]
            lo, hi = (int(g.tss), int(g.tes) + TESR_BP) if g.strand == "+" else (int(g.tes) - TESR_BP, int(g.tss))
            uniq = subtract((int(r.other_start), int(r.other_end)), (lo, hi))
            if sum(e - b for b, e in uniq) < a.min_unique:
                pd_val.append(np.nan); undet.append(True)
            else:
                pd_val.append(density(r.chr, uniq, r.other_strand)); undet.append(False)
        pairs["partner_density"] = pd_val
        pairs["undetermined"] = undet
        pairs["active"] = pairs.undetermined | ((pairs.partner_density >= thr) & (pairs.partner_density > 0))
        part["density_rpm_per_kb"] = part.key.map(dens_full)
        part["active"] = (part.density_rpm_per_kb >= thr) & (part.density_rpm_per_kb > 0)
        source = "nascent"
    else:
        ex = pd.read_csv(a.expression, sep="\t", low_memory=False)
        ex = ex.set_index(ex.columns[0])
        cols = [c for c in a.expression_columns.split(",") if c] or list(ex.select_dtypes("number").columns)
        val = ex[cols].max(axis=1).groupby(level=0).max()
        info["threshold"] = a.min_expression
        info["threshold_source"] = f"expression >= {a.min_expression} ({','.join(cols)})"
        pairs["partner_density"] = pairs.other_gene.map(val)
        pairs["undetermined"] = pairs.partner_density.isna()
        pairs["active"] = pairs.undetermined | (pairs.partner_density >= a.min_expression)
        part["expression"] = part.other_gene.map(val)
        part["active"] = part.expression >= a.min_expression
        source = "expression"
        print(f" - expression table: {len(val)} genes; {pairs.undetermined.mean() * 100:.1f}% of overlap partners not in the "
              f"table (counted active)")

    # per gene flags
    act = pairs[pairs.active]
    out = loci.copy()
    for w in WINDOWS:
        for rel in ("sense", "antisense"):
            n = act[(act.window == w) & (act.relation == rel)].groupby("GeneID").other_gene.nunique()
            out[f"active_ov_{w}_{rel}"] = out.GeneID.map(n).fillna(0).astype(int)
    for rel in ("sense", "antisense"):
        n = act[act.relation == rel].groupby("GeneID").other_gene.nunique()
        out[f"active_overlap_{rel}"] = np.where(out.GeneID.map(n).fillna(0) > 0, "Y", "N")
    out["active_overlap_any"] = np.where((out.active_overlap_sense == "Y") | (out.active_overlap_antisense == "Y"), "Y", "N")
    names_a = act.groupby("GeneID").other_gene.apply(lambda x: ",".join(sorted(set(x))))
    names_i = pairs[~pairs.active].groupby("GeneID").other_gene.apply(lambda x: ",".join(sorted(set(x))))
    out["active_overlapping_genes"] = out.GeneID.map(names_a).fillna("")
    out["inactive_overlapping_genes"] = out.GeneID.map(names_i).fillna("")
    und = pairs[pairs.undetermined].groupby("GeneID").size()
    out["partner_activity_undetermined"] = np.where(out.GeneID.map(und).fillna(0) > 0, "Y", "N")
    out["active_locus_class"] = np.select(
        [out.active_overlap_sense == "Y", out.active_overlap_antisense == "Y", out.overlap_any == "Y"],
        ["active_sense_overlap", "active_antisense_only", "inactive_overlap"], "isolated")
    out["activity_source"] = source
    if source == "nascent":
        out["nascent_genebody_density"] = np.round(dens_gene, 4)
        out["nascent_transcribed"] = np.where(dens_gene >= thr, "Y", "N")
        for w in ("tssr", "genebody", "tesr"):
            out[f"nascent_antisense_frac_{w}"] = np.round(afrac[w], 4)
        # v3.0: opposite-strand signal makes up a large share of the TSSR or gene body (annotated partner or not)
        share = np.fmax(np.nan_to_num(afrac["tssr"]), np.nan_to_num(afrac["genebody"]))
        out["high_antisense_signal"] = np.where(share >= a.max_antisense_share, "Y", "N")
        print(f" - genes whose TSSR or gene body has >= {100 * a.max_antisense_share:.0f}% opposite-strand signal "
              f"(high_antisense_signal): {(share >= a.max_antisense_share).sum()} "
              f"({100 * np.mean(share >= a.max_antisense_share):.1f}%)")
    out.to_csv(a.out, sep="\t", index=False)
    if a.partners_out:
        part.drop(columns="key").to_csv(a.partners_out, sep="\t", index=False)
    vc = out.active_locus_class.value_counts()
    ov = (out.overlap_any == "Y").sum()
    print(f" - {ov} genes with annotated overlaps; {(out.active_overlap_any == 'Y').sum()} with an active partner "
          f"({100 * (out.active_overlap_any == 'Y').sum() / max(ov, 1):.0f}%); classes: " +
          ", ".join(f"{k} {v}" for k, v in vc.items()))
    print(f" - same-strand partners counted active because they could not be separated: "
          f"{int(pairs.undetermined.sum())} pairs ({(out.partner_activity_undetermined == 'Y').sum()} genes)")


if __name__ == "__main__":
    main()
