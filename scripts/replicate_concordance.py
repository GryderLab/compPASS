#!/usr/bin/env python3
"""compPASS v1.0 - replicate concordance and empirical false-positive rate.

Mode 'prepare': writes two-sample coverage files for every matched control/case replicate pair
(replicate k of each condition, in sample-sheet order) and for every within-condition replicate pair
("null" comparisons, in which no biology should be called), plus runs.tsv listing them.
Mode 'summarize': reads the per-run class tables and the pooled table and writes
  replicate_runs_summary.tsv      % of considered genes shifted, and class composition, per run
  replicate_class_concordance.tsv per class: genes called in each matched pair, mean pairwise Jaccard, and the mean number
                                  of genes called in null vs matched comparisons (null_to_matched: a per-class false-discovery estimate)
  replicate_gene_support.tsv      per gene: class in each matched pair, number of pairs agreeing with pooled class
and prints the empirical false-positive rate (mean % of considered genes shifted in null comparisons).

Usage: replicate_concordance.py prepare   OUTDIR      (needs OUTDIR/multicov.bed and OUTDIR/sheet_libsizes.tsv)
       replicate_concordance.py summarize OUTDIR
"""
import sys, os, itertools
import numpy as np, pandas as pd

CLASSES = ["Stall", "Entry", "Pause", "Release", "Clog", "Unload", "Gain", "Loss"]


def prepare(out):
    ss = pd.read_csv(f"{out}/sheet_libsizes.tsv", sep="\t")
    mc = pd.read_csv(f"{out}/multicov.bed", sep="\t", header=None)
    col = {s: 7 + i for i, s in enumerate(ss["sample"])}
    lib = dict(zip(ss["sample"], ss["libsize"]))
    ctrl = list(ss[ss.condition == "control"]["sample"]); case = list(ss[ss.condition == "case"]["sample"])
    runs = []
    for k in range(min(len(ctrl), len(case))):
        runs.append((f"pair{k + 1}", "matched", ctrl[k], case[k]))
    for cond, reps in [("control", ctrl), ("case", case)]:
        for a, b in itertools.combinations(reps, 2):
            runs.append((f"null_{a}_vs_{b}", "null", a, b))
    os.makedirs(f"{out}/runs", exist_ok=True)
    rows = []
    for name, kind, a, b in runs:
        d = f"{out}/runs/{name}"; os.makedirs(d, exist_ok=True)
        t = mc.iloc[:, :7].copy(); t[7] = mc[col[a]]; t[8] = mc[col[b]]
        t.to_csv(f"{d}/coverage.bed", sep="\t", header=False, index=False)
        rows.append((name, kind, a, b, d, f"{lib[a]},{lib[b]}"))
    pd.DataFrame(rows, columns=["run", "kind", "sample_a", "sample_b", "dir", "readcounts"]).to_csv(f"{out}/runs.tsv", sep="\t", index=False)
    print(f" - {sum(r[1] == 'matched' for r in rows)} matched pairs, {sum(r[1] == 'null' for r in rows)} null comparisons")


def read_classes(path):
    t = pd.read_csv(path, sep="\t", keep_default_na=False)
    t["ratioclass"] = t["ratioclass"].replace({"": "None", "NA": "None"})
    return t.set_index("GeneID")["ratioclass"]


def kappa(x, y):
    cats = sorted(set(x) | set(y)); ct = pd.crosstab(pd.Categorical(x, cats), pd.Categorical(y, cats), dropna=False).values
    n = ct.sum(); po = np.trace(ct) / n; pe = (ct.sum(0) * ct.sum(1)).sum() / n ** 2
    return (po - pe) / (1 - pe) if pe < 1 else np.nan


def summarize(out):
    runs = pd.read_csv(f"{out}/runs.tsv", sep="\t", keep_default_na=False)
    pooled = read_classes(f"{out}/pooled_pol2_ratio_tb.tsv")
    res, calls = [], {}
    for r in runs.itertuples():
        c = read_classes(f"{r.dir}/pol2_ratio_tb.tsv"); calls[r.run] = c
        vc = c.value_counts(); shifted = int((c != "None").sum())
        row = dict(run=r.run, kind=r.kind, sample_a=r.sample_a, sample_b=r.sample_b, considered=len(c), shifted=shifted,
                   pct_shifted=round(100 * shifted / len(c), 2))
        for k in CLASSES:
            row[f"pct_{k}"] = round(100 * vc.get(k, 0) / shifted, 2) if shifted else 0.0
        res.append(row)
    vc = pooled.value_counts(); sh = int((pooled != "None").sum())
    res.append(dict(run="pooled", kind="pooled", sample_a="all control", sample_b="all case", considered=len(pooled), shifted=sh,
                    pct_shifted=round(100 * sh / len(pooled), 2), **{f"pct_{k}": round(100 * vc.get(k, 0) / sh, 2) if sh else 0.0 for k in CLASSES}))
    S = pd.DataFrame(res); S.to_csv(f"{out}/replicate_runs_summary.tsv", sep="\t", index=False)
    matched = [r for r in runs.itertuples() if r.kind == "matched"]
    null = S[S.kind == "null"]
    if len(matched) >= 2:
        conc = []
        for k in CLASSES:
            sets = {r.run: set(calls[r.run][calls[r.run] == k].index) for r in matched}
            jac = [len(sets[a] & sets[b]) / len(sets[a] | sets[b]) for a, b in itertools.combinations(sets, 2) if sets[a] | sets[b]]
            mean_matched = np.mean([len(s) for s in sets.values()])
            null_runs = [r.run for r in runs.itertuples() if r.kind == "null"]
            mean_null = np.mean([(calls[r] == k).sum() for r in null_runs]) if null_runs else np.nan
            conc.append(dict(cls=k, **{f"n_{r}": len(s) for r, s in sets.items()}, mean_jaccard=round(np.mean(jac), 3) if jac else np.nan,
                             mean_n_matched=round(mean_matched, 1), mean_n_null=round(mean_null, 1) if len(null) else np.nan,
                             null_to_matched=round(mean_null / mean_matched, 3) if len(null) and mean_matched else np.nan))
        pd.DataFrame(conc).to_csv(f"{out}/replicate_class_concordance.tsv", sep="\t", index=False)
        g = pd.DataFrame({r.run: calls[r.run] for r in matched})
        g["pooled"] = pooled.reindex(g.index).fillna("not_considered")
        g["pairs_agreeing_with_pooled"] = sum((g[r.run] == g["pooled"]).astype(int) for r in matched)
        g.to_csv(f"{out}/replicate_gene_support.tsv", sep="\t")
        shared = g.dropna(subset=[r.run for r in matched])
        ks = [kappa(shared[a.run], shared[b.run]) for a, b in itertools.combinations(matched, 2)]
        print(f" - agreement between matched replicate pairs: Cohen's kappa {np.mean(ks):.2f} (range {min(ks):.2f}-{max(ks):.2f})")
    if len(null):
        print(f" - empirical false-positive rate (replicate vs replicate): {null.pct_shifted.mean():.2f}% of considered genes "
              f"(range {null.pct_shifted.min():.2f}-{null.pct_shifted.max():.2f}%); matched control vs case: "
              f"{S[S.kind == 'matched'].pct_shifted.mean():.2f}%")


if __name__ == "__main__":
    {"prepare": prepare, "summarize": summarize}[sys.argv[1]](sys.argv[2])
