#!/usr/bin/env python3
"""Derive compPASS thresholds from >= 3 control (replicate) Pol II libraries.
Variability per gene = log2[(max + 0.1) / (min + 0.1)] across replicates of window RPM (and of ratios);
thresholds = chosen percentile (default 90th) over genes passing the low-Pol II filter.
Usage: python3 scripts/calibrate_thresholds.py rep1.bam rep2.bam rep3.bam [--percentile 90] [--segments FILE] [--multicov FILE]
Prints shell assignments that can be pasted into scripts/compass_config_file.sh."""
import argparse, subprocess, io, os, sys
import numpy as np, pandas as pd
here = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument("bams", nargs="+"); ap.add_argument("--percentile", type=float, default=90)
ap.add_argument("--segments", default=os.path.join(here, "..", "references", "gene_2K_coord_hg38_segments.bed"))
ap.add_argument("--multicov", default=None, help="reuse (or save) the bedtools multicov table for these BAMs")
a = ap.parse_args()
if len(a.bams) < 3: sys.exit("need at least 3 replicate BAM files")
if a.multicov and os.path.exists(a.multicov):
    mc = pd.read_csv(a.multicov, sep="\t", header=None)
else:
    txt = subprocess.run(["bedtools", "multicov", "-bams", *a.bams, "-bed", a.segments], capture_output=True, text=True, check=True).stdout
    if a.multicov: open(a.multicov, "w").write(txt)
    mc = pd.read_csv(io.StringIO(txt), sep="\t", header=None)
lib = [int(subprocess.run(["samtools", "view", "-c", "-F", "0x904", b], capture_output=True, text=True, check=True).stdout) for b in a.bams]
mc["block"] = np.arange(len(mc)) // 4
reg = mc[5].map({"Promoter": "Prom", "TSSR": "TSSR", "Gene Body": "GB", "TESR": "TESR"})
rpm = {}
for i, b in enumerate(a.bams):
    rpm[i] = pd.DataFrame({"block": mc.block, "reg": reg, "v": mc[7 + i] * 1e6 / lib[i]}).pivot(index="block", columns="reg", values="v")
gb = mc[reg == "GB"].set_index("block"); glen = (gb[2] - gb[1] + 300).values
L = {"Prom": 771, "TSSR": 331, "TESR": 4001}
mean_p = np.mean([rpm[i].Prom for i in rpm], axis=0); mean_t = np.mean([rpm[i].TSSR for i in rpm], axis=0)
keep = (mean_p > np.quantile(mean_p, 0.3)) & (mean_t > np.quantile(mean_t, 0.3))
def var(M): return np.log2((M.max(1) + 0.1) / (M.min(1) + 0.1))
out = {}
for r, name in [("Prom", "PROMOTER_L2FC_CUTOFF"), ("TSSR", "TSSR_L2FC_CUTOFF"), ("GB", "GENEBODY_L2FC_CUTOFF")]:
    M = np.vstack([rpm[i][r].values for i in rpm]).T[keep]; out[name] = np.percentile(var(M), a.percentile)
def ratios(d):
    # as in r_functions_compPASS.R: ratio set to 0 when the denominator window has no reads; rounded to 3 decimals
    st = np.where(d.TSSR != 0, ((d.Prom + .01) / 771) / ((d.TSSR + .01) / 331), 0)
    pa = np.where(d.GB != 0, ((d.TSSR + .01) / 331) / ((d.GB + .01) / (glen + 1)), 0)
    te = np.where(d.TESR != 0, ((d.GB + .01) / (glen + 1)) / ((d.TESR + .01) / 4001), 0)
    return pd.Series(np.round(st, 3)), pd.Series(np.round(pa, 3)), pd.Series(np.round(te, 3))
R = [ratios(rpm[i]) for i in rpm]
rv = [np.percentile(var(np.vstack([R[i][k].values for i in range(len(R))]).T[keep]), a.percentile) for k in range(3)]
out["RATIO_L2FC_CUTOFF"] = float(np.max(rv))
# where do the current defaults fall in this experiment's replicate variability?
from scipy.stats import percentileofscore
defaults = {"Prom": 0.799, "TSSR": 0.799, "GB": 0.399, "TESR": 0.799}
print(f"# percentile of the default window cutoffs within this experiment's replicate variability (range of {len(a.bams)}; all pairs):")
for r in ["Prom", "TSSR", "GB", "TESR"]:
    M = np.vstack([rpm[i][r].values for i in rpm]).T[keep]
    pw = np.concatenate([np.abs(np.log2((M[:, i] + 0.1) / (M[:, j] + 0.1))) for i in range(M.shape[1]) for j in range(i + 1, M.shape[1])])
    print(f"#   {r:5s} default {defaults[r]:.3f}: {percentileofscore(var(M), defaults[r]):.0f}th (range), {percentileofscore(pw, defaults[r]):.0f}th (pairwise); "
          f"{a.percentile:g}th percentile: range {np.percentile(var(M), a.percentile):.3f}, pairwise {np.percentile(pw, a.percentile):.3f}")
print(f"# thresholds from {len(a.bams)} replicates, {keep.sum()} genes, {a.percentile:g}th percentile of replicate variability (range)")
print(f"# ratio-specific values: StR {rv[0]:.3f}, PaR {rv[1]:.3f}, TeR {rv[2]:.3f} (the largest is used)")
for k, v in out.items(): print(f"{k}={v:.3f}")
