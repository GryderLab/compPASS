#!/usr/bin/env python3
"""Checks on the test runs: outputs exist, CDK9 inhibition is Pausing-dominant, and the median-centered and
bigWig-input runs agree with the default run."""
import os, sys, csv, collections
here = os.path.dirname(os.path.abspath(__file__))
def classes(run):
    out = os.path.join(here, "output", run); tab = os.path.join(out, "DMSO_vs_CDK9i_pol2_ratio_tb.tsv")
    if not os.path.exists(tab): sys.exit(f"missing output: {tab}")
    return {r["GeneID"]: r["ratioclass"] for r in csv.DictReader(open(tab), delimiter="\t")}
base = classes("test_run")
for f in ["DMSO_vs_CDK9i_gene_report.txt", "DMSO_vs_CDK9i_enrichment_table.txt", "DMSO_vs_CDK9i_comp_pol2_normalization.tsv"]:
    if not os.path.exists(os.path.join(here, "output", "test_run", f)): sys.exit(f"missing output: {f}")
cnt = collections.Counter(base.values()); shifted = {k: v for k, v in cnt.items() if k != "None"}
print("class counts:", dict(cnt))
if not shifted or max(shifted, key=shifted.get) != "Pause":
    sys.exit("unexpected result: Pausing should be the most frequent class after CDK9 inhibition")
for run, floor in [("test_median", 0.95), ("test_bigwig", 0.90)]:
    other = classes(run); shared = set(base) & set(other)
    agree = sum(base[g] == other[g] for g in shared) / len(shared)
    print(f"{run}: {agree:.1%} of {len(shared)} shared genes have the same class as the default run")
    if agree < floor: sys.exit(f"{run} agrees with the default run for only {agree:.1%} of genes")
print("test passed")
