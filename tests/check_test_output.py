#!/usr/bin/env python3
"""Minimal checks on the test run: outputs exist and CDK9 inhibition is Pausing-dominant."""
import os, sys, csv, collections
here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, "output", "test_run")
tab = os.path.join(out, "DMSO_vs_CDK9i_pol2_ratio_tb.tsv")
for f in [tab, os.path.join(out, "DMSO_vs_CDK9i_gene_report.txt"), os.path.join(out, "DMSO_vs_CDK9i_enrichment_table.txt")]:
    if not os.path.exists(f): sys.exit(f"missing output: {f}")
cls = collections.Counter(r["ratioclass"] for r in csv.DictReader(open(tab), delimiter="\t"))
shifted = {k: v for k, v in cls.items() if k != "None"}
print("class counts:", dict(cls))
if not shifted or max(shifted, key=shifted.get) != "Pause":
    sys.exit("unexpected result: Pausing should be the most frequent class after CDK9 inhibition")
print("test passed")
