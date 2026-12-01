#!/usr/bin/env python3
"""Checks on the test runs: outputs exist, CDK9 inhibition is Pausing-dominant, and the median-centered and
bigWig-input runs agree with the default run. v2.0: nascent RNA mode (Pausing-dominant, strand check), overlap exclusion."""
import os, sys, csv, collections
here = os.path.dirname(os.path.abspath(__file__))
def table(run, name="DMSO_vs_CDK9i"):
    out = os.path.join(here, "output", run); tab = os.path.join(out, f"{name}_pol2_ratio_tb.tsv")
    if not os.path.exists(tab): sys.exit(f"missing output: {tab}")
    return {r["GeneID"]: r for r in csv.DictReader(open(tab), delimiter="\t")}
def classes(run, name="DMSO_vs_CDK9i"):
    return {g: r["ratioclass"] for g, r in table(run, name).items()}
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
# v2.0 nascent RNA mode
nas = classes("test_nascent", "Ctrl_vs_CDK9i"); cnt = collections.Counter(nas.values())
shifted = {k: v for k, v in cnt.items() if k != "None"}
print("nascent class counts:", dict(cnt))
if not shifted or max(shifted, key=shifted.get) != "Pause":
    sys.exit("unexpected nascent result: Pausing should be the most frequent class after CDK9 inhibition (PRO-seq)")
qc = list(csv.DictReader(open(os.path.join(here, "output", "test_nascent", "Ctrl_vs_CDK9i_nascent_qc.tsv")), delimiter="\t"))
if any(r["strand_swapped"] != "False" or float(r["genebody_sense_fraction_used"]) < 0.7 for r in qc):
    sys.exit("nascent strand check failed on correctly oriented input")
if any(float(r["total_signal"]) > 500000 for r in qc):
    sys.exit("chrM was not excluded from the nascent normalization total")
swp = classes("test_nascent_swapped", "Ctrl_vs_CDK9i")
if swp != nas: sys.exit("swapped forward/reverse input did not reproduce the nascent run")
print("nascent: Pausing-dominant; swapped input detected and reproduced exactly")
# v2.0 overlap flags and exclusion
full, excl = table("test_run"), table("test_exclude_any")
if any(r["overlap_any"] == "Y" for r in excl.values()): sys.exit("-x any left genes at overlapping loci")
if "locus_class" not in next(iter(full.values())): sys.exit("locus flags missing from the ratio table")
shared = set(full) & set(excl)
agree = sum(full[g]["ratioclass"] == excl[g]["ratioclass"] for g in shared) / len(shared)
print(f"-x any: {len(excl)} of {len(full)} genes kept; {agree:.1%} keep their class")
if agree < 0.98: sys.exit("excluding overlapping loci changed the class of kept genes")
print("test passed")
