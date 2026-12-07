#!/usr/bin/env python3
"""Checks on the test runs: outputs exist, CDK9 inhibition is Pausing-dominant, and the median-centered and
bigWig-input runs agree with the default run. v2.0: nascent RNA mode (Pausing-dominant, strand check), overlap exclusion.
v3.0: nascent windows from the annotated TSS (default) or the pause peak, transcription-aware overlap flags (-x active_*),
replicate pooling, genes removed by name (EXCLUDE_GENES)."""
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
# v3.0 nascent windows: sharper TSSR 0..+200 from the annotated TSS, and windows on the pause peak
for run, label in (("test_nascent_tss200", "TSSR 0..+200 from the annotated TSS"), ("test_nascent_peak", "windows on the pause peak")):
    c = classes(run, "Ctrl_vs_CDK9i"); cnt = collections.Counter(c.values())
    shifted = {k: v for k, v in cnt.items() if k != "None"}
    print(f"nascent ({label}) class counts:", dict(cnt))
    if not shifted or max(shifted, key=shifted.get) != "Pause": sys.exit(f"nascent run with {label} is not Pausing-dominant")
cov = os.path.join(here, "output", "test_nascent_tss200", "Ctrl_vs_CDK9i_gene_coverage.bed")
tl = {int(r[2]) - int(r[1]) for r in csv.reader(open(cov), delimiter="\t") if r[5] == "TSSR"}
if tl != {200}: sys.exit(f"TSSR windows of the 0..+200 run are not 200 bp ({sorted(tl)[:5]})")
print("TSSR 0..+200 run: every TSSR window is 200 bp")
anc = os.path.join(here, "output", "test_nascent_peak", "Ctrl_vs_CDK9i_nascent_anchors.tsv")
if not os.path.exists(anc): sys.exit("pause-peak anchors table missing")
off = sorted(float(r["pause_peak_offset_bp"]) for r in csv.DictReader(open(anc), delimiter="\t") if float(r["signal_in_search"]) > 0)
med = off[len(off) // 2]
print(f"pause-peak anchors: median offset +{med:.0f} bp over {len(off)} genes with signal")
if not 20 <= med <= 120: sys.exit("median pause-peak offset outside +20..+120 bp")
ex = table("test_exclude_genes")
if {"UBA52", "JUNB"} & set(ex): sys.exit("EXCLUDE_GENES did not remove UBA52 and JUNB")
print(f"EXCLUDE_GENES: UBA52 and JUNB removed ({len(ex)} genes considered)")
# v3.0 transcription-aware overlap flags
nt = table("test_nascent", "Ctrl_vs_CDK9i")
if "active_locus_class" not in next(iter(nt.values())): sys.exit("activity flags missing from the nascent ratio table")
na = table("test_nascent_active", "Ctrl_vs_CDK9i")
if any(r["active_overlap_any"] == "Y" for r in na.values()): sys.exit("-x active_any left genes with a transcribed partner")
kept_silent = sum(r["overlap_any"] == "Y" for r in na.values())
shared = set(nt) & set(na); agree = sum(nt[g]["ratioclass"] == na[g]["ratioclass"] for g in shared) / len(shared)
print(f"-x active_any: {len(na)} of {len(nt)} genes kept, {kept_silent} of them overlapping only silent genes; {agree:.1%} keep their class")
if kept_silent == 0: sys.exit("-x active_any removed every overlapping gene")
if agree < 0.98: sys.exit("excluding genes with transcribed partners changed the class of kept genes")
ca = table("test_chip_active_antisense")
if any(r["active_overlap_antisense"] == "Y" for r in ca.values()): sys.exit("-x active_antisense left genes with a transcribed antisense partner")
print(f"ChIP run with PRO-seq partner activity, -x active_antisense: {len(ca)} genes kept")
pl = classes("test_nascent_pooled", "Ctrl_vs_CDK9i")
if pl != classes("test_nascent", "Ctrl_vs_CDK9i"): sys.exit("pooled (self + self) bigWigs did not reproduce the nascent run")
print("pool_bigwigs.py: pooled replicates reproduce the nascent run")
hs = table("test_nascent_antisense_signal", "Ctrl_vs_CDK9i")
if any(r["high_antisense_signal"] == "Y" for r in hs.values()): sys.exit("-x antisense_signal left genes with high opposite-strand signal")
flagged = sum(r["high_antisense_signal"] == "Y" for r in nt.values())
print(f"-x antisense_signal: {len(hs)} genes kept ({flagged} flagged genes among {len(nt)} considered without exclusion)")
print("test passed")
