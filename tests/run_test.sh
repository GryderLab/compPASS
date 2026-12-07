#!/bin/bash
# compPASS tests: L3.6pl DMSO vs enitociclib Pol II ChIP-seq, reads on chr19:1-20 Mb (GSE271732, replicate 1, read 1)
#  1. BAM input, RPM normalization (default)       -> output/test_run
#  2. BAM input, median-centering (-m M)            -> output/test_median
#  3. bigWig input made from the same BAMs (-i bigwig) -> output/test_bigwig
#  4. re-segmenting the shipped gene reference reproduces the shipped segment file
# v2.0:
#  5. nascent RNA mode (-a nascent): L3.6pl Ctrl vs CDK9i PRO-seq (GSE271735, replicate 1), proseq2.0 forward/reverse
#     3'-end bigWigs cut to chr19:1-20 Mb, sample folders found by pattern      -> output/test_nascent
#     (each test bigWig also carries three synthetic chrM counts of 5,000 to exercise the chrM exclusion from the total)
#  6. the same with forward and reverse files given as swapped paths (auto strand check) -> output/test_nascent_swapped
#  7. ChIP run excluding every gene at an overlapping locus (-x any)          -> output/test_exclude_any
#  8. the locus table rebuilt from the shipped segments reproduces the shipped locus table (and overlap pairs table)
# v3.0:
#  5. nascent windows: on the annotated TSS (default, ChIP windows), a sharper TSSR 0..+200 from the annotated TSS
#     (COMPASS_NASCENT_WINDOWS=-800,0,200) and on each gene's observed pause peak (COMPASS_NASCENT_ANCHOR=peak)
#                                                    -> output/test_nascent_tss200, output/test_nascent_peak
# 13. genes removed by name (EXCLUDE_GENES; default rRNA genes; here two chr19 genes) -> output/test_exclude_genes
#  9. nascent run excluding genes whose overlapping partner is transcribed (-x active_any) -> output/test_nascent_active
# 10. ChIP run with partner activity from the PRO-seq bigWigs (ACTIVITY_NASCENT) and -x active_antisense
#                                                                            -> output/test_chip_active_antisense
# 11. replicate pooling (pool_bigwigs.py): each sample pooled with itself reproduces the nascent run exactly
#                                                                            -> output/test_nascent_pooled
# 12. nascent run excluding genes with >= 50% opposite-strand signal in the TSSR or gene body (-x antisense_signal)
#                                                                            -> output/test_nascent_antisense_signal
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export COMPASS_DATASOURCE="$HERE/data"
export COMPASS_OUTPUTDIR="$HERE/output"
mkdir -p "$COMPASS_OUTPUTDIR"
bash "$HERE/../scripts/run_compPASS_pipeline.sh" -A DMSO_chr19 -B CDK9i_chr19 -n DMSO,CDK9i -o test_run -p F
bash "$HERE/../scripts/run_compPASS_pipeline.sh" -A DMSO_chr19 -B CDK9i_chr19 -n DMSO,CDK9i -o test_median -p F -m M
python3 "$HERE/make_test_bigwigs.py"
COMPASS_DATASOURCE="$HERE/output/bigwig_input" bash "$HERE/../scripts/run_compPASS_pipeline.sh" \
    -A DMSO_chr19 -B CDK9i_chr19 -n DMSO,CDK9i -o test_bigwig -i bigwig
bash "$HERE/../scripts/make_segmented_bed.sh" "$HERE/../references/gene_2K_coord_hg38.tsv" "$HERE/output/resegmented.bed" "$HERE/../scripts"
cmp "$HERE/output/resegmented.bed" "$HERE/../references/gene_2K_coord_hg38_segments.bed" && echo "re-segmentation reproduces the shipped segments"
T="$HERE/data_nascent"
bash "$HERE/../scripts/run_compPASS_pipeline.sh" -a nascent -d "$T" -A Ctrl_chr19 -B CDK9i_chr19 -n Ctrl,CDK9i -o test_nascent
COMPASS_NASCENT_WINDOWS="-800,0,200" bash "$HERE/../scripts/run_compPASS_pipeline.sh" -a nascent -d "$T" -A Ctrl_chr19 -B CDK9i_chr19 \
    -n Ctrl,CDK9i -o test_nascent_tss200
COMPASS_NASCENT_ANCHOR=peak bash "$HERE/../scripts/run_compPASS_pipeline.sh" -a nascent -d "$T" -A Ctrl_chr19 -B CDK9i_chr19 \
    -n Ctrl,CDK9i -o test_nascent_peak
bash "$HERE/../scripts/run_compPASS_pipeline.sh" -a nascent -n Ctrl,CDK9i -o test_nascent_swapped \
    -A "$T/Ctrl_chr19/Ctrl_chr19_dedup_QC_end_minus.bw,$T/Ctrl_chr19/Ctrl_chr19_dedup_QC_end_plus.bw" \
    -B "$T/CDK9i_chr19/CDK9i_chr19_dedup_QC_end_minus.bw,$T/CDK9i_chr19/CDK9i_chr19_dedup_QC_end_plus.bw"
bash "$HERE/../scripts/run_compPASS_pipeline.sh" -A DMSO_chr19 -B CDK9i_chr19 -n DMSO,CDK9i -o test_exclude_any -p F -x any
python3 "$HERE/../scripts/annotate_gene_loci.py" --segments "$HERE/../references/gene_2K_coord_hg38_segments.bed" \
    --annotation "$HERE/../references/gene_coord_hg38.tsv" --mane "$HERE/../references/MANE.GRCh38.v1.5.summary.txt.gz" \
    --out "$HERE/output/loci_rebuilt.tsv" --pairs-out "$HERE/output/loci_pairs_rebuilt.tsv"
cmp "$HERE/output/loci_rebuilt.tsv" "$HERE/../references/gene_2K_coord_hg38_loci.tsv" && echo "locus table rebuilt identically"
cmp "$HERE/output/loci_pairs_rebuilt.tsv" "$HERE/../references/gene_2K_coord_hg38_loci_pairs.tsv" && echo "overlap pairs table rebuilt identically"
# v3.0
bash "$HERE/../scripts/run_compPASS_pipeline.sh" -a nascent -d "$T" -A Ctrl_chr19 -B CDK9i_chr19 -n Ctrl,CDK9i -o test_nascent_active -x active_any
COMPASS_ACTIVITY_NASCENT="$T/Ctrl_chr19/Ctrl_chr19_dedup_QC_end_plus.bw,$T/Ctrl_chr19/Ctrl_chr19_dedup_QC_end_minus.bw $T/CDK9i_chr19/CDK9i_chr19_dedup_QC_end_plus.bw,$T/CDK9i_chr19/CDK9i_chr19_dedup_QC_end_minus.bw" \
    bash "$HERE/../scripts/run_compPASS_pipeline.sh" -A DMSO_chr19 -B CDK9i_chr19 -n DMSO,CDK9i -o test_chip_active_antisense -p F -x active_antisense
PL="$HERE/output/pooled_input"
for s in Ctrl_chr19 CDK9i_chr19; do
    mkdir -p "$PL/$s"
    for st in plus minus; do
        python3 "$HERE/../scripts/pool_bigwigs.py" --out "$PL/$s/${s}_dedup_QC_end_${st}.bw" "$T/$s/${s}_dedup_QC_end_${st}.bw" "$T/$s/${s}_dedup_QC_end_${st}.bw"
    done
done
bash "$HERE/../scripts/run_compPASS_pipeline.sh" -a nascent -d "$PL" -A Ctrl_chr19 -B CDK9i_chr19 -n Ctrl,CDK9i -o test_nascent_pooled
bash "$HERE/../scripts/run_compPASS_pipeline.sh" -a nascent -d "$T" -A Ctrl_chr19 -B CDK9i_chr19 -n Ctrl,CDK9i -o test_nascent_antisense_signal \
    -x antisense_signal
COMPASS_EXCLUDE_GENES='^(UBA52|JUNB)$' bash "$HERE/../scripts/run_compPASS_pipeline.sh" -A DMSO_chr19 -B CDK9i_chr19 -n DMSO,CDK9i \
    -o test_exclude_genes -p F
