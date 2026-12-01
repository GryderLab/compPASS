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
#  8. the locus table rebuilt from the shipped segments reproduces the shipped locus table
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
bash "$HERE/../scripts/run_compPASS_pipeline.sh" -a nascent -n Ctrl,CDK9i -o test_nascent_swapped \
    -A "$T/Ctrl_chr19/Ctrl_chr19_dedup_QC_end_minus.bw,$T/Ctrl_chr19/Ctrl_chr19_dedup_QC_end_plus.bw" \
    -B "$T/CDK9i_chr19/CDK9i_chr19_dedup_QC_end_minus.bw,$T/CDK9i_chr19/CDK9i_chr19_dedup_QC_end_plus.bw"
bash "$HERE/../scripts/run_compPASS_pipeline.sh" -A DMSO_chr19 -B CDK9i_chr19 -n DMSO,CDK9i -o test_exclude_any -p F -x any
python3 "$HERE/../scripts/annotate_gene_loci.py" --segments "$HERE/../references/gene_2K_coord_hg38_segments.bed" \
    --annotation "$HERE/../references/gene_coord_hg38.tsv" --mane "$HERE/../references/MANE.GRCh38.v1.5.summary.txt.gz" \
    --out "$HERE/output/loci_rebuilt.tsv"
cmp "$HERE/output/loci_rebuilt.tsv" "$HERE/../references/gene_2K_coord_hg38_loci.tsv" && echo "locus table rebuilt identically"
