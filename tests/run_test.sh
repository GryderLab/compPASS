#!/bin/bash
# compPASS tests: L3.6pl DMSO vs enitociclib Pol II ChIP-seq, reads on chr19:1-20 Mb (GSE271732, replicate 1, read 1)
#  1. BAM input, RPM normalization (default)       -> output/test_run
#  2. BAM input, median-centering (-m M)            -> output/test_median
#  3. bigWig input made from the same BAMs (-i bigwig) -> output/test_bigwig
#  4. re-segmenting the shipped gene reference reproduces the shipped segment file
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
