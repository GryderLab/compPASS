#!/bin/bash
# compPASS v2.0 - replicate mode.
# Usage: bash scripts/run_compPASS_replicates.sh -s samples.tsv [-o output_name] [-a 0.05] [-g gene_reference.tsv]
#   samples.tsv: tab-separated with header: sample  condition  bam      (condition = control or case; >= 2 per condition)
# Steps: (1) window counts for every BAM; (2) pooled compPASS classification (counts summed per condition, RPM by
# summed mapped reads); (3) DESeq2 statistics per gene for every window, ratio and total; (4) classification of every
# matched replicate pair and of every within-condition replicate pair (null comparisons), with per-class and per-gene
# concordance and the empirical false-positive rate (replicate_runs_summary.tsv, replicate_class_concordance.tsv,
# replicate_gene_support.tsv).
#   v2.0: set SPIKE_COUNTS to a tab file "sample<TAB>spike_reads" (sample names as in the sheet) to use spike-in read
#   counts as library sizes (spike-in normalization); otherwise mapped primary reads (RPM).
set -euo pipefail
libsize_of() { if [[ -n "${SPIKE_COUNTS:-}" ]]; then awk -F'\t' -v s="$1" '$1==s{print $2}' "$SPIKE_COUNTS"; else samtools view -c -F 0x904 "$2"; fi; }
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/compass_config_file.sh"
o="replicates"; a=0.05; g=$GENEREF; s=""
while getopts ":s:o:a:g:h" OPT; do
  case $OPT in s) s=$OPTARG;; o) o=$OPTARG;; a) a=$OPTARG;; g) g=$OPTARG;;
    h) sed -n 2,11p "$0"; exit 0;; *) echo "unknown option"; exit 1;; esac
done
[[ -f "$s" ]] || { echo "sample sheet not found (-s)"; exit 1; }
out="$OUTPUTDIR/$o"; mkdir -p "$out"
GENEREF="$g"; SEG="$REFSOURCE/$(basename "$GENEREF" .tsv)_segments.bed"
[[ -f "$SEG" ]] || { SEG="$out/$(basename "$GENEREF" .tsv)_segments.bed"; bash "$SCRIPTSOURCE/make_segmented_bed.sh" "$GENEREF" "$SEG" "$SCRIPTSOURCE"; }
mapfile -t BAMS < <(awk -F'\t' 'NR>1{print $3}' "$s")
echo "Step 1: counting reads in windows for ${#BAMS[@]} BAM files"
[[ -s "$out/multicov.bed" ]] || bedtools multicov -bams "${BAMS[@]}" -bed "$SEG" > "$out/multicov.bed"
echo "Step 2: library sizes"
{ echo -e "sample\tcondition\tlibsize"
  awk -F'\t' 'NR>1{print $1"\t"$2"\t"$3}' "$s" | while IFS=$'\t' read -r nm cond bam; do
    echo -e "$nm\t$cond\t$(libsize_of "$nm" "$bam")"; done; } > "$out/sheet_libsizes.tsv"
echo "Step 3: pooled classification"
python3 - "$out" <<'PY'
import sys, pandas as pd
out = sys.argv[1]
ss = pd.read_csv(f"{out}/sheet_libsizes.tsv", sep="\t")
mc = pd.read_csv(f"{out}/multicov.bed", sep="\t", header=None)
ctrl = [7 + i for i, c in enumerate(ss.condition) if c == "control"]
case = [7 + i for i, c in enumerate(ss.condition) if c == "case"]
pooled = mc.iloc[:, :7].copy(); pooled[7] = mc[ctrl].sum(axis=1); pooled[8] = mc[case].sum(axis=1)
pooled.to_csv(f"{out}/pooled_gene_coverage.bed", sep="\t", header=False, index=False)
open(f"{out}/pooled_readcounts.txt", "w").write(f"{ss[ss.condition=='control'].libsize.sum()},{ss[ss.condition=='case'].libsize.sum()}")
PY
export PROMOTER_L2FC_CUTOFF TSSR_L2FC_CUTOFF GENEBODY_L2FC_CUTOFF RATIO_L2FC_CUTOFF RATIO_THRESHOLD TOTAL_L2FC_CUTOFF LOW_POL2_QUANTILE LOSS_RATIO_RULE GENEREF GENESET_DIR
Rscript "$SCRIPTSOURCE/generate_comparison_table_from_multicov.R" "$out" pooled_gene_coverage.bed "$(cat "$out/pooled_readcounts.txt")" \
    $pro_start $tssr_start $gene_start $tesr_end "$SCRIPTSOURCE" $EXCLUDE_CHR_Y "$out/pooled_comp_pol2.tsv"
Rscript "$SCRIPTSOURCE/classify_genes_from_pol2_states.R" "$out" pooled_comp_pol2.tsv "$SCRIPTSOURCE" "$GCT" control case "$out/pooled_pol2_ratio_tb.tsv"
echo "Step 4: replicate statistics (DESeq2)"
Rscript "$SCRIPTSOURCE/compass_replicates.R" "$out/multicov.bed" "$out/sheet_libsizes.tsv" "$out/full_table_control_vs_case_pol2_ratios.tsv" "$out/$o" "$a"
echo "Step 5: per-replicate-pair and replicate-vs-replicate (null) classification"
python3 "$SCRIPTSOURCE/replicate_concordance.py" prepare "$out"
tail -n +2 "$out/runs.tsv" | while IFS=$'\t' read -r run kind sa sb d rc; do
  Rscript "$SCRIPTSOURCE/generate_comparison_table_from_multicov.R" "$d" coverage.bed "$rc" \
      $pro_start $tssr_start $gene_start $tesr_end "$SCRIPTSOURCE" $EXCLUDE_CHR_Y "$d/comp_pol2.tsv" > "$d/log.txt" 2>&1
  Rscript "$SCRIPTSOURCE/classify_genes_from_pol2_states.R" "$d" comp_pol2.tsv "$SCRIPTSOURCE" "$GCT" control case "$d/pol2_ratio_tb.tsv" >> "$d/log.txt" 2>&1 \
      || { echo "classification failed for $run (see $d/log.txt)"; exit 1; }
  echo " - $run ($kind: $sa vs $sb) done"
done
python3 "$SCRIPTSOURCE/replicate_concordance.py" summarize "$out"
echo "Done. Results in $out"
