# Changelog

## 1.0.0 (revision)

Installation and portability
- New platform-independent `environment.yml` (the exported Linux environment `compPASS_env.yaml` could not be solved on macOS); Dockerfile.
- Installation path resolved from the script location (was hard-coded to the lab cluster); conda activation optional; no SLURM dependency.
- R packages loaded from the active library (was forced to a conda path containing `/envs/compPASS/`); `fmsb` now an environment dependency (was installed at run time from a university CRAN mirror).
- `plotHeatmap.py`: cluster paths, `chgrp` and `dos2unix` calls removed; bigWig folder and gene BED are arguments; command-line values now reach `read_config_file()`.
- RPM is the default normalization (`-m T`); spike-in (`-m F`) is optional (previously the default silently required spike-in files).
- `--resegment` re-enabled; custom gene references are segmented automatically.
- An unrecognized `-m` value now falls back to RPM, as the message says (it previously fell back to spike-in).

Correctness
- chrY exclusion never ran (`||` instead of `&&`); fixed.
- Window assignment uses segment labels rather than row order; gene symbols at more than one locus get unique identifiers (they could previously be merged).
- Tie-break among multiple passing ratio classes now chooses only among passing classes (could assign a class whose criteria were not met).
- Run report counts Gain/Loss from the final class (previously counted all genes with > 2-fold total change).
- Donut plot read the gene reference from the wrong folder; fixed.
- `make_segmented_bed.sh` built an inverted gene-body window for minus-strand genes (end computed from the gene start), so
  re-segmenting or using a custom gene reference broke minus-strand genes. Fixed; re-segmenting the shipped reference now
  reproduces the shipped segment file exactly (checked in the test). Windows are clipped at the chromosome start.
- Bar plot uses final classes.

New
- All thresholds, the low-Pol II filter and the loss-class absolute-ratio rule are configurable (`compass_config_file.sh`).
- Per-gene `criteria_met` and `ambiguous` columns.
- Enrichment table reports k, n, K, N, fold enrichment, P and Benjamini–Hochberg q; gene-set folders (MSigDB .grp or plain lists) are read automatically.
- Replicate mode (`run_compPASS_replicates.sh`, `compass_replicates.R`): pooled classification plus DESeq2 statistics for every window, ratio and total.
- Replicate mode also classifies every matched replicate pair and every within-condition replicate pair (null comparisons)
  and reports per-class and per-gene concordance and the empirical false-positive rate (`replicate_concordance.py`).
- `calibrate_thresholds.py`: derive thresholds from control replicates.
- bigWig input (`-i bigwig`): unstranded coverage or strand-specific nascent-RNA tracks (`bigwig_window_signal.py`).
- Median-centering normalization (`-m M`); every run reports the global median shift of total gene-proximal Pol II.
- `make_gene_reference_from_gtf.py`: gene reference from any GTF (other genomes and annotations).
- Test dataset (BAM, median-centering, bigWig and re-segmentation checks) and continuous integration on Linux and macOS.
