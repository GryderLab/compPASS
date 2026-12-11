# Changelog

## 3.0.0

New
- Nascent windows: by default the ChIP windows on the annotated TSS (as in v2.0), which scored best in the v3.0
  evaluation; `NASCENT_WINDOWS="P0,T0,G0"` sets other windows from the annotated TSS (e.g. `-800,0,200` for a TSSR of
  0..+200), and `NASCENT_ANCHOR=peak` places them on each gene's observed pause peak (strongest sense signal within
  ±300 bp of the annotated TSS; default −920..−150 / −150..+260 / +260..TES; anchors in `*_nascent_anchors.tsv`).
- `EXCLUDE_GENES`: genes removed by name (regular expression) before anything is computed; default removes ribosomal
  RNA genes (RNA45SN, RNA28SN, RNA18SN, RNA5-8SN, RNA5S). `COMPASS_EXCLUDE_GENES=none` reproduces v1.0/v2.0 runs
  (with `COMPASS_LEGACY_ROUNDING=T` for v1.0 scale factors).
- Transcription-aware overlap flags (`scripts/overlap_activity.py`): each overlapping partner gene is called transcribed
  or silent, from the run's own strand-specific bigWigs in nascent mode, or for ChIP-seq runs from nascent RNA of the
  same cells (`ACTIVITY_NASCENT`) or an expression table (`EXPRESSION_TABLE`, `MIN_EXPRESSION`). New columns
  `active_overlap_*`, `active_ov_<window>_<strand>`, `active_locus_class`, `active_overlapping_genes`,
  `inactive_overlapping_genes`, `partner_activity_undetermined`; nascent mode also writes each gene's gene-body
  density and the antisense share of signal in its TSSR, gene body and post-TES windows. `-x active_any`,
  `-x active_sense`, `-x active_antisense` remove only genes whose overlapping partner is transcribed;
  `-x antisense_signal` removes genes whose TSSR or gene body carries ≥ 50% opposite-strand nascent signal.
  `*_class_by_locus.tsv` and the run report split overlaps by partner activity.
- `annotate_gene_loci.py --pairs-out`: every (gene, window, overlapping gene) pair; shipped for hg38
  (`references/gene_2K_coord_hg38_loci_pairs.tsv`).
- `scripts/pool_bigwigs.py`: sums replicate bigWigs base by base, to run pooled replicates in nascent mode.
- Tests: nascent runs on the annotated TSS (default and TSSR 0..+200) and on the pause peak, gene removal by name,
  `-x active_any` and `-x antisense_signal` (nascent), ChIP run with PRO-seq partner activity and `-x active_antisense`, replicate pooling (each sample pooled with itself reproduces the run exactly), pairs-table rebuild.

Fixed
- The ratio functions used the default window lengths whatever the windows were (`region_*` in
  `r_functions_compPASS.R` were fixed at −800, −30, +300 and +4 kb and never set from the run's window offsets), so
  custom windows in `compass_config_file.sh` changed the window sums but not the length normalization of the densities.
  Window lengths now follow the windows used. Runs with the default windows are unchanged.

## 2.0.0

New
- Nascent RNA mode (`-a nascent`): strand-specific nascent RNA (ChRO-seq, PRO-seq, GRO-seq, TT-seq) read directly
  from forward/reverse bigWigs. Sample folders are searched for one forward and one reverse track (proseq2.0/ChRO-seq
  `*_plus.bw`/`*_minus.bw`, `*_pl`/`*_mn`, `*_fwd`/`*_rev`, `.F`/`.R` ...; raw tracks preferred over `*rpm*`), or the two
  files are given as `-A PLUS.bw,MINUS.bw`. Sense strand for the TSS, gene-body and post-TES windows; sense +
  divergent antisense for the upstream window (`NASCENT_UPSTREAM`). Automatic strand-orientation check and swap
  (`NASCENT_STRAND`), reported in `*_nascent_qc.tsv`. Reads per million from exact totals excluding chrM.
- Overlapping / complex loci: `annotate_gene_loci.py` flags, for every gene, other genes overlapping each window
  (sense/antisense), bidirectional promoters, TSSs inside other genes, tandem/convergent downstream genes, local gene
  density and distances to neighbouring genes (shipped for hg38: `references/gene_2K_coord_hg38_loci.tsv`; built
  automatically for custom references). Flags are added to the output tables; `*_class_by_locus.tsv` gives the locus
  composition of each class. `-x any|sense|antisense|<flags>` removes flagged genes before the analysis. TSS/TES
  support from MANE Select v1.5 (`mane_tss_match`, `mane_tes_match`, `annotation_mismatch`; MANE summary shipped in
  `references/`), so `-x overlap_any,annotation_mismatch` gives isolated genes with well-supported ends.
- `-d` sets the data folder on the command line.
- Replicate mode: `SPIKE_COUNTS` (file `sample<TAB>spike_reads`) uses spike-in read counts as library sizes
  (previously the separate, uncommitted `run_compPASS_replicates_spikein.sh`, which is kept as a wrapper).
- Tests: nascent mode on L3.6pl Ctrl vs CDK9i PRO-seq (chr19:1-20 Mb), swapped-strand input, `-x any`, locus-table rebuild.

Changed
- bigWig normalization uses exact totals (sum over all intervals); v1.0 used the header `sumData`, a zoom-level
  approximation (1-5% off for coverage tracks). Affects total-change classes for bigWig input only marginally.
- RPM scale factors are no longer rounded to three decimals (1e6/reads was rounded, e.g. 1e6/48.76 M = 0.02051 became
  0.021, +2.4%; the error differs between samples and shifts every log2 change by the difference). On the test data
  classes are identical, but on the published runs 2.6% (CDK9i, L3.6pl), 0.4% (MEKi, SMS-CTR) and 0.2% (dCBP-1, RH4) of
  considered genes change class, mostly borderline genes moving between None and Pausing, Gain, Loss or Clogging.
  `COMPASS_LEGACY_ROUNDING=T` reproduces v1.0 exactly (and the published v0.0.5 classes for >= 99.97% of shared genes).
- The Pol II table (step 4b) is always rebuilt, so a change of normalization or `-x` is never mixed with an older table.
- Donut plot: genes removed with `-x` are not counted as depleted.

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
