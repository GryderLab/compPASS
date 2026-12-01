# compPASS (cluster copy, v0.0.5) vs compPASS_v1 (v1.0): every difference

Compared on 1 Dec 2026, file by file (MD5), with line endings normalized.

| Label | Folder | Version |
|---|---|---|
| **compPASS** | `Q:\software\compPASS` (= `/mnt/vstor/SOM_GENE_BEG33/software/compPASS`) | GitHub `GryderLab/compPASS` main (commit 6a770f8, "version 0.0.5, Feb 4th 2026"), plus local cluster edits and scratch files |
| **compPASS_v1** | `Q:\software\compPASS_v1` | Local branch `revision-v1.0` (commit 06fa6cd, five commits on top of 6a770f8, not pushed), plus one uncommitted script and run outputs |

**Summary:**

- 33 files are byte-identical.
- 15 differ:
  - 7 reference/gene-set files differ only in line endings: the cluster copy has Windows CRLF endings and identical content.
  - 8 are code or environment files with real changes.
- 11 files exist only in compPASS (local scratch).
- 25 files exist only in compPASS_v1.

## 1. Local edits in the cluster copy (compPASS vs GitHub main)

These are differences that were never in either GitHub main or v1.

| File | What the cluster copy has |
|---|---|
| `scripts/compass_config_file.sh` | Hard-coded cluster paths: `DATASOURCE=/mnt/vstor/.../ChIP_seq/hg38/DATA/`, `OUTPUTDIR=.../projects/Pol2_ratios/compPASS_outs/`, `CONDAPATH=.../mamba/miniforge3/envs/`; a dangling `# use RNA-seq` comment |
| `scripts/run_compPASS_pipeline.sh` | `module load SAMtools` and `module load BEDTools/2.30.0-GCC-11.2.0` active (commented out on GitHub) |
| `compPASS_env.yaml` | Lacks `bedtools=2.30.0` and `samtools=1.19.2` (present on GitHub and in v1) |
| `references/*.txt` (7 files) | CRLF line endings only; same genes |

## 2. Files only in the cluster copy (scratch, not part of either release)

| File | What it is |
|---|---|
| `direct_ann_l36pl.sh` + `L36pl_multicov_*.out` + `L36pl_Pol2_siNT5_siTP63_reps1-3_multicov.bed` | SLURM job from 30 Nov 2026 that counts the L3.6pl siNT5/siTP63 Pol II triplicates in compPASS windows. The first try failed on `module load bedtools`. |
| `scripts/compare_ratios_to_pol2.r` | Untested RNA-vs-ratio script; deleted from GitHub in 895f0bc |
| `scripts/gene_2K_coord_hg38.tsv` | Duplicate of the reference. This is what let the v0.0.5 donut plot run on the cluster, because v0.0.5 read the reference from `scripts/`. |
| `scripts/test.sh` | Two-line stub |
| `scripts/dump/*`, `references/DUMP/gene_2K_coord_hg38_segments.bed` | Old function file, old SLURM log, old coverage file, and an older segment file. The old segment file is the one with inverted minus-strand gene bodies. |
| `dump/`, `logs/` | Run scratch |

## 3. Code changes from v0.0.5 to v1.0 (GitHub main → compPASS_v1)

### 3.1 `scripts/run_compPASS_pipeline.sh`

- **Paths and environment**
  - Paths are resolved from the script's own location; the pipeline no longer has to be run from the compPASS folder (`loc=$(pwd)` removed).
  - Conda activation is optional (`CONDAENV`). The pipeline checks for `bedtools`, `samtools`, `Rscript` and `python3` and exits with a message if one is missing.
  - The `module load` lines stay commented out.
- **Normalization (`-m`)**
  - **Default changed from spike-in (`F`) to RPM (`T`).**
  - New `-m M`: RPM followed by median-centering.
  - An unrecognized value now falls back to RPM. It previously fell back to spike-in, despite the message saying RPM.
- **New options**
  - **`-i bam|bigwig`**: bigWig input. `SAMPLE/SAMPLE.bw` is unstranded; `SAMPLE/SAMPLE.plus.bw` + `SAMPLE/SAMPLE.minus.bw` is strand-specific.
    - Spike-in (`-m F`) is refused for bigWig input.
    - Profile plots are switched off for bigWig input.
  - **`-p T|F`**: switch metagene profile plots on or off. They are also skipped automatically if deepTools is missing.
- **Re-segmentation (`-r T`)** is re-enabled; it was commented out. A custom gene reference given with `-g` is now segmented automatically into the output folder. Previously `-g` was effectively ignored.
- **Output folder** is created with `mkdir -p`.
- **Classification step**
  - Thresholds, `LOW_POL2_QUANTILE`, `LOSS_RATIO_RULE`, `GENEREF` and `GENESET_DIR` are exported to the classification step.
  - The pipeline stops with an error if classification fails.
- **Profile plots**: `plotHeatmap.py` receives the bigWig folder (`-d`) and gene BED (`-f`). The test `m == "True"` was a bug: it was missing the `$`.
- **Clean-up**
  - The SLURM log is copied only when it exists; previously the `mv` failed outside SLURM.
  - `chmod 774` is removed.
- Version string changed to `1.0.0`.

### 3.2 `scripts/compass_config_file.sh`

- `LOCATION` is derived from the file's own path; it was hard-coded to the cluster.
- `DATASOURCE` and `OUTPUTDIR` can be overridden with `COMPASS_DATASOURCE` and `COMPASS_OUTPUTDIR`. They default to `input/` and `output/` in the install folder.
- `CONDAPATH`/`CONDAVAL` are replaced by an optional `CONDAENV`.
- New settings:
  - `GENESET_DIR`
  - All classification thresholds: `PROMOTER/TSSR/GENEBODY_L2FC_CUTOFF`, `RATIO_L2FC_CUTOFF`, `RATIO_THRESHOLD`, `TOTAL_L2FC_CUTOFF`
  - `LOW_POL2_QUANTILE`, `LOSS_RATIO_RULE`
  - `BW_UPSTREAM`, `BW_NORM`, `BW_DIVIDE`
- `THREADCOUNT` changed from 8 to 4.
- The unused `TESR_L2FC_CUTOFF` was dropped. In v0.0.5 it was defined but never read.

### 3.3 `scripts/generate_comparison_table_from_multicov.R`

- **chrY exclusion bug fixed.** `exclude_chrY != "T" || exclude_chrY != "F"` was always TRUE, so chrY was never excluded.
- **Row order no longer re-sorted.** v0.0.5 re-sorted rows by chr, gene name and start, which interleaved the windows of gene symbols at more than one locus. v1.0 keeps the four-row blocks and gives duplicated symbols a `|chr:start` suffix (288 symbols in hg38).
- **Windows ordered by label.** The four windows are now taken in label order (Promoter, TSSR, Gene Body, TESR), not in row order reversed for minus-strand genes.
  - Gene length is taken from the gene-body row for both strands. v0.0.5 used the TSSR row for minus-strand genes, which gives the same value only when segments are in the expected order.
- **New global-shift diagnostic.** The pipeline now reports the median log2(case/control) of total gene-proximal Pol II over genes above the low-Pol II quantile, and writes it to `*_comp_pol2_normalization.tsv`. With `-m M`, case values are divided by 2^shift.
- `rbind` in the loop replaced by a list, which is faster. The output is identical.

### 3.4 `scripts/classify_genes_from_pol2_states.R`

- Thresholds are read from the environment (config file). The defaults are unchanged: 0.799 / 0.799 / 0.399 / 0.999 / 1.999.
- **Low-Pol II filter.** It uses `LOW_POL2_QUANTILE` (default 0.3). v0.0.5 used `quantile(..., seq(0,1,0.1))[4]`, which is the same 30th percentile.
- **Gain/Loss cutoff** uses `TOTAL_L2FC_CUTOFF` (default 1, same as before).
- **Loss-type absolute-ratio rule** is configurable with `LOSS_RATIO_RULE`:
  - `control_below` (default) is the v0.0.5 behaviour, control ratio < 1.999.
  - `control_above` and `none` are the alternatives.
- **Tie-break fixed.** When a gene passes more than one ratio class, v1.0 chooses only among the classes that passed. v0.0.5 compared all three ratio L2FCs and could assign a class whose criteria were not met.
- **New output columns:** `criteria_met` (every class whose criteria were met) and `ambiguous` (resolved by tie-break).
- **Bar plot** counts final classes. v0.0.5 counted `mergedclass`, which drops tie-broken genes.
- **Run report**
  - "Overall Gain/Loss Genes" now counts the final class. v0.0.5 counted every gene with a total change above 2-fold, including genes later assigned a ratio class.
  - It now also reports the number of tie-broken genes.
- **Donut-plot bug fixed.** The plot read the gene reference from `scripts/` (where it did not exist on GitHub), and now reads it from `references/`.
- The enrichment dot plot is wider. The radar plot no longer prints to the console.

### 3.5 `scripts/r_functions_compPASS.R`

- **Package loading.** Packages are loaded from the active library. v0.0.5 forced a conda path containing `/envs/compPASS/`, which failed for any other installation.
  - `fmsb` is now a required dependency. v0.0.5 installed it at run time from `cran.case.edu`.
- **Enrichment rewritten.**
  - It uses the final class (`ratioclass`); v0.0.5 used `mergedclass`.
  - It also reads gene sets from `references/genesets_for_enrichment_table/` (`.txt` or MSigDB `.grp`).
  - It reports k, n, K, N, fold enrichment, the hypergeometric P and Benjamini–Hochberg q across all class × gene-set tests. The plot shows −log10 q, coloured at q < 0.05.
  - v0.0.5 reported only −log10 P. It had no multiple-testing correction, and its significance cut was P < 0.05 per test.

### 3.6 `scripts/make_segmented_bed.sh`

- **Minus-strand gene-body fix.** For minus-strand genes the gene-body end was computed from the gene start, which gave an inverted, empty window.
  - This affected only re-segmentation or custom references. The shipped `gene_2K_coord_hg38_segments.bed` was built correctly, and the old broken file is the one in the cluster copy's `references/DUMP/`.
- Windows are clipped at the chromosome start, and blocks with an empty window are skipped.
- Quoting is safer (`rm -f`).

### 3.7 `scripts/plotHeatmap.py`

- Cluster path for bigWigs (`/mnt/vstor/.../DATA/`) and the TSS BED are now arguments (`-d`, `-f`).
- `chgrp beg33` and `dos2unix` calls removed; Windows line endings in gene lists are tolerated instead.
- Spike-in summary is looked up next to the BAM (was next to the bigWig).
- Command-line values (threads, bin size, smoothing, spike-in switch) now reach `read_config_file()`. They were shadowed by globals.

### 3.8 Environment and installation

- `conda_setup.sh` creates the environment from the new platform-independent `environment.yml`. v0.0.5 used `$CONDAVAL env create -f compPASS_env.yaml`, a Linux-pinned export that cannot be solved on macOS.
- `compPASS_env.yaml` is kept unchanged for reference.
- New: `Dockerfile`, `.github/workflows/test.yml` (CI on Linux and macOS), `.gitignore`, `CHANGELOG.md`. (`LICENSE` (GPL-3) and `README.md` are on GitHub main too, but are missing from the cluster copy.)
- `README.md` rewritten (+138/−29 lines): installation, options, outputs, replicate mode, bigWig input, thresholds.

## 4. Files only in compPASS_v1 (new in v1.0)

| File | Purpose |
|---|---|
| `scripts/bigwig_window_signal.py` | Window sums from bigWigs, unstranded or plus/minus. Normalized by bigWig header `sumData` (approximate) or used as-is. |
| `scripts/run_compPASS_replicates.sh`, `scripts/compass_replicates.R`, `scripts/replicate_concordance.py` | Replicate mode: pooled classification; DESeq2 for every window, ratio and total; classification of every matched pair and every within-condition pair (nulls); per-class null-to-matched ratio |
| `scripts/calibrate_thresholds.py` | Thresholds from control replicates (90th percentile of null \|L2FC\|) |
| `scripts/make_gene_reference_from_gtf.py` | Gene reference from any GTF. Writes a real OVERLAP flag (Y/N). The shipped hg38 reference has OVERLAP = Y for every gene, so it carries no information. |
| `references/gene_coord_hg38.tsv` | Gene reference without the 2 kb length filter (28,895 genes) |
| `tests/` | chr19 test BAMs (L3.6pl DMSO vs CDK9i), `run_test.sh`, `check_test_output.py`, `make_test_bigwigs.py` |
| `environment.yml`, `Dockerfile`, `.github/workflows/test.yml`, `CHANGELOG.md`, `.gitignore`, `input/placeholder.txt` | Packaging. `LICENSE` and `README.md` also show up as v1-only, but only because the cluster copy lacks them; both are on GitHub main. |

### Uncommitted in compPASS_v1

- `scripts/run_compPASS_replicates_spikein.sh` (1 Dec 2026). It is the same as `run_compPASS_replicates.sh`, except that library sizes come from a `SPIKE_COUNTS` file (`sample<TAB>spike_reads`) when that variable is set. It is used by `revision_runs/start_spikein.sh`.
- `revision_runs/`, `output/*_v1_*`, `logs/`: revision runs (Rh30 dTAG, L3.6pl CDK9i, AsPC1 siGATA6, RH4 dCBP-1 spike-in).

## 5. Unchanged between the two

Identical in both folders:

- **Gene reference and segments:** `gene_2K_coord_hg38.tsv` and `gene_2K_coord_hg38_segments.bed` (23,895 genes).
- **Helper scripts:**
  - `genes_refseq.hg38fix.bed`
  - `get_primary_count.py`
  - `get_spikein_count.py`
  - `heatmap_config_template.txt`
  - `replot_heatmap_compPASS.sh`
- **Gene sets:** the content of every gene-set file, and the `grp_format` gene sets.
- **Window definitions:**

  | Window | Coordinates |
  |---|---|
  | Promoter | −800 to −30 |
  | TSSR | −30 to +300 |
  | Gene body | +300 to TES |
  | TESR | TES to +4 kb |

- **Ratio formulas and default thresholds.** With the default settings and the shipped reference, v1.0 reproduces v0.0.5 class calls except where the bug fixes above apply:
  - tie-broken genes
  - duplicated gene symbols
  - chrY
  - report counts
