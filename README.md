# compPASS: comparing Pol II Activity State Shifts

compPASS classifies how RNA Polymerase II (Pol II) occupancy shifts along each gene between two conditions.
Each gene is divided into four windows: upstream (−800 to −30 bp from the TSS), TSS (−30 to +300 bp),
gene body (+300 bp to the TES) and post-TES (TES to +4 kb). compPASS computes three ratios between
adjacent windows and assigns every gene with sufficient Pol II to one of eight occupancy-shift classes,
or to "unshifted". The classes describe changes in crosslinked Pol II occupancy, not mechanism.

| Class (short label) | Pattern | Ratio |
|---|---|---|
| Stalling (`Stall`) | upstream shift: upstream ↑ relative to TSS | upstream / TSS |
| Entering (`Entry`) | TSS shift: TSS ↑ relative to upstream | upstream / TSS |
| Pausing (`Pause`) | promoter-proximal accumulation: TSS ↑ relative to gene body | TSS / gene body |
| Releasing (`Release`) | gene-body shift: gene body ↑ relative to TSS | TSS / gene body |
| Clogging (`Clog`) | gene-body retention: gene body ↑ relative to post-TES | gene body / post-TES |
| Unloading (`Unload`) | post-TES shift: post-TES ↑ relative to gene body | gene body / post-TES |
| Gain / Loss | > 2-fold change of total gene-proximal Pol II, no ratio class met | — |

Exact rules (window and ratio cutoffs, absolute-ratio requirements, precedence and tie-breaks) are given in
Table S1 of the paper and in `scripts/compass_config_file.sh`, where every value can be changed.

---

## Installation

compPASS runs on Linux and macOS (Intel and Apple Silicon). It needs bash, Python 3, R, bedtools and samtools;
deepTools is optional (metagene plots) and DESeq2 is optional (replicate statistics).

```bash
git clone https://github.com/GryderLab/compPASS.git
cd compPASS
conda env create -f environment.yml      # or: mamba env create -f environment.yml
conda activate compPASS
```

On Apple Silicon, if conda cannot find a package for `osx-arm64`, create the environment under Rosetta:
`CONDA_SUBDIR=osx-64 conda env create -f environment.yml`.

A container can be built from the `Dockerfile`: `docker build -t compass:1.0 .` (or converted to Apptainer with
`apptainer build compass.sif docker-daemon://compass:1.0`).

> `compPASS_env.yaml` (versions ≤ 0.0.5) was an exported Linux environment and cannot be solved on macOS.
> Use `environment.yml`.

## Quick start (about 5 minutes)

```bash
bash tests/run_test.sh          # runs compPASS on a chr19 subset of L3.6pl DMSO vs enitociclib Pol II ChIP-seq
python3 tests/check_test_output.py
```

The test runs BAM input with RPM and with median-centering, bigWig input, and re-segmentation of the gene reference.

## Inputs

Put each sample in its own folder under `input/` (or set `COMPASS_DATASOURCE`):

```
input/SAMPLE_NAME/SAMPLE_NAME.bam
input/SAMPLE_NAME/SAMPLE_NAME.bam.bai
input/SAMPLE_NAME/SAMPLE_NAME.flagstat.txt          # samtools flagstat output (used for RPM)
input/SAMPLE_NAME/SpikeIn/spike_map_summary         # optional; only for -m F (spike-in normalization)
```

`spike_map_summary` has one header line and one data line: `total_reads  human_reads  orthogonal_reads`.

bigWig input (`-i bigwig`), for example nascent-RNA data or coverage tracks:

```
input/SAMPLE_NAME/SAMPLE_NAME.bw                    # unstranded coverage (ChIP-seq, CUT&RUN, CUT&Tag)
input/SAMPLE_NAME/SAMPLE_NAME.plus.bw               # or strand-specific signal (PRO-seq, GRO-seq, TT-seq):
input/SAMPLE_NAME/SAMPLE_NAME.minus.bw              #    plus- and minus-strand files
```

With strand-specific input the TSS, gene-body and post-TES windows use sense-strand signal; the upstream window uses
sense signal (`BW_UPSTREAM=sense`) or sense plus divergent antisense signal (`BW_UPSTREAM=both`, closer to
unstranded ChIP). Window sums are divided by the total signal in the bigWig (`BW_NORM=total`) or used as they are
(`BW_NORM=none`, e.g. for spike-in-scaled tracks). Nascent-RNA data have a larger dynamic range than ChIP-seq;
recalibrate the thresholds (below) from replicate tracks before interpreting class sizes.

Other genomes or annotations: build a gene reference from any GTF and re-segment it:

```bash
python3 scripts/make_gene_reference_from_gtf.py --gtf annotation.gtf.gz --out references/my_genes.tsv
bash scripts/run_compPASS_pipeline.sh -A ctrl -B treated -g references/my_genes.tsv -r T
```

One transcript is used per gene (MANE Select, else Ensembl canonical, else the longest basic transcript); genes
< 2 kb are dropped by default (`--min-length`). Window positions are set in `compass_config_file.sh`.

## Running

Two conditions, one library each:

```bash
bash scripts/run_compPASS_pipeline.sh -A DMSO_sample -B treated_sample -n DMSO,treated -o my_run
```

| Option | Meaning | Default |
|---|---|---|
| `-A`, `-B` | control and treated sample folder names | required |
| `-n` | display names `control,treated` | `sample_a,sample_b` |
| `-m` | `T` = RPM; `F` = spike-in (reference-adjusted RPM); `M` = RPM, then median-centering of total gene-proximal Pol II | `T` |
| `-i` | input type: `bam` or `bigwig` | `bam` |
| `-g` | gene reference (tab-separated: chr, start, end, strand, gene, overlap flag) | hg38 RefSeq genes ≥ 2 kb |
| `-r` | `T` = rebuild the four windows from the gene reference | `F` |
| `-p` | `T`/`F` draw metagene profiles (needs deepTools) | `T` |
| `-o` | output folder name | `results` |

Biological replicates (recommended; ≥ 2 per condition):

```bash
bash scripts/run_compPASS_replicates.sh -s samples.tsv -o my_replicate_run
```

where `samples.tsv` has columns `sample`, `condition` (`control` or `case`) and `bam`. Replicate mode classifies the
pooled data and then tests every criterion with DESeq2. Window changes use `~ condition`. Ratio changes use the
interaction `~ condition + condition:replicate + condition:window`. Each gene therefore receives adjusted P values
and a `stat_supported` flag. Every matched replicate pair (replicate *k* of each condition) and every
replicate-vs-replicate pair within a condition is also classified on its own. The within-condition comparisons are null
comparisons, so the percentage of genes they assign to a class is an empirical false-positive rate for your data
and thresholds.

### Normalization

RPM normalization makes Gain and Loss relative: if a perturbation changes Pol II globally, RPM hides it, and
median-centering (`-m M`) assumes it does not happen. Every run reports the global median log2 change of total
gene-proximal Pol II (`*_comp_pol2_normalization.tsv`). Use spike-in normalization (`-m F`) to detect global
changes. Ratio-based classes do not depend on sample-wide scaling.

### Thresholds

Defaults are the approximate 90th percentiles of replicate-to-replicate variability in Pol II ChIP-seq (Fig. S2).
To derive thresholds from your own control replicates:

```bash
python3 scripts/calibrate_thresholds.py control_rep1.bam control_rep2.bam control_rep3.bam > my_thresholds.sh
```

then copy the values into `scripts/compass_config_file.sh`. Recalibrate for assays with a different dynamic range,
such as nascent-RNA data or CUT&Tag.

## Outputs

- `*_pol2_ratio_tb.tsv` and `full_table_*_pol2_ratios.tsv`: window RPM, ratios and log2 fold changes for every
  considered gene, the final class (`ratioclass`), every class whose criteria were met (`criteria_met`), and whether the
  tie-break was used (`ambiguous`).
- `*_genelists/`: genes in each class.
- `*_enrichment_table.txt`: hypergeometric enrichment of each class in each gene category or gene set, with k, n,
  K, N, fold enrichment, P and Benjamini–Hochberg q (all classes × sets tested).
- Plots: window and ratio scatterplots, radar plot, bar plots, donut plot, total-Pol II plots, cumulative distributions,
  and metagene profiles.
- `*_comp_pol2_normalization.tsv`: normalization mode and global median shift.
- Replicate mode: `*_replicate_statistics.tsv` (DESeq2 log2FC and padj for each window, ratio and total; `stat_supported`);
  `replicate_runs_summary.tsv` (per-pair and null runs: % shifted, class composition); `replicate_class_concordance.tsv`
  (per class: genes called in each pair, mean Jaccard, null-to-matched ratio as a false-discovery estimate); `replicate_gene_support.tsv` (per gene: class in each pair and
  number of pairs agreeing with the pooled class).

## Citation

Asante Y, Gryder BE. Rare RNA Polymerase II occupancy-shift patterns mark the cancer-driving genes most affected by
epigenetic perturbation. (2026). Code archived at Zenodo, DOI: [to be assigned].

## Changes in v1.0

See `CHANGELOG.md`.
