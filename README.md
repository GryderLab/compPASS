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

A container is also provided: `docker run --rm -v $PWD:/data ghcr.io/gryderlab/compass:1.0 ...` (see `Dockerfile`).

> `compPASS_env.yaml` (versions ≤ 0.0.5) was an exported Linux environment and cannot be solved on macOS.
> Use `environment.yml`.

## Quick start (about 5 minutes)

```bash
bash tests/run_test.sh          # runs compPASS on a chr19 subset of L3.6pl DMSO vs enitociclib Pol II ChIP-seq
```

## Inputs

Put each sample in its own folder under `input/` (or set `COMPASS_DATASOURCE`):

```
input/SAMPLE_NAME/SAMPLE_NAME.bam
input/SAMPLE_NAME/SAMPLE_NAME.bam.bai
input/SAMPLE_NAME/SAMPLE_NAME.flagstat.txt          # samtools flagstat output (used for RPM)
input/SAMPLE_NAME/SpikeIn/spike_map_summary         # optional; only for -m F (spike-in normalization)
```

`spike_map_summary` has one header line and one data line: `total_reads  human_reads  orthogonal_reads`.

## Running

Two conditions, one library each:

```bash
bash scripts/run_compPASS_pipeline.sh -A DMSO_sample -B treated_sample -n DMSO,treated -o my_run
```

| Option | Meaning | Default |
|---|---|---|
| `-A`, `-B` | control and treated sample folder names | required |
| `-n` | display names `control,treated` | `sample_a,sample_b` |
| `-m` | `T` = RPM normalization; `F` = spike-in (reference-adjusted RPM) | `T` |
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
and a `stat_supported` flag.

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
- Replicate mode: `*_replicate_statistics.tsv` (DESeq2 log2FC and padj for each window, ratio and total; `stat_supported`).

## Citation

Asante Y, Gryder BE. Rare RNA Polymerase II occupancy-shift patterns mark the cancer-driving genes most affected by
epigenetic perturbation. (2026). Code archived at Zenodo, DOI: [to be assigned].

## Changes in v1.0

See `CHANGELOG.md`.
