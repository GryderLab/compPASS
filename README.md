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

bigWig input (`-i bigwig`), for coverage tracks (for nascent RNA, use `-a nascent`, below):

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

### Nascent RNA mode (v2.0, window options in v3.0; `-a nascent`)

compPASS can read strand-specific nascent RNA data (ChRO-seq, PRO-seq, GRO-seq, TT-seq) directly from the forward
(plus) and reverse (minus) bigWigs that nascent-RNA pipelines write, for example the proseq2.0 / ChRO-seq pipeline:

```
ChRO_seq/hg38/DATA/SAMPLE/SAMPLE_dedup_QC_end_plus.bw    # 3'-end counts, plus-strand RNA
ChRO_seq/hg38/DATA/SAMPLE/SAMPLE_dedup_QC_end_minus.bw   # minus-strand RNA (negative values are fine)
```

```bash
# sample folders (one forward and one reverse bigWig in each; *_plus/*_minus, *_pl/*_mn, *_fwd/*_rev, .F/.R ... are recognized)
bash scripts/run_compPASS_pipeline.sh -a nascent -d /path/to/ChRO_seq/hg38/DATA \
     -A L36PL_Ctrl_rep1_PRO_GSE271735 -B L36PL_CDK9i_rep1_PRO_GSE271735 -n Ctrl,CDK9i -o L36pl_PROseq_CDK9i
# or the files themselves
bash scripts/run_compPASS_pipeline.sh -a nascent -A ctrl_plus.bw,ctrl_minus.bw -B case_plus.bw,case_minus.bw -n Ctrl,Case
```

- The TSS, gene-body and post-TES windows use sense-strand signal. The upstream window uses sense + divergent
  antisense signal (`NASCENT_UPSTREAM=both`, all Pol II upstream of the TSS, as in Pol II ChIP); `sense` or
  `antisense` are alternatives.
- Strand orientation is checked: the forward file must hold plus-strand RNA, i.e. most gene-body signal must be on the
  gene's strand. With `NASCENT_STRAND=auto` (default) the files are swapped if the sense fraction is below 0.5 (for
  example read-strand PRO-seq tracks that were not reverse-complemented). The sense fraction and the decision are
  written to `*_nascent_qc.tsv`.
- Normalization: reads per million, from the exact total of each pair of 3'-end count tracks, leaving out chrM
  (`NASCENT_EXCLUDE_CHROMS`). Tracks that are already scaled (e.g. spike-in): `NASCENT_NORM=none`. `-m M`
  (median-centering) works as for ChIP.
- Raw count tracks are preferred over `*rpm*` tracks when a folder holds both.
- Nascent RNA has a different dynamic range from Pol II ChIP-seq; the default thresholds are ChIP-derived.
  Recalibrate from replicate tracks before comparing class sizes with ChIP-based runs.

#### Nascent windows (v3.0)

Pol II ChIP-seq blurs the promoter-proximal peak over ~300–800 bp; nascent RNA resolves the pause peak itself
(half-maximum width 25–60 bp, at +50 to +70 bp from the annotated TSS). v3.0 tested whether nascent RNA should use
different windows (L3.6pl ± CDK9i PRO-seq, triplicates). It should not need to: windows of a few hundred bp are limited
by read counts, not by resolution, and a narrower TSSR loses reads and reproducibility.

| TSSR, from the annotated TSS | Pol II-bound detection AUROC | ChIP-seq Pausing AUROC | Replicate ρ (pausing-ratio change) |
|---|---|---|---|
| −30..+300 (default; as ChIP) | 0.985 | 0.819 | 0.675 |
| 0..+200 | 0.982 | 0.811 | 0.642 |

(L3.6pl; rRNA genes removed.) The default nascent windows are therefore the ChIP windows on the annotated TSS
(upstream −800..−30 on both strands, TSSR −30..+300, gene body +300..TES, post-TES TES..+4 kb), so nascent and
ChIP-seq calls compare window for window. Other windows:

- `COMPASS_NASCENT_WINDOWS="P0,T0,G0"`: upstream P0..T0, TSSR T0..G0, gene body G0..TES from the annotated TSS, e.g.
  `"-800,0,200"` for a TSSR of 0..+200.
- `COMPASS_NASCENT_ANCHOR=peak`: windows on each gene's observed pause peak (strongest sense signal within ±300 bp of
  the annotated TSS, 25-bp moving sum, both samples summed; default −920..−150, −150..+260, +260..TES; anchors written to
  `*_nascent_anchors.tsv`). In L3.6pl, calls agree with the annotated-TSS windows for 94% of genes; they differ mainly
  for genes whose transcription starts away from the annotated TSS.

#### Genes removed by name (v3.0)

`EXCLUDE_GENES` (regular expression on the gene symbol) removes genes before anything is computed. The default removes
ribosomal RNA genes (`RNA45SN*`, `RNA28SN*`, `RNA18SN*`, `RNA5-8SN*`, `RNA5S*`; 8 rDNA genes on chr21 in the hg38
reference), which Pol I transcribes. `COMPASS_EXCLUDE_GENES=none` keeps every gene, as v1.0 and v2.0 did (all 8 were
class None in the published runs).

#### Pooling replicates

`scripts/pool_bigwigs.py` sums replicate tracks base by base (one strand at a time), so pooled replicates can be run as
one deeper sample:

```bash
python3 scripts/pool_bigwigs.py --out pooled/Ctrl/Ctrl_plus.bw  rep1/rep1_plus.bw  rep2/rep2_plus.bw  rep3/rep3_plus.bw
python3 scripts/pool_bigwigs.py --out pooled/Ctrl/Ctrl_minus.bw rep1/rep1_minus.bw rep2/rep2_minus.bw rep3/rep3_minus.bw
```

### Overlapping and complex gene loci (v2.0; `-x`)

Every run now reports, for each gene, whether its four windows overlap other annotated genes, and the local gene
density (`references/gene_2K_coord_hg38_loci.tsv`, made by `scripts/annotate_gene_loci.py`; other genes come from the
all-length RefSeq reference `references/gene_coord_hg38.tsv`, ignoring miRNA/snoRNA/scaRNA genes and genes < 200 bp):

| Column | Meaning |
|---|---|
| `ov_<promoter/tssr/genebody/tesr>_<sense/antisense>` | number of other genes overlapping that window on the same / opposite strand |
| `overlap_sense`, `overlap_antisense`, `overlap_any` | any window overlaps another gene on the same strand / opposite strand / either |
| `locus_class` | `isolated`, `antisense_only` or `sense_overlap` |
| `bidirectional_promoter` (+ `bidirectional_partner`) | an opposite-strand gene starts within 1 kb upstream (head-to-head pair) |
| `tss_in_sense_gene`, `tss_in_antisense_gene` | the TSS lies inside another gene (nested / intragenic TSS) |
| `tandem_downstream`, `convergent_downstream` | a same-strand / opposite-strand gene overlaps the post-TES window |
| `tss_density_100kb`, `tss_density_1Mb` | other gene TSSs within ±50 kb / ±500 kb (local gene density) |
| `dist_upstream_gene`, `dist_downstream_gene` | distance from the upstream / post-TES window to the nearest other gene (0 = overlapping) |
| `overlapping_genes` | names of the overlapping genes |
| `mane_tss_match`, `mane_tes_match`, `annotation_mismatch` | TSS (±300 bp) / TES (±1 kb) agree with the MANE Select v1.5 transcript; `annotation_mismatch` = Y unless both agree (genes without well-supported ends) |

In the hg38 reference, 44% of genes are isolated, 38% overlap another gene only on the opposite strand (mostly
antisense lncRNAs, bidirectional partners and convergent neighbours) and 17% overlap another gene on the same strand.
The compact flags are added to `*_pol2_ratio_tb.tsv`, all flags to `full_table_*`, and `*_class_by_locus.tsv` gives the
locus composition of each class and the odds ratio for overlapping loci versus unshifted genes.

`-x` removes genes before anything else is computed (global shift, low-Pol II filter, classification, enrichment
universe), as if they were not in the reference: `-x any` (isolated genes only), `-x sense` (natural for stranded
nascent data), `-x antisense`, or any comma-separated flag columns (e.g. `-x bidirectional_promoter,tss_in_sense_gene`).
The most conservative universe, isolated genes whose TSS and TES match MANE Select, is `-x overlap_any,annotation_mismatch`.
The excluded genes are listed in `*_comp_pol2_excluded_genes.txt`. Custom gene references get a locus table built
automatically (`GENE_ANNOTATION` sets the other-gene annotation; BED6 and GTF are accepted).

#### Is the overlapping gene transcribed? (v3.0)

An overlapping gene can only add Pol II to another gene's windows if it is transcribed. Pol II ChIP-seq is unstranded, so
Pol II of a transcribed antisense partner is counted in the gene's windows; an annotated but silent partner adds
nothing. v3.0 asks, for every overlap, whether the partner is transcribed (`scripts/overlap_activity.py`):

- Nascent mode does this automatically from its own bigWigs: each partner's gene-body density on its own strand
  (antisense partners: whole body; same-strand partners: the part outside the gene and its post-TES window, otherwise
  counted as transcribed). A partner is transcribed above the density where a gene is equally likely to belong to the
  transcribed or the untranscribed mode of a two-component mixture fitted to all genes (about 0.08 reads per million
  per kb for L3.6pl PRO-seq); `ACTIVITY_MIN_DENSITY` sets a value.
- ChIP-seq runs use nascent RNA of the same cells (`COMPASS_ACTIVITY_NASCENT="PLUS.bw,MINUS.bw ..."`) or an expression
  table (`COMPASS_EXPRESSION_TABLE`, gene symbol + values, e.g. RNA-seq TPM; `MIN_EXPRESSION`, default 1). Genes missing
  from an expression table count as transcribed.

New columns: `active_overlap_sense`, `active_overlap_antisense`, `active_overlap_any`, `active_ov_<window>_<strand>`,
`active_locus_class` (`isolated`, `inactive_overlap`, `active_antisense_only`, `active_sense_overlap`),
`active_overlapping_genes` / `inactive_overlapping_genes`, `partner_activity_undetermined`, and with nascent RNA
`nascent_genebody_density`, `nascent_transcribed`, `nascent_antisense_frac_<tssr|genebody|tesr>` (the opposite-strand
share of signal in the gene's own windows) and `high_antisense_signal` (TSSR or gene-body share ≥ `MAX_ANTISENSE_SHARE`,
default 0.5). `-x active_any`, `-x active_sense` and `-x active_antisense` remove only genes whose partner is
transcribed; `-x antisense_signal` removes genes with high opposite-strand signal, annotated partner or not. Per-partner
values are in `*_overlap_partner_activity.tsv`.

In L3.6pl ± CDK9i, genes whose overlapping partners are silent behaved like isolated genes when Pol II ChIP-seq calls
were checked against strand-specific PRO-seq, whereas agreement fell with the opposite-strand share of signal in the
gene's windows (noise-corrected correlation 0.87 below 10%, 0.61 at 50% or more), independently of Pol II level,
expression, length and gene density. With nascent RNA of the same
cells, `-x antisense_signal` is therefore the most targeted exclusion; `-x active_any` keeps 23–28% more genes than
`-x any` on the published comparisons.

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
| `-a` | assay: `chip` or `nascent` (forward/reverse nascent RNA bigWigs) | `chip` |
| `-x` | exclude genes at overlapping loci: `none`, `any`, `sense`, `antisense`, or flag columns | `none` |
| `-d` | folder holding the sample folders (overrides `DATASOURCE`) | `input/` |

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
- v2.0: locus flags in the ratio tables, `*_class_by_locus.tsv`, `*_comp_pol2_excluded_genes.txt` (with `-x`),
  `*_nascent_qc.tsv` (nascent mode: totals, gene-body sense fraction, strand decision) or `*_bigwig_qc.tsv`.
- v3.0: `*_nascent_anchors.tsv` (pause-peak anchor of every gene, with `COMPASS_NASCENT_ANCHOR=peak`), `*_gene_loci_activity.tsv` (locus flags with partner
  activity) and `*_overlap_partner_activity.tsv`.
- Replicate mode: `*_replicate_statistics.tsv` (DESeq2 log2FC and padj for each window, ratio and total; `stat_supported`);
  `replicate_runs_summary.tsv` (per-pair and null runs: % shifted, class composition); `replicate_class_concordance.tsv`
  (per class: genes called in each pair, mean Jaccard, null-to-matched ratio as a false-discovery estimate); `replicate_gene_support.tsv` (per gene: class in each pair and
  number of pairs agreeing with the pooled class).

## Citation

Asante Y, Gryder BE. Rare RNA Polymerase II occupancy-shift patterns mark the cancer-driving genes most affected by
epigenetic perturbation. (2026). Code archived at Zenodo, DOI: [to be assigned].

## Changes

See `CHANGELOG.md` (v3.0, v2.0, v1.0) and `docs/differences_compPASS_v0.0.5_vs_v1.0.md`.
