#!/bin/bash
# compPASS configuration (v1.0). Values here are defaults; most can be overridden on the command line.

# Installation folder: resolved from the location of this file (no hard-coded paths)
LOCATION="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/"

# reference paths
DATASOURCE="${COMPASS_DATASOURCE:-${LOCATION}input}"   # folder that contains one sub-folder per sample
SCRIPTSOURCE=$LOCATION"scripts/"
REFSOURCE=$LOCATION"references/"
OUTPUTDIR="${COMPASS_OUTPUTDIR:-${LOCATION}output}"
GENEREF=$LOCATION"references/gene_2K_coord_hg38.tsv"
GCT=$LOCATION"references/gene_categories_binary.txt"   # binary gene categories used for enrichment
GENESET_DIR=$LOCATION"references/genesets_for_enrichment_table/"

# conda: leave empty if the compPASS environment is already active
CONDAENV="${COMPASS_CONDA_ENV:-}"

# regions of interest for Pol2 pileup (bp relative to TSS / TES)
pro_start=-800
pro_end=-30
tssr_start=-30
tssr_end=300
gene_start=300
gene_end=0
tesr_start=0
tesr_end=4000

# classification thresholds (Table S1; approx. 90th percentile of replicate variability, Fig. S2)
PROMOTER_L2FC_CUTOFF=0.799
TSSR_L2FC_CUTOFF=0.799
GENEBODY_L2FC_CUTOFF=0.399
RATIO_L2FC_CUTOFF=0.999
RATIO_THRESHOLD=1.999
TOTAL_L2FC_CUTOFF=1
LOW_POL2_QUANTILE=0.3          # genes below this quantile of mean upstream or TSS RPM are not considered
LOSS_RATIO_RULE="control_below" # absolute-ratio rule for loss-type classes: control_below | control_above | none

# bigWig input (-i bigwig)
BW_UPSTREAM="sense"   # strand-specific input: upstream window uses sense strand (sense) or sense + antisense/divergent (both)
BW_NORM="total"       # total: window signal / total bigWig signal x 1e6; none: use values as they are (e.g. spike-in scaled)
BW_DIVIDE=1           # with BW_NORM=none, divide window sums by this (e.g. fragment length for coverage tracks)

# exclude chromosome Y (T/F)
EXCLUDE_CHR_Y=T

# threads for bigWig / matrix / profile plots
THREADCOUNT=4

# profile plot variables
leftgenebp="3000"
genebodybp="5000"
rightgenebp="4000"
