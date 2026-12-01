#!/bin/bash
# compPASS configuration (v2.0). Values here are defaults; most can be overridden on the command line.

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

# v2.0 assay (-a): chip = Pol II ChIP-seq / HiChIP / CUT&RUN (BAM or bigWig); nascent = strand-specific nascent RNA
# (ChRO-seq, PRO-seq, GRO-seq, TT-seq) from forward (plus) and reverse (minus) bigWigs
ASSAY="${COMPASS_ASSAY:-chip}"

# nascent RNA mode (-a nascent). -A/-B name a sample folder (in DATASOURCE, or a path) that holds one forward and one
# reverse bigWig, found with these patterns (raw-count tracks are preferred over *rpm* tracks), or give the two files
# directly as -A ctrl_plus.bw,ctrl_minus.bw. The proseq2.0 / ChRO-seq pipeline writes SAMPLE_dedup_QC_end_plus.bw / _minus.bw.
NASCENT_PLUS_PATTERNS="*_plus.bw *.plus.bw *_pl.bw *.pl.bw *_fwd.bw *.fwd.bw *_forward.bw *.forward.bw *_pos.bw *.pos.bw *.F.bw *_F.bw"
NASCENT_MINUS_PATTERNS="*_minus.bw *.minus.bw *_mn.bw *.mn.bw *_rev.bw *.rev.bw *_reverse.bw *.reverse.bw *_neg.bw *.neg.bw *.R.bw *_R.bw"
NASCENT_UPSTREAM="both"        # upstream window: both = sense + divergent antisense (all Pol II upstream, as in ChIP) | sense | antisense
NASCENT_STRAND="auto"          # auto = swap forward/reverse if the gene-body sense fraction is < 0.5 | same | swap
NASCENT_EXCLUDE_CHROMS="chrM"  # left out of the normalization total (mitochondrial transcription varies between conditions)
NASCENT_NORM="total"           # total = reads per million (3'-end count tracks) | none = tracks already scaled (e.g. spike-in)
NASCENT_DIVIDE=1               # with NASCENT_NORM=none, divide window sums by this

# v2.0 overlapping / complex gene loci (-x). Locus flags (annotate_gene_loci.py) are added to every output table.
# Other genes are taken from GENE_ANNOTATION (all-length RefSeq; a BED6 or GTF also works).
GENE_ANNOTATION=$LOCATION"references/gene_coord_hg38.tsv"
MANE_SUMMARY=$LOCATION"references/MANE.GRCh38.v1.5.summary.txt.gz"   # adds TSS/TES annotation-support flags (empty = skip)
OVERLAP_EXCLUDE="${COMPASS_OVERLAP_EXCLUDE:-none}"   # none (flag only) | any | sense | antisense | comma-separated flag columns

# exclude chromosome Y (T/F)
EXCLUDE_CHR_Y=T

# threads for bigWig / matrix / profile plots
THREADCOUNT=4

# profile plot variables
leftgenebp="3000"
genebodybp="5000"
rightgenebp="4000"
