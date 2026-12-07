#!/bin/bash
# compPASS configuration (v3.0). Values here are defaults; most can be overridden on the command line.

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
# v3.0 nascent windows. tss (default): windows on the annotated TSS. With NASCENT_WINDOWS empty they are the ChIP windows
# above (upstream -800..-30, TSSR -30..+300, gene body +300..TES), which scored best in the v3.0 evaluation (higher replicate
# agreement than a sharper TSSR 0..+200 at the same ChIP-seq agreement); NASCENT_WINDOWS="P0,T0,G0" sets other windows from
# the annotated TSS, e.g. "-800,0,200" for upstream -800..0, TSSR 0..+200, gene body +200..TES.
# peak: windows placed on each gene's observed pause peak (strongest sense signal within NASCENT_ANCHOR_SEARCH bp of the
# annotated TSS); NASCENT_WINDOWS empty means "-920,-150,260" there. See README, Nascent windows.
NASCENT_ANCHOR="${COMPASS_NASCENT_ANCHOR:-tss}"
NASCENT_WINDOWS="${COMPASS_NASCENT_WINDOWS:-}"
NASCENT_ANCHOR_SEARCH=300

# v2.0 overlapping / complex gene loci (-x). Locus flags (annotate_gene_loci.py) are added to every output table.
# Other genes are taken from GENE_ANNOTATION (all-length RefSeq; a BED6 or GTF also works).
GENE_ANNOTATION=$LOCATION"references/gene_coord_hg38.tsv"
MANE_SUMMARY=$LOCATION"references/MANE.GRCh38.v1.5.summary.txt.gz"   # adds TSS/TES annotation-support flags (empty = skip)
# v3.0: genes removed by name before anything is computed (regular expression on the gene symbol); default: ribosomal RNA
# genes (RNA45SN*, RNA28SN*, RNA18SN*, RNA5-8SN*, RNA5S*), which Pol I / Pol III transcribe. "none" keeps all (v1.0/v2.0).
EXCLUDE_GENES="${COMPASS_EXCLUDE_GENES:-^(RNA45SN|RNA28SN|RNA18SN|RNA5-8SN|RNA5S)[0-9]+\$}"
OVERLAP_EXCLUDE="${COMPASS_OVERLAP_EXCLUDE:-none}"   # none (flag only) | any | sense | antisense | active_any | active_sense |
                                                     # active_antisense | antisense_signal | comma-separated flag columns
# v3.0 transcription-aware overlap flags (overlap_activity.py): an overlapping gene only matters if it is transcribed.
# auto: nascent runs measure each overlapping partner on its own strand in their own bigWigs; ChIP-seq runs use
# ACTIVITY_NASCENT (nascent RNA of the same cells) or else EXPRESSION_TABLE if one is given; otherwise no activity flags.
OVERLAP_ACTIVITY="${COMPASS_OVERLAP_ACTIVITY:-auto}"        # auto | none
ACTIVITY_NASCENT="${COMPASS_ACTIVITY_NASCENT:-}"            # "PLUS.bw,MINUS.bw [PLUS.bw,MINUS.bw ...]" for ChIP-seq runs
EXPRESSION_TABLE="${COMPASS_EXPRESSION_TABLE:-}"            # gene symbol in column 1 + numeric columns (e.g. RNA-seq TPM)
MIN_EXPRESSION="${COMPASS_MIN_EXPRESSION:-1}"               # active if expression >= this (max over numeric columns)
ACTIVITY_MIN_DENSITY="${COMPASS_ACTIVITY_MIN_DENSITY:-auto}" # nascent: auto (mixture fit) | background | RPM per kb
MAX_ANTISENSE_SHARE="${COMPASS_MAX_ANTISENSE_SHARE:-0.5}"   # nascent: high_antisense_signal if the TSSR or gene body has
                                                            # >= this share of opposite-strand signal (-x antisense_signal)

# exclude chromosome Y (T/F)
EXCLUDE_CHR_Y=T

# threads for bigWig / matrix / profile plots
THREADCOUNT=4

# profile plot variables
leftgenebp="3000"
genebodybp="5000"
rightgenebp="4000"
