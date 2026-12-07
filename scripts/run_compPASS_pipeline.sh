#!/bin/bash
#SBATCH -p batch
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH --time=06:00:00

# Main script for evaluating profile of chromatin reads from Pol2 ChIP/HiChIP data
# Yaw Asante | yxa181@case.edu | August 2025 | Gryder Lab, CWRU


# STEP 0: Reads in configuration file, includes path to BAM files and conda environments
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/compass_config_file.sh"


# STEP 1: Handles user inputs
function usage {
    echo -e "usage: "
    echo -e "  run_compPASS_pipeline.sh \\"
    echo -e "    -A sample_a_input  \\" # the control BAM file (prefix)
    echo -e "    -B sample_b_input  \\" # the perturbed BAM file (prefix)
    echo -e "   [ -g GENE_REF     ]  \\" #
    echo -e "   [ -n sample_names ]  \\" # sampleA_name,sampleB_name (comma separated)
    echo -e "   [ -m normalization ] \\" # T = RPM (default), F = spike-in RRPM, M = RPM + median-centering
    echo -e "   [ -i input_type   ]  \\" # bam (default) or bigwig
    echo -e "   [ -a assay        ]  \\" # chip (default) or nascent (forward/reverse nascent RNA bigWigs)
    echo -e "   [ -x exclude_overlaps ] \\" # none (default) | any | sense | antisense | flag list
    echo -e "   [ -d data_folder  ]  \\" # folder holding one sub-folder per sample (overrides DATASOURCE)
    echo -e "   [ -r resegment    ]  \\" # TRUE or FALSE (uses updated compass_config_file.sh to make new segments)
    echo -e "   [ -o output_dir   ]  \\" # default: creates a folder named "results"
    echo -e "   [ -p profiles     ]  \\" # T or F, draw metagene profile plots with deeptools (default T)
    echo -e "   [ -v version      ]  \\" #
    echo -e "   [ -h]"
    echo -e "Use option -h|--help for more information"
    exit;
}

# tip 1: to use direct paths to input, set DATASOURCE="" in compass_config_file.sh
# tip 2: to use direct paths to output, set OUTPUTDIR="" in compass_config_file.sh
# tip 3: CAPITAL options are required, lowercase options are optional

function help {
    echo "Starting from RNA Pol2 reads (bam) for control and case samples, calculate and visualize Pol2 defect modes"
    echo "---------------"
    echo "OPTIONS"
    echo
    echo "   -A|--sample_a       : Prefix of sample A bam file in your designated input folder. Used to name bigwig"
    echo "   -B|--sample_b       : Prefix of sample B bam file in your designated input folder. Used to name bigwig"
    echo " [ -g|--gene_ref      ] : BED file of gene chr, start, end and strand information. Defaults to hg38 RefSeq intervals for genes of length > 2kb."
    echo " [ -n|--sample_names  ] : Names of samples A and B to be used in plots (format: name_a,name_b) Defaults to control,case."
    echo " [ -m|--not_use_spike ] : T (default) = RPM normalization; F = spike-in (RRPM) normalization using SAMPLE/SpikeIn/spike_map_summary;"
    echo "                          M = RPM followed by median-centering (assumes no global change in gene-proximal Pol II)."
    echo "                          The global median shift (case vs control) is reported in every mode."
    echo " [ -i|--input_type    ] : bam (default) or bigwig. bigwig: SAMPLE/SAMPLE.bw (unstranded) or SAMPLE/SAMPLE.plus.bw +"
    echo "                          SAMPLE/SAMPLE.minus.bw (strand-specific nascent RNA). See BW_UPSTREAM / BW_NORM in compass_config_file.sh."
    echo " [ -p|--profiles      ] : T (default) or F. Draw metagene profile plots (requires deepTools)."
    echo " [ -a|--assay         ] : chip (default) or nascent. nascent: strand-specific nascent RNA (ChRO-seq, PRO-seq, GRO-seq,"
    echo "                          TT-seq) from forward/plus and reverse/minus bigWigs. -A/-B are sample folders holding the two"
    echo "                          bigWigs (e.g. proseq2.0 SAMPLE_dedup_QC_end_plus.bw / _minus.bw), or PLUS.bw,MINUS.bw paths."
    echo "                          TSS, gene-body and post-TES windows use the sense strand; the upstream window uses sense +"
    echo "                          divergent signal (NASCENT_UPSTREAM). Strand orientation is checked automatically (NASCENT_STRAND)."
    echo " [ -x|--exclude_overlaps ] : none (default: flag only), any, sense, antisense, or comma-separated flag columns of the"
    echo "                          locus table (e.g. bidirectional_promoter,tss_in_sense_gene). Removes genes at overlapping loci"
    echo "                          before normalization diagnostics, filtering and classification. Locus flags are always reported."
    echo "                          v3.0: active_any, active_sense, active_antisense remove only genes whose overlapping partner is"
    echo "                          transcribed (nascent mode: measured on the partner's strand; ChIP: ACTIVITY_NASCENT or EXPRESSION_TABLE)."
    echo "                          antisense_signal removes genes whose TSSR or gene body carries >= MAX_ANTISENSE_SHARE opposite-strand"
    echo "                          nascent signal (nascent mode, or ChIP runs with ACTIVITY_NASCENT)."
    echo " [ -d|--data_folder   ] : folder with one sub-folder per sample (overrides DATASOURCE / COMPASS_DATASOURCE)."
    echo " [ -r|--resegment     ] : Set to T to resegment gene reference into regions of interest. Defaults to F."
    echo " [ -o|--output_dir    ] : Specify the name of the folder where results go in your designated output folder. Defaults to results."
    echo " [ -v|--version       ] : Displays the version."
    echo " [ -h|--help          ] : Help message."
    exit;
}

function version {
    echo "version 3.0.0"
    exit;
}


# Transforms long options to short ones
for arg in "$@"; do
  shift
  case "$arg" in
      "--sample_a")      set -- "$@" "-A" ;;
      "--sample_b")      set -- "$@" "-B" ;;
      "--gene_ref")      set -- "$@" "-g" ;;
      "--sample_names")  set -- "$@" "-n" ;;
      "--not_use_spike") set -- "$@" "-m" ;;
      "--resegment")     set -- "$@" "-r" ;;
      "--output_dir")    set -- "$@" "-o" ;;
      "--profiles")      set -- "$@" "-p" ;;
      "--input_type")    set -- "$@" "-i" ;;
      "--assay")         set -- "$@" "-a" ;;
      "--exclude_overlaps") set -- "$@" "-x" ;;
      "--data_folder")   set -- "$@" "-d" ;;
      "--version")       set -- "$@" "-v" ;;
      "--help")          set -- "$@" "-h" ;;
       *)                set -- "$@" "$arg"
  esac
done

if [ $# -lt 1 ];then
    usage
    exit 1;
fi

g=$GENEREF
n="sample_a,sample_b"
r="F"
m="T"
o="results"
p="T"
i="bam"
a="$ASSAY"
x="$OVERLAP_EXCLUDE"


while getopts ":A:B:g:n:m:r:o:p:i:a:x:d:vh" OPT
do
    case $OPT in
  A) A=$OPTARG;;
  B) B=$OPTARG;;
  g) g=$OPTARG;;
  n) n=$OPTARG;;
  m) m=$OPTARG;;
  r) r=$OPTARG;;
  o) o=$OPTARG;;
  p) p=$OPTARG;;
  i) i=$OPTARG;;
  a) a=$OPTARG;;
  x) x=$OPTARG;;
  d) DATASOURCE=$OPTARG;;
  v) version  ;;
  h) help     ;;
  \?)
      echo "Invalid option: -$OPTARG" >&2
      usage
      exit 1
      ;;
  :)
      echo "Option -$OPTARG requires an argument." >&2
      usage
      exit 1
      ;;
    esac
done


m=$(echo "$m" | tr '[:lower:]' '[:upper:]')
if [[ $m == "TRUE" ]];then
    m="T";
fi

if [[ $m == "FALSE" ]];then
    m="F";
fi

if [[ $m == "MEDIAN" ]];then
    m="M";
fi

if [[ $m != "T" && $m != "F" && $m != "M" ]];then
    echo "Normalization variable not recognized, using RPM";
    m="T";   # v1.0 fix: previously fell back to spike-in (F) despite the message
fi
case $m in T) NORM_MODE="RPM";; F) NORM_MODE="SPIKEIN";; M) NORM_MODE="MEDIAN";; esac
export NORM_MODE

input_type=$(echo "$i" | tr '[:upper:]' '[:lower:]')
if [[ $input_type != "bam" && $input_type != "bigwig" ]]; then
    echo "Input type must be bam or bigwig. Exiting."; exit 1
fi

# v2.0: assay (-a chip | nascent)
assay=$(echo "$a" | tr '[:upper:]' '[:lower:]')
case $assay in
    chip|chipseq|chip-seq|hichip|pol2) assay="chip";;
    nascent|nascent_rna|chro|chro-seq|chroseq|pro|pro-seq|proseq|gro|gro-seq|ttseq|tt-seq) assay="nascent";;
    *) echo "Assay (-a) must be chip or nascent. Exiting."; exit 1;;
esac
[[ $assay == "nascent" ]] && input_type="bigwig"   # nascent mode always reads forward/reverse bigWigs
ASSAY=$assay; export ASSAY

# v2.0: overlapping-locus exclusion (-x)
OVERLAP_EXCLUDE="$x"; [[ -z "$OVERLAP_EXCLUDE" ]] && OVERLAP_EXCLUDE="none"
export OVERLAP_EXCLUDE

n1=$(echo "${n}" | cut -d "," -f 1)
n2=$(echo "${n}" | cut -d "," -f 2)
remake_segments="$r"
outdir="$o"
# bigWig input: SAMPLE/SAMPLE.bw (unstranded) or SAMPLE/SAMPLE.plus.bw + SAMPLE/SAMPLE.minus.bw (stranded)
function find_bigwig {
    local d="$DATASOURCE/$1/$1"
    if [[ -f "$d.plus.bw" && -f "$d.minus.bw" ]]; then echo "$(realpath "$d.plus.bw"),$(realpath "$d.minus.bw")";
    elif [[ -f "$d.bw" ]]; then realpath "$d.bw";
    elif [[ -f "$d.bigwig" ]]; then realpath "$d.bigwig";
    fi
}

# v2.0 nascent mode: one forward and one reverse bigWig per sample
#   -A FOLDER (a sample folder in DATASOURCE, or a path to a folder): found with NASCENT_PLUS/MINUS_PATTERNS
#   -A PLUS.bw,MINUS.bw: the two files (paths, or relative to DATASOURCE)
function pick_one {   # pick_one DIR PATTERN... -> one matching file; raw tracks preferred over *rpm* tracks
    local d="$1"; shift
    local hits=() raw=() f pat
    for pat in "$@"; do for f in "$d"/$pat; do [[ -f "$f" ]] && hits+=("$f"); done; done
    [[ ${#hits[@]} -eq 0 ]] && return
    mapfile -t hits < <(printf '%s\n' "${hits[@]}" | sort -u)
    for f in "${hits[@]}"; do [[ "$(basename "$f" | tr '[:upper:]' '[:lower:]')" != *rpm* ]] && raw+=("$f"); done
    [[ ${#raw[@]} -gt 0 ]] && hits=("${raw[@]}")
    if [[ ${#hits[@]} -gt 1 ]]; then
        echo "AMBIGUOUS:$(printf '%s;' "${hits[@]}")"; return
    fi
    realpath "${hits[0]}"
}
function find_stranded_pair {
    local spec="$1" pl mn d
    if [[ "$spec" == *,* ]]; then
        pl="${spec%%,*}"; mn="${spec#*,}"
        [[ -f "$pl" ]] || pl="$DATASOURCE/$pl"; [[ -f "$mn" ]] || mn="$DATASOURCE/$mn"
        [[ -f "$pl" && -f "$mn" ]] && echo "$(realpath "$pl"),$(realpath "$mn")"
        return
    fi
    if [[ -d "$spec" ]]; then d="$spec"; else d="$DATASOURCE/$spec"; fi
    [[ -d "$d" ]] || return
    pl=$(pick_one "$d" $NASCENT_PLUS_PATTERNS); mn=$(pick_one "$d" $NASCENT_MINUS_PATTERNS)
    if [[ "$pl" == AMBIGUOUS:* || "$mn" == AMBIGUOUS:* ]]; then
        echo "ERROR: more than one forward or reverse bigWig in $d (${pl#AMBIGUOUS:} ${mn#AMBIGUOUS:}); give -A PLUS.bw,MINUS.bw" >&2
        return
    fi
    [[ -n "$pl" && -n "$mn" ]] && echo "$pl,$mn"
}

if [[ $assay == "nascent" ]]; then
    src_bw1=$(find_stranded_pair "$A"); src_bw2=$(find_stranded_pair "$B")
    if [[ -z "$src_bw1" || -z "$src_bw2" ]]; then
        echo "Nascent RNA bigWigs not found for ${A} and/or ${B} (DATASOURCE=$DATASOURCE). Expected a sample folder with one"
        echo "forward (e.g. *_plus.bw) and one reverse (*_minus.bw) bigWig, or -A PLUS.bw,MINUS.bw. Exiting."; exit 1
    fi
    echo " - Nascent RNA input (${n1}): ${src_bw1/,/ + }"
    echo " - Nascent RNA input (${n2}): ${src_bw2/,/ + }"
    if [[ $m == "F" ]]; then
        echo "Spike-in mode (-m F) is not available for bigWig input; supply spike-in-scaled bigWigs with NASCENT_NORM=none. Exiting."; exit 1
    fi
    p="F"   # metagene profiles are drawn from BAM files
elif [[ $input_type == "bigwig" ]]; then
    src_bw1=$(find_bigwig "$A"); src_bw2=$(find_bigwig "$B")
    if [[ -z "$src_bw1" || -z "$src_bw2" ]]; then
        echo "bigWig input not found (expected SAMPLE/SAMPLE.bw or SAMPLE/SAMPLE.plus.bw + .minus.bw). Exiting."; exit 1
    fi
    if [[ $m == "F" ]]; then
        echo "Spike-in mode (-m F) is not available for bigWig input; supply spike-in-scaled bigWigs with BW_NORM=none. Exiting."; exit 1
    fi
    p="F"   # metagene profiles are drawn from BAM files
else
src_bam1=$(realpath "$DATASOURCE/$A/$A.bam")
src_bam2=$(realpath "$DATASOURCE/$B/$B.bam")

if [[ ! -f "${src_bam1}" ]]; then
    echo "sample_a not found. Exiting."
    usage
    exit 1
fi

if [[ ! -f "${src_bam2}" ]]; then
    echo "sample_b not found. Exiting."
    usage
    exit 1
fi
fi

# Activates conda environment
echo ""
echo "Step 1: Check environment"
if [[ -n "${CONDAENV}" ]]; then
    eval "$(conda shell.bash hook)" && conda activate "${CONDAENV}"
fi
for tool in bedtools samtools Rscript python3; do
    command -v $tool >/dev/null 2>&1 || { echo "ERROR: $tool not found. Activate the compPASS environment (conda env create -f environment.yml)."; exit 1; }
done
# used on cluster
#module load SAMtools
#module load BEDTools/2.30.0-GCC-11.2.0
echo " - Env active."

# Makes a new directory in output
if [[ -d $OUTPUTDIR"/"$outdir ]];then
    echo " - Warning, directory $o already exists, content may be overwritten ..."
else
    mkdir -p "$OUTPUTDIR/$outdir"
fi
shortout=$OUTPUTDIR"/"$outdir

# STEP 2: If not present or requested, (re)generates segmented gene BED3+3 from gene reference (GENEREF, BED3+2)
echo ""
echo "Step 2: Check for segmented BED reference"

#SEGMENTED=$(echo "$GENEREF" | sed s/".tsv"/"_segments.bed"/g)
GENEREF="$g"
SEGMENTED_BASENAME=$(basename "$GENEREF" .tsv)_segments.bed
if [[ -f "$REFSOURCE/${SEGMENTED_BASENAME}" && ${remake_segments} != "T" ]]; then
    SEGMENTED="$REFSOURCE/${SEGMENTED_BASENAME}"
    echo " - Segmented BED found."
else
    SEGMENTED="$shortout/${SEGMENTED_BASENAME}"
    bash ${SCRIPTSOURCE}/make_segmented_bed.sh "$GENEREF" "$SEGMENTED" "$SCRIPTSOURCE"
    echo " - Segmented BED made from $GENEREF"
fi
# NOTE: file is created in sorted order; downstream conversions rely on all 4 segments being consecutive

# STEP 3: Uses input to generate Pol2 array for samples A and B
echo ""
echo "Step 3: Make annotated coverage map from segmented gene reference."

coverage_file=${n1}"_vs_"${n2}"_gene_coverage.bed"
# v3.0 nascent windows: on the annotated TSS (default; ChIP windows unless NASCENT_WINDOWS is set) or on the pause peak
nascent_windows="${NASCENT_WINDOWS}"
if [[ $assay == "nascent" ]]; then
    if [[ "$NASCENT_ANCHOR" != "tss" && "$NASCENT_ANCHOR" != "peak" ]]; then echo "ERROR: NASCENT_ANCHOR must be tss or peak. Exiting."; exit 1; fi
    [[ "$NASCENT_ANCHOR" == "peak" && -z "$nascent_windows" ]] && nascent_windows="-920,-150,260"
fi
if [[ $assay == "nascent" ]]; then
    echo " - Summing nascent RNA signal in windows (upstream: ${NASCENT_UPSTREAM}; strand check: ${NASCENT_STRAND};"
    echo "   normalization: ${NASCENT_NORM}, total excludes ${NASCENT_EXCLUDE_CHROMS:-nothing}) ..."
    python3 $SCRIPTSOURCE/bigwig_window_signal.py --segments "$SEGMENTED" --samples "$src_bw1" "$src_bw2" \
        --upstream "${NASCENT_UPSTREAM}" --strand "${NASCENT_STRAND}" --norm "${NASCENT_NORM}" --divide "${NASCENT_DIVIDE}" \
        --exclude-chroms "${NASCENT_EXCLUDE_CHROMS}" --qc "$shortout/${n1}_vs_${n2}_nascent_qc.tsv" \
        --anchor "${NASCENT_ANCHOR}" --nascent-windows="${nascent_windows}" --anchor-search "${NASCENT_ANCHOR_SEARCH}" \
        --seg-offsets="${pro_start},${tssr_start},${tssr_end}" --anchors-out "$shortout/${n1}_vs_${n2}_nascent_anchors.tsv" \
        --out "$shortout/${coverage_file}" || exit 1
    echo " - Coverage BED made from forward/reverse bigWigs (QC: ${n1}_vs_${n2}_nascent_qc.tsv)"
elif [[ $input_type == "bigwig" ]]; then
    echo " - Summing bigWig signal in windows (upstream strand: ${BW_UPSTREAM}; normalization: ${BW_NORM}) ..."
    python3 $SCRIPTSOURCE/bigwig_window_signal.py --segments "$SEGMENTED" --samples "$src_bw1" "$src_bw2" \
        --upstream "${BW_UPSTREAM}" --norm "${BW_NORM}" --divide "${BW_DIVIDE}" --qc "$shortout/${n1}_vs_${n2}_bigwig_qc.tsv" \
        --out "$shortout/${coverage_file}" || exit 1
    echo " - Coverage BED made from bigWigs"
elif [[ ! -s "$shortout/${coverage_file}" ]]; then
        echo " - Reading from input BAMs, please be patient ..."
        bedtools multicov -bams "${src_bam1}" "${src_bam2}" -bed $SEGMENTED > $shortout"/"${coverage_file}
        echo " - Coverage BED made"
else
     # check if full annotated file made
    linesGoal=$(wc -l $SEGMENTED | cut -d " " -f 1)
    linesActual=$(wc -l $shortout"/"${coverage_file} | cut -d " " -f 1)

    if [[ $linesActual != $linesGoal ]]; then
        echo " - Incomplete coverage BED found, remaking ... "
        bedtools multicov -bams ${src_bam1} ${src_bam2} -bed $SEGMENTED > $shortout"/"${coverage_file}
        echo " - Coverage BED made"
        #echo "bedtools multicov -bams ${src_bam1} ${src_bam2} -bed $SEGMENTED > ${coverage_file}"
    else
        echo " - Coverage for ${n1}_${n2} comparison already made. Continuing ..."
    fi
fi


# STEP 4a: Get normalization read counts
echo ""
echo "Step 4a: Get read counts for normalization"

counts1=0
counts2=0

if [[ $input_type == "bigwig" ]]; then
    if [[ $assay == "nascent" ]]; then
        echo "Nascent RNA input: window values are already per-million (NASCENT_NORM=${NASCENT_NORM})."
    else
        echo "bigWig input: window values are already per-million (BW_NORM=${BW_NORM})."
    fi
    counts1=1000000; counts2=1000000
    read_counts_csp="${counts1},${counts2}"
elif [[ $m == "F" ]]; then
    echo "Using RRPM normalization."
    # using spike-in, grab from SpikeIn folder
    spikein1=${DATASOURCE}"/"$A"/SpikeIn/spike_map_summary"
    spikein2=${DATASOURCE}"/"$B"/SpikeIn/spike_map_summary"

    if [ ! -f "${spikein1}" ]; then
        echo "Spike-in values for ${n1} not found. Exiting ..."
        exit
    else
        counts1=$(python3 $SCRIPTSOURCE"/get_spikein_count.py" $spikein1)
    fi

    if [ ! -f "${spikein2}" ]; then
        echo "Spike-in values for ${n2} not found. Exiting ..."
        exit
    else
        counts2=$(python3 $SCRIPTSOURCE"/get_spikein_count.py" $spikein2)
    fi

    read_counts_csp="${counts1},${counts2}"

else
    echo "Using RPM normalization."
    [[ $m == "M" ]] && echo " - followed by median-centering of total gene-proximal Pol II (-m M)"
    # not using spike-in, grab from flagstat.txt
    flagstat1="${DATASOURCE}/$A/$A.flagstat.txt"
    flagstat2="${DATASOURCE}/$B/$B.flagstat.txt"

    if [ ! -f "${flagstat1}" ]; then
        echo "Flagstat/readcounts for ${n1} not found. Exiting ..."
        exit
    else
        counts1=$(python3 $SCRIPTSOURCE"/get_primary_count.py" $flagstat1)
    fi

    if [ ! -f "${flagstat2}" ]; then
        echo "Flagstat/readcounts for ${n2} not found. Exiting ..."
        exit
    else
        counts2=$(python3 $SCRIPTSOURCE"/get_primary_count.py" $flagstat2)
    fi

    read_counts_csp="${counts1},${counts2}"
fi

echo " - Counts for sample a - "${n1}": "${counts1}
echo " - Counts for sample b - "${n2}": "${counts2}

# STEP 4b: Uses pol2 read lists (BED3+4) from samples to generate Log2FC table (Raw data output )
echo ""
echo "Step 4b: Make Pol2 ratio table"

# v2.0: locus flags for overlapping / complex gene loci (shipped for the shipped reference; made otherwise)
LOCI_BASENAME=$(basename "$GENEREF" .tsv)_loci.tsv
PAIRS_BASENAME=$(basename "$GENEREF" .tsv)_loci_pairs.tsv
if [[ "$SEGMENTED" == "$REFSOURCE/"* && -f "$REFSOURCE/${LOCI_BASENAME}" && -f "$REFSOURCE/${PAIRS_BASENAME}" ]]; then
    GENE_LOCI="$REFSOURCE/${LOCI_BASENAME}"; GENE_PAIRS="$REFSOURCE/${PAIRS_BASENAME}"
else
    GENE_LOCI="$shortout/${LOCI_BASENAME}"; GENE_PAIRS="$shortout/${PAIRS_BASENAME}"
    if [[ ! -s "$GENE_LOCI" || ! -s "$GENE_PAIRS" ]]; then
        echo " - Annotating overlapping loci for $(basename "$SEGMENTED") with $(basename "$GENE_ANNOTATION") ..."
        mane_arg=(); [[ -n "${MANE_SUMMARY:-}" && -f "${MANE_SUMMARY}" ]] && mane_arg=(--mane "$MANE_SUMMARY")
        python3 $SCRIPTSOURCE/annotate_gene_loci.py --segments "$SEGMENTED" --annotation "$GENE_ANNOTATION" "${mane_arg[@]}" --out "$GENE_LOCI" \
            --pairs-out "$GENE_PAIRS" || { echo " - WARNING: locus annotation failed; continuing without locus flags"; GENE_LOCI=""; }
    fi
fi
if [[ -z "$GENE_LOCI" && "$OVERLAP_EXCLUDE" != "none" ]]; then
    echo "ERROR: -x ${OVERLAP_EXCLUDE} needs the locus table. Exiting."; exit 1
fi

# v3.0: is each overlapping partner gene actually transcribed? (overlap_activity.py)
act_args=()
if [[ -n "$GENE_LOCI" && "$OVERLAP_ACTIVITY" != "none" ]]; then
    if [[ $assay == "nascent" ]]; then
        act_args=(--nascent "$src_bw1" "$src_bw2" --strand "${NASCENT_STRAND}" --exclude-chroms "${NASCENT_EXCLUDE_CHROMS}" --min-density "${ACTIVITY_MIN_DENSITY}"
                  --max-antisense-share "${MAX_ANTISENSE_SHARE}")
        act_src="own nascent RNA bigWigs (partner strand)"
    elif [[ -n "$ACTIVITY_NASCENT" ]]; then
        read -r -a act_bw <<< "$ACTIVITY_NASCENT"
        act_args=(--nascent "${act_bw[@]}" --exclude-chroms "${NASCENT_EXCLUDE_CHROMS}" --min-density "${ACTIVITY_MIN_DENSITY}"
                  --max-antisense-share "${MAX_ANTISENSE_SHARE}")
        act_src="ACTIVITY_NASCENT (partner strand)"
    elif [[ -n "$EXPRESSION_TABLE" ]]; then
        act_args=(--expression "$EXPRESSION_TABLE" --min-expression "$MIN_EXPRESSION")
        act_src="EXPRESSION_TABLE (>= ${MIN_EXPRESSION})"
    fi
fi
if (( ${#act_args[@]} )); then
    echo " - Overlap partner activity from ${act_src} ..."
    if python3 $SCRIPTSOURCE/overlap_activity.py --loci "$GENE_LOCI" --pairs "$GENE_PAIRS" "${act_args[@]}" \
        --out "$shortout/${n1}_vs_${n2}_gene_loci_activity.tsv" --partners-out "$shortout/${n1}_vs_${n2}_overlap_partner_activity.tsv"; then
        GENE_LOCI="$shortout/${n1}_vs_${n2}_gene_loci_activity.tsv"
    else
        echo " - WARNING: overlap activity failed; continuing with annotation-only locus flags"
    fi
fi
if [[ "$OVERLAP_EXCLUDE" == *active* && "$GENE_LOCI" != *_gene_loci_activity.tsv ]]; then
    echo "ERROR: -x ${OVERLAP_EXCLUDE} needs overlap activity: run in nascent mode, or set ACTIVITY_NASCENT or EXPRESSION_TABLE. Exiting."; exit 1
fi
if [[ "$OVERLAP_EXCLUDE" == *antisense_signal* ]] && ! head -1 "$GENE_LOCI" | grep -q high_antisense_signal; then
    echo "ERROR: -x ${OVERLAP_EXCLUDE} needs strand-specific nascent RNA (nascent mode, or ACTIVITY_NASCENT for ChIP-seq runs). Exiting."; exit 1
fi
export GENE_LOCI
echo " - Locus flags: ${GENE_LOCI:-none}; overlapping-locus exclusion: ${OVERLAP_EXCLUDE}"

comparison_file=${n1}"_vs_"${n2}"_comp_pol2.tsv"
# v2.0: always rebuilt (fast), so a change of normalization or -x is never mixed with an older table
rm -f "$shortout/${comparison_file%.tsv}_excluded_genes.txt"
# v3.0: window lengths for the ratios (nascent runs with NASCENT_WINDOWS use those windows)
r_pro_start=$pro_start; r_tssr_start=$tssr_start; r_gene_start=$gene_start
if [[ $assay == "nascent" && -n "$nascent_windows" ]]; then
    IFS=, read -r r_pro_start r_tssr_start r_gene_start <<< "$nascent_windows"
    anc_txt="the annotated TSS"; [[ "$NASCENT_ANCHOR" == "peak" ]] && anc_txt="the observed pause peak"
    echo " - Nascent windows from ${anc_txt}: upstream ${r_pro_start}..${r_tssr_start}, TSSR ${r_tssr_start}..${r_gene_start}, gene body ${r_gene_start}..TES"
fi
export EXCLUDE_GENES
Rscript $SCRIPTSOURCE"/generate_comparison_table_from_multicov.R" $shortout ${coverage_file} \
 ${read_counts_csp} ${r_pro_start} ${r_tssr_start} ${r_gene_start} ${tesr_end} \
 ${SCRIPTSOURCE} ${EXCLUDE_CHR_Y} $shortout"/"${comparison_file} || { echo "ERROR: Pol2 table failed"; exit 1; }


# STEP 5: Uses Log2FC table to classify genes and draw plots (Raw data output + Visual outputs)
echo ""
echo "Step 5: Draw comparison plots from ratio table"
mkdir -p $shortout/${n1}_vs_${n2}_genelists
output_table=${n1}"_vs_"${n2}"_pol2_ratio_tb.tsv"

export PROMOTER_L2FC_CUTOFF TSSR_L2FC_CUTOFF GENEBODY_L2FC_CUTOFF RATIO_L2FC_CUTOFF RATIO_THRESHOLD \
       TOTAL_L2FC_CUTOFF LOW_POL2_QUANTILE LOSS_RATIO_RULE GENEREF GENESET_DIR
Rscript $SCRIPTSOURCE/classify_genes_from_pol2_states.R $shortout ${comparison_file} \
 ${SCRIPTSOURCE} ${GCT} $n1 $n2 $shortout"/"${output_table} || { echo "ERROR: classification failed"; exit 1; }
#echo "Gene classifications made"


# STEP 6: Generates profile plots across gene body regions for classified genes (Visual outputs)
echo ""
echo "Step 6: Generate gene profile plots"

mkdir -p $shortout"/metagene_plots" 
# copy genelists over to heatmap folder
cp $shortout/${n1}_vs_${n2}_genelists/*.txt $shortout"/metagene_plots" 

# create config file
genes_to_plot=$(ls $shortout"/"${n1}_vs_${n2}"_genelists")
namelist=""
bedlist=""
for list_to_plot in ${genes_to_plot};do
    curname=$(echo "${list_to_plot}" | cut -d "." -f 1)
    setname=$(echo "${list_to_plot}" | rev | cut -d "_" -f 1,2 | rev)

    namelist=$namelist","${setname}
    bedlist=$bedlist","${curname}".txt"
done 

if [[ $namelist != "" && $p == "T" ]] && command -v plotProfile >/dev/null 2>&1; then
    namelist="${namelist:1}"
    bedlist="${bedlist:1}"

    # copy meta-gene config template, replace sample names, add BAM absolute paths and get read lengths
    exampleread=$(samtools view ${src_bam1} | head -1 | cut -f 10)
    readlen=${#exampleread}
    echo " - Expected read length from BAMs: "$readlen

    maxreads=$(( counts1 > counts2 ? counts1 : counts2 ))
    readcap=$(( (maxreads + 20000000) / 20000000))

    if [[ $m == "F" ]]; then
        readcap=$((readcap * 2));
        echo " - Max RRPM value for profile plots: "$readcap
    else
		readcap=$((readcap / 2));
        echo " - Max RPM value for profile plots: "$readcap
    fi
    #cp $SCRIPTSOURCE"/heatmap_config_template.txt" $shortout"/heatmap.config"

    cat $SCRIPTSOURCE"/heatmap_config_template.txt" |\
            sed  "s#%SAMPLE_A_BAM%#$src_bam1#" |\
            sed  "s#%SAMPLE_B_BAM%#$src_bam2#" |\
            sed  "s#%BAM_READ_LENGTH%#$readlen#" |\
            sed  "s#%MAX_VALUE_PLOT%#$readcap#" |\
            sed  "s#%SAMPLE_A_NAME%#$n1#" |\
            sed  "s#%SAMPLE_B_NAME%#$n2#" > $shortout"/heatmap.config"


    cp $SCRIPTSOURCE"/genes_refseq.hg38fix.bed" $shortout/metagene_plots
    cd $shortout/metagene_plots

    echo " - Generating profile plots"
    #echo "python3 $SCRIPTSOURCE/plotHeatmap.py -b $bedlist -c $shortout/heatmap.config \
    #                        -l $namelist -o $shortout/metagene_plots -n 10 -s 30 \
    #                        -m $m -g 1 -t $THREADCOUNT -r $r"

    mkdir -p $shortout/bigwigs
    if [[ $m == "T" ]]; then
    python3 $SCRIPTSOURCE/plotHeatmap.py -b $bedlist -c $shortout/heatmap.config \
                            -l $namelist -o $shortout/metagene_plots -n 10 -s 30 \
                            -e $leftgenebp -y $genebodybp -k $rightgenebp \
                            -d $shortout/bigwigs -f $SCRIPTSOURCE/genes_refseq.hg38fix.bed \
                            -m -g 1 -t $THREADCOUNT
    else
    python3 $SCRIPTSOURCE/plotHeatmap.py -b $bedlist -c $shortout/heatmap.config \
                            -l $namelist -o $shortout/metagene_plots -n 10 -s 30 \
                            -e $leftgenebp -y $genebodybp -k $rightgenebp \
                            -d $shortout/bigwigs -f $SCRIPTSOURCE/genes_refseq.hg38fix.bed \
                            -g 1 -t $THREADCOUNT
    fi
    
else
    echo " - Profile plots skipped (no gene lists, -p F, or deepTools not installed)"
fi

# STEP 7: Cleans up and removes temporary files
#echo "Removing temporary files ..."
if [[ -n "${SLURM_JOB_ID}" && -f "slurm-${SLURM_JOB_ID}.out" ]]; then
    cp "slurm-${SLURM_JOB_ID}.out" $shortout/run_log.txt
fi
#chgrp beg33 $shortout/* 

#bash cleaning_up.sh

echo ""
echo "Process complete. Thank you for using compPASS!"
