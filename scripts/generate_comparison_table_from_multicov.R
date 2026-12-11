# Main R script for evaluating profile of chromatin reads
## from Pol2 ChIP/HiChIP data

# Yaw Asante | yaw.asante@case.edu
## January 15th, 2025 | Gryder Lab, CWRU


### Global Variables
NUMREGIONS <- 4 # number of ROIs for read capture
NUMCOLS <- 7 # number of total data columns for each sample

# reads column
SAMPLEA.COL <- 8
SAMPLEB.COL <- 9

# feature column
STRANDLOC <- 4
GENAMELOC <- 5

# header for 4 regions and 3 ratios
hdr <- c("Prom", "TSSR", "GB", "TESR", "StR", "PaR", "UnR")

# prevent sci-notation truncation
options(scipen = 999)

### Input Handling
args <- commandArgs(trailingOnly = TRUE)
project_dir <- args[1]
source_file_name <- args[2]
prescan_readcounts <-  args[3]

# global references for region lengths - defaults
.GlobalEnv$pro_start <- -800
.GlobalEnv$tssr_start <- -30
.GlobalEnv$gene_start <- 300
.GlobalEnv$tesr_end <- 4000

.GlobalEnv$pro_start <- as.numeric(args[4])
.GlobalEnv$tssr_start <- as.numeric(args[5])
.GlobalEnv$gene_start <- as.numeric(args[6])
.GlobalEnv$tesr_end <-  as.numeric(args[7])

script_source <- args[8]
exclude_chrY <- args[9]
output_name <- args[10]

# v1.0 fix: the previous test used || and was always TRUE, so chrY was never excluded
if (!(exclude_chrY %in% c("T", "F"))) {
  exclude_chrY <- "F"
}
exclude_chrY <- as.logical(exclude_chrY)

# source functions
source(paste0(script_source, "/r_functions_compPASS.R"))
# v3.0 fix: the ratio functions read .GlobalEnv$region_* (set to the default windows in r_functions_compPASS.R), so
# windows changed in compass_config_file.sh (and the v3 nascent windows) were ignored when normalizing window sums
# to densities. Use the windows passed on the command line (identical to the defaults unless changed).
.GlobalEnv$region_pro_start <- .GlobalEnv$pro_start
.GlobalEnv$region_tssr_start <- .GlobalEnv$tssr_start
.GlobalEnv$region_gene_start <- .GlobalEnv$gene_start
.GlobalEnv$region_tesr_end <- .GlobalEnv$tesr_end

prescan_readcounts <- unlist(strsplit(prescan_readcounts, ","))

readcounts <- c(1, 1)

if (length(prescan_readcounts) < 2) {
  print("Only one scalefactor found, using no scalefactor ...")
  scalefactors <- c(1, 1)
} else {
  readcounts <- as.numeric(prescan_readcounts)
  # v2.0: scale factors are no longer rounded to 3 decimals (with 30 M reads, 1e6/reads = 0.0333 was rounded to
  # 0.033, a 1% error that differs between samples). COMPASS_LEGACY_ROUNDING=T reproduces v1.0.
  if (toupper(Sys.getenv("COMPASS_LEGACY_ROUNDING", "F")) %in% c("T", "TRUE")) {
    scalefactors <- round(1000000 / readcounts, 3)
  } else {
    scalefactors <- 1000000 / readcounts
  }
}


# divide counts by length of bin and scale by factor
# sample A as column 7, sample B as column 8
# capture each line of array by jumping 4 at a time

input.tb <- read.table(paste0(project_dir, "/", source_file_name),
                       sep = "\t", header = FALSE)

# v1.0: segments are written as consecutive blocks of four rows per gene and bedtools multicov
# preserves order, so blocks are used as-is (re-sorting by gene name interleaved the segments of
# gene symbols that occur at more than one locus). Duplicated symbols receive unique identifiers.
block_id <- rep(seq_len(nrow(input.tb) / NUMREGIONS), each = NUMREGIONS)
first_rows <- input.tb[seq(1, nrow(input.tb), by = NUMREGIONS), ]
dup_names <- first_rows[, GENAMELOC][duplicated(first_rows[, GENAMELOC]) |
                                     duplicated(first_rows[, GENAMELOC], fromLast = TRUE)]
if (length(dup_names) > 0) {
  is_dup <- input.tb[, GENAMELOC] %in% dup_names
  blk_start <- ave(input.tb[, 2], block_id, FUN = min)
  input.tb[is_dup, GENAMELOC] <- paste0(input.tb[is_dup, GENAMELOC], "|", input.tb[is_dup, 1], ":", blk_start[is_dup])
  cat(" - ", length(unique(dup_names)), " gene symbols occur at more than one locus; suffixed with |chr:start\n", sep = "")
}

# v3.0: genes removed by name before anything is computed (EXCLUDE_GENES, a regular expression on the gene symbol;
# default: ribosomal RNA genes, which Pol I transcribes; "none" keeps every gene, as in v1.0/v2.0)
exclude_genes <- Sys.getenv("EXCLUDE_GENES", "^(RNA45SN|RNA28SN|RNA18SN|RNA5-8SN|RNA5S)[0-9]+$")
if (!(exclude_genes %in% c("", "none"))) {
  sym <- sub("\\|.*$", "", input.tb[, GENAMELOC])
  drop_rows <- grepl(exclude_genes, sym, perl = TRUE)
  if (any(drop_rows)) {
    dropped <- sort(unique(input.tb[drop_rows, GENAMELOC]))
    input.tb <- input.tb[!drop_rows, ]
    block_id <- rep(seq_len(nrow(input.tb) / NUMREGIONS), each = NUMREGIONS)
    cat(" - Removed ", length(dropped), " genes matching EXCLUDE_GENES (", exclude_genes, "): ",
        paste(dropped, collapse = ", "), "\n", sep = "")
  }
}

# v2.0: optional exclusion of genes at overlapping/complex loci (OVERLAP_EXCLUDE, pipeline option -x), using the
# per-gene locus flags from annotate_gene_loci.py (GENE_LOCI). Excluded genes are removed before anything else is
# computed (global shift, low-Pol II filter, classification, enrichment universe), as if they were not in the reference.
overlap_exclude <- Sys.getenv("OVERLAP_EXCLUDE", "none")
gene_loci <- Sys.getenv("GENE_LOCI", "")
if (!(overlap_exclude %in% c("", "none")) ) {
  if (gene_loci == "" || !file.exists(gene_loci)) stop("OVERLAP_EXCLUDE is set but the gene locus table (GENE_LOCI) is missing")
  loci <- read.delim(gene_loci, stringsAsFactors = FALSE, check.names = FALSE)
  flags <- switch(overlap_exclude,
                  any = "overlap_any", sense = "overlap_sense", antisense = "overlap_antisense",
                  active_any = "active_overlap_any", active_sense = "active_overlap_sense",
                  active_antisense = "active_overlap_antisense", antisense_signal = "high_antisense_signal",
                  trimws(unlist(strsplit(overlap_exclude, ","))))
  missing_flags <- setdiff(flags, colnames(loci))
  if (length(missing_flags) > 0) stop("unknown locus flag(s) in OVERLAP_EXCLUDE: ", paste(missing_flags, collapse = ", "))
  flagged <- rep(FALSE, nrow(loci))
  for (f in flags) {
    v <- loci[[f]]
    flagged <- flagged | (if (is.numeric(v)) v > 0 else v %in% c("Y", "TRUE", "T"))
  }
  excl <- loci$GeneID[flagged]
  drop_rows <- input.tb[, GENAMELOC] %in% excl
  n_drop <- length(unique(input.tb[drop_rows, GENAMELOC]))
  input.tb <- input.tb[!drop_rows, ]
  block_id <- rep(seq_len(nrow(input.tb) / NUMREGIONS), each = NUMREGIONS)
  writeLines(sort(excl), paste0(sub("\\.tsv$", "", output_name), "_excluded_genes.txt"))
  cat(" - Excluded ", n_drop, " genes at overlapping loci (OVERLAP_EXCLUDE=", overlap_exclude, "; flags: ",
      paste(flags, collapse = ","), ")\n", sep = "")
}

if (dim(input.tb)[1] %% NUMREGIONS != 0) {
print("Error, number of segment regions is not a multiple
of number of regions of interest, exiting!")
  stop()
}

# v1.0: global shift diagnostic and optional median-centering (NORM_MODE=MEDIAN, pipeline option -m M).
# The shift is the median log2(case/control) of total gene-proximal Pol II (sum of the four windows) over
# genes above the low-Pol II quantile in both samples. Under RPM it should be ~0 by construction unless the
# perturbation changes the fraction of reads at genes; under spike-in normalization it estimates the global change.
norm_mode <- toupper(Sys.getenv("NORM_MODE", "RPM"))
low_q <- as.numeric(Sys.getenv("LOW_POL2_QUANTILE", "0.3"))
keep_rows <- if (exclude_chrY) input.tb[, 1] != "chrY" else rep(TRUE, nrow(input.tb))
totA <- tapply(input.tb[keep_rows, SAMPLEA.COL] * scalefactors[1], block_id[keep_rows], sum)
totB <- tapply(input.tb[keep_rows, SAMPLEB.COL] * scalefactors[2], block_id[keep_rows], sum)
ok <- totA > quantile(totA, low_q) & totB > quantile(totB, low_q)
global_shift <- median(log2((totB[ok] + 0.1) / (totA[ok] + 0.1)))
cat(sprintf(" - Global median log2(case/control) of total gene-proximal Pol II: %.3f (%d genes; normalization %s)\n",
            global_shift, sum(ok), norm_mode))
if (norm_mode == "MEDIAN") {
  scalefactors[2] <- scalefactors[2] / 2^global_shift
  cat(" - Median-centering applied: case values divided by", signif(2^global_shift, 4), "\n")
}
writeLines(c("normalization\tglobal_median_log2_shift\tn_genes\tmedian_centering_factor",
             paste(norm_mode, round(global_shift, 4), sum(ok), ifelse(norm_mode == "MEDIAN", round(2^global_shift, 4), 1), sep = "\t")),
           paste0(sub("\\.tsv$", "", output_name), "_normalization.tsv"))

# for every set of four regions, capture ratios and region changes
k <- 1
results.list <- vector("list", nrow(input.tb) / NUMREGIONS)   # v1.0: avoid quadratic rbind
li <- 0
while(k <= dim(input.tb)[1]) {
  cur.rows <- input.tb[k:(k + (NUMREGIONS - 1)), ]
  cur_chr <- cur.rows[1, 1]
  if (exclude_chrY && cur_chr == "chrY") {
    k <- k + NUMREGIONS
    next;
  }

  strand <- cur.rows[1, STRANDLOC]
  gene_id <- cur.rows[1, GENAMELOC]
  # v1.0: order the four windows by their label (Promoter, TSSR, Gene Body, TESR) so the result does
  # not depend on row order or strand
  ord <- match(c("Promoter", "TSSR", "Gene Body", "TESR"), cur.rows[, 6])
  if (any(is.na(ord))) { stop("Malformed segment block for gene ", gene_id) }
  cur.rows <- cur.rows[ord, ]
  gene_len <- as.numeric(cur.rows[3, 3]) - as.numeric(cur.rows[3, 2]) + .GlobalEnv$gene_start
  row.contents <- as.numeric(calculateVals(
                    cur.rows[, SAMPLEA.COL] * scalefactors[1],
                    cur.rows[, SAMPLEB.COL] * scalefactors[2],
                    gene_len))

  li <- li + 1
  results.list[[li]] <- c(gene_id, gene_len, as.numeric(row.contents))
  k <- k + NUMREGIONS
}
results.tb <- as.data.frame(do.call(rbind, results.list[seq_len(li)]))
colnames(results.tb) <- c("GeneID", "GeneLength",
                          paste0(hdr, rep(1, NUMCOLS)), # sample 1 cols
						  paste0(hdr, rep(2, NUMCOLS)), # sample 2 cols
						  paste0(rep("L2FC_", NUMCOLS), hdr) # l2fc cols
						  )

# write out full table to output
write.table(x = results.tb, file = output_name,
            row.names = FALSE, col.names = TRUE,
			quote = FALSE, sep = "\t")

cat(" - Pol2 table made.\n")