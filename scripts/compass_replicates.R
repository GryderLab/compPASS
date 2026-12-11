#!/usr/bin/env Rscript
# compPASS v1.0 - replicate-aware statistics for compPASS window counts (DESeq2).
# Usage: Rscript compass_replicates.R <multicov.bed> <sample_sheet.tsv> <pooled_ratio_table.tsv> <out_prefix> [alpha]
#   multicov.bed       bedtools multicov output over the segmented gene reference (7 annotation columns + one count column per BAM)
#   sample_sheet.tsv   columns: sample, condition (control|case), libsize   (rows in the same order as the BAM columns)
#   pooled_ratio_table full_table_*_pol2_ratios.tsv from the pooled compPASS run (provides classes and effect sizes)
# Window changes: DESeq2 ~ condition. Ratio changes: interaction model ~ condition + condition:rep + condition:window
# (replicates nested within condition); the interaction coefficient is the log2 change of the ratio.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
mc <- read.delim(args[1], header = FALSE, check.names = FALSE)
ss <- read.delim(args[2])
pooled <- read.delim(args[3], check.names = FALSE)
out_prefix <- args[4]
alpha <- ifelse(length(args) >= 5, as.numeric(args[5]), 0.05)
stopifnot(ncol(mc) == 7 + nrow(ss))
colnames(mc) <- c("chr", "start", "end", "strand", "GeneID", "region", "ov", ss$sample)
reg_map <- c("Promoter" = "Prom", "TSSR" = "TSSR", "Gene Body" = "GB", "TESR" = "TESR")
mc$region <- reg_map[mc$region]
# unique identifiers for symbols at >1 locus (same rule as generate_comparison_table_from_multicov.R)
blk <- rep(seq_len(nrow(mc) / 4), each = 4)
first <- mc$GeneID[seq(1, nrow(mc), 4)]
dups <- unique(first[duplicated(first)])
if (length(dups)) {
  is_dup <- mc$GeneID %in% dups
  bstart <- ave(mc$start, blk, FUN = min)
  mc$GeneID[is_dup] <- paste0(mc$GeneID[is_dup], "|", mc$chr[is_dup], ":", bstart[is_dup])
}
ss$condition <- factor(ss$condition, levels = c("control", "case"))
ss$rep <- factor(ave(seq_len(nrow(ss)), ss$condition, FUN = seq_along))
sf <- ss$libsize / exp(mean(log(ss$libsize)))
wide <- function(r) { x <- mc[mc$region == r, ]; m <- as.matrix(x[, ss$sample]); rownames(m) <- x$GeneID; m }
W <- lapply(c(Prom = "Prom", TSSR = "TSSR", GB = "GB", TESR = "TESR"), wide)
genes <- intersect(pooled$GeneID, rownames(W$Prom))
W <- lapply(W, function(m) m[genes, , drop = FALSE])
res <- data.frame(GeneID = genes)
fit1 <- function(m) {
  dds <- DESeqDataSetFromMatrix(round(m), ss, ~ condition); sizeFactors(dds) <- sf
  r <- results(DESeq(dds, quiet = TRUE), contrast = c("condition", "case", "control")); r
}
for (w in names(W)) { r <- fit1(W[[w]]); res[[paste0("deseq_L2FC_", w)]] <- r$log2FoldChange; res[[paste0("padj_", w)]] <- r$padj }
r <- fit1(Reduce(`+`, W)); res$deseq_L2FC_Total <- r$log2FoldChange; res$padj_Total <- r$padj
ratio <- function(A, B, nm) {
  m <- cbind(W[[A]], W[[B]])
  cd <- rbind(transform(ss, window = "A"), transform(ss, window = "B")); cd$window <- factor(cd$window, c("A", "B"))
  colnames(m) <- paste0(cd$sample, "_", cd$window)
  # replicates nested within condition; with unequal replicate numbers some condition:rep columns are all zero and
  # are dropped (DESeq2 vignette, "individuals nested within groups")
  mm <- model.matrix(~ condition + condition:rep + condition:window, cd)
  mm <- mm[, colSums(abs(mm)) > 0, drop = FALSE]
  dds <- DESeqDataSetFromMatrix(round(m), cd, ~ condition + window)
  sizeFactors(dds) <- c(sf, sf)
  dds <- DESeq(dds, full = mm, quiet = TRUE)
  rn <- resultsNames(dds)
  case_b <- rn[grepl("conditioncase", rn) & grepl("windowB", rn)]
  ctrl_b <- rn[grepl("conditioncontrol", rn) & grepl("windowB", rn)]
  r <- results(dds, contrast = list(case_b, ctrl_b))
  res[[paste0("deseq_L2FC_", nm)]] <<- -r$log2FoldChange   # change of A/B
  res[[paste0("padj_", nm)]] <<- r$padj
}
ratio("Prom", "TSSR", "StR"); ratio("TSSR", "GB", "PaR"); ratio("GB", "TESR", "UnR")
out <- merge(pooled, res, by = "GeneID", all.x = TRUE)
# statistical support for each final class: the ratio change and the increasing window must both be significant
spec <- list(Stall = c("StR", "Prom", 1), Entry = c("StR", "TSSR", -1), Pause = c("PaR", "TSSR", 1),
             Release = c("PaR", "GB", -1), Clog = c("UnR", "GB", 1), Unload = c("UnR", "TESR", -1))
out$stat_supported <- FALSE
for (cl in names(spec)) {
  s <- spec[[cl]]; i <- out$ratioclass == cl
  out$stat_supported[i] <- out[i, paste0("padj_", s[1])] < alpha & sign(out[i, paste0("deseq_L2FC_", s[1])]) == as.numeric(s[3]) &
                           out[i, paste0("padj_", s[2])] < alpha & out[i, paste0("deseq_L2FC_", s[2])] > 0
}
for (cl in c("Gain", "Loss")) {
  i <- out$ratioclass == cl
  out$stat_supported[i] <- out$padj_Total[i] < alpha & sign(out$deseq_L2FC_Total[i]) == ifelse(cl == "Gain", 1, -1)
}
out$stat_supported[is.na(out$stat_supported)] <- FALSE
write.table(out, paste0(out_prefix, "_replicate_statistics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
summ <- aggregate(stat_supported ~ ratioclass, data = out[out$ratioclass != "None", ], FUN = function(x) c(n = length(x), supported = sum(x)))
print(summ)
cat("Replicate statistics written to", paste0(out_prefix, "_replicate_statistics.tsv"), "\n")
