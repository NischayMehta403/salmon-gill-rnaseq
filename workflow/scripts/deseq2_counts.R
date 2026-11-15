#!/usr/bin/env Rscript
# DESeq2 on a count matrix with one two-level contrast (used for the tank-level
# re-analysis of PRJNA852873; DECISIONS.md D-025, deviations).
#
# Usage: deseq2_counts.R --counts FILE --coldata FILE --factor NAME --numerator A
#          --denominator B --min-samples N --out FILE
#   --counts:  genes x samples, first column gene_id
#   --coldata: first column sample, then the factor
suppressPackageStartupMessages({ library(optparse); library(data.table); library(DESeq2) })
opt <- parse_args(OptionParser(option_list = list(
  make_option("--counts"), make_option("--coldata"), make_option("--factor"),
  make_option("--numerator"), make_option("--denominator"),
  make_option("--min-samples", type = "integer", default = 3L), make_option("--out")
)))
counts <- fread(opt$counts)
m <- as.matrix(counts[, -1]); rownames(m) <- counts[[1]]
col <- as.data.frame(fread(opt$coldata, colClasses = "character")); rownames(col) <- col[[1]]
col[[opt$factor]] <- factor(col[[opt$factor]], levels = c(opt$denominator, opt$numerator))
m <- round(m[, rownames(col)])
dds <- DESeqDataSetFromMatrix(m, colData = col, design = as.formula(paste("~", opt$factor)))
dds <- dds[rowSums(counts(dds) >= 10) >= opt$`min-samples`, ]
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, alpha = 0.05)
out <- data.table(gene_id = rownames(res), baseMean = res$baseMean, log2FC_mle = res$log2FoldChange,
                  lfcSE = res$lfcSE, stat = res$stat, pvalue = res$pvalue, padj = res$padj)
setorder(out, padj, pvalue, na.last = TRUE)
num <- setdiff(names(out), "gene_id")
fwrite(out[, (num) := lapply(.SD, signif, 6), .SDcols = num], opt$out, sep = "\t")
