#!/usr/bin/env Rscript
# Pre-ranked enrichment (fgsea) of a gene signature in a list of contrasts (D-026).
#
# The signature is a table with columns gene_id and set ("up" or "down"), in salmon gene
# identifiers, so no orthology step is involved. Each contrast's genes are ranked by the
# DESeq2 Wald statistic. Benjamini-Hochberg adjustment runs over every set and contrast.
#
# Usage: fgsea_signature.R --signature FILE --contrasts FILE --de-root DIR --out FILE
#   --contrasts: table with a column `contrast` of the form dataset:contrast
suppressPackageStartupMessages({ library(optparse); library(data.table); library(fgsea) })
opt <- parse_args(OptionParser(option_list = list(
  make_option("--signature"), make_option("--contrasts"), make_option("--de-root"), make_option("--out")
)))
set.seed(20261113)
sig <- fread(opt$signature)
sets <- split(sig$gene_id, sig$set)
tests <- fread(opt$contrasts)
out <- list()
for (ct in tests$contrast) {
  parts <- strsplit(ct, ":", fixed = TRUE)[[1]]
  de <- fread(file.path(opt$`de-root`, parts[1], paste0("de_", parts[2], ".tsv.gz")))[!is.na(stat)]
  ranks <- sort(setNames(de$stat, de$gene_id), decreasing = TRUE)
  res <- suppressWarnings(fgsea(sets, ranks, minSize = 15, maxSize = 1000, eps = 0, nproc = 1))
  res[, `:=`(contrast = ct, genes_ranked = length(ranks), leadingEdge = NULL)]
  out[[ct]] <- res
}
res <- rbindlist(out)
res[, padj_all := p.adjust(pval, method = "BH")]
setnames(res, "pathway", "set")
fwrite(res[, .(contrast, set, size, genes_ranked, ES, NES, pval, padj_all)], opt$out, sep = "\t")
