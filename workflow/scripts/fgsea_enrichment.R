#!/usr/bin/env Rscript
# Pre-ranked gene set enrichment (fgsea) for every contrast of one dataset.
#
# Salmon genes are ranked by the DESeq2 Wald statistic, mapped to human symbols through
# the DIAMOND ortholog table (filtered hits only), and collapsed to one value per human
# gene by keeping the salmon gene with the largest |stat| (salmonid ohnologue pairs often
# map to one human gene). Keeping the extreme value can inflate the collapsed ranking, so
# averaging (--collapse mean) is run as a sensitivity analysis. Adjusted p-values are
# Benjamini-Hochberg within each collection and contrast.
#
# Usage: fgsea_enrichment.R --de-dir DIR --orthologs FILE --gmt-dir DIR --outdir DIR
suppressPackageStartupMessages({ library(optparse); library(data.table); library(fgsea) })
opt <- parse_args(OptionParser(option_list = list(
  make_option("--de-dir"), make_option("--orthologs"), make_option("--gmt-dir"),
  make_option("--outdir"), make_option("--collapse", default = "maxabs"),
  make_option("--min-size", type = "integer", default = 15L),
  make_option("--max-size", type = "integer", default = 500L)
)))
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
set.seed(20261028)
orth <- fread(opt$orthologs)[passes_filter == TRUE, .(gene_id = salmon_gene_id, human_symbol)]
gmts <- list.files(opt$`gmt-dir`, pattern = "\\.gmt$", full.names = TRUE)
collections <- setNames(lapply(gmts, gmtPathways), sub("\\.gmt$", "", basename(gmts)))
de_files <- list.files(opt$`de-dir`, pattern = "^de_.*\\.tsv\\.gz$", full.names = TRUE)
mapping_report <- list()
for (f in de_files) {
  contrast <- sub("^de_(.*)\\.tsv\\.gz$", "\\1", basename(f))
  de <- fread(f)[!is.na(stat)]
  m <- merge(de[, .(gene_id, stat)], orth, by = "gene_id")
  coll <- if (opt$collapse == "mean") m[, .(stat = mean(stat)), by = human_symbol] else
    m[, .SD[which.max(abs(stat))], by = human_symbol, .SDcols = "stat"]
  ranks <- sort(setNames(coll$stat, coll$human_symbol), decreasing = TRUE)
  mapping_report[[contrast]] <- data.table(contrast = contrast, salmon_genes_tested = nrow(de),
    salmon_genes_mapped = nrow(m), human_genes_ranked = length(ranks))
  for (cn in names(collections)) {
    res <- suppressWarnings(fgsea(collections[[cn]], ranks, minSize = opt$`min-size`,
                                  maxSize = opt$`max-size`, eps = 0, nproc = 1))
    res[, leadingEdge := vapply(leadingEdge, paste, character(1), collapse = ";")]
    res[, `:=`(contrast = contrast, collection = cn)]
    setorder(res, padj, pval)
    fwrite(res, file.path(opt$outdir, paste0("fgsea_", contrast, "__", cn, ".tsv.gz")), sep = "\t")
  }
}
fwrite(rbindlist(mapping_report), file.path(opt$outdir, "ortholog_mapping_by_contrast.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(opt$outdir, "sessionInfo.txt"))
