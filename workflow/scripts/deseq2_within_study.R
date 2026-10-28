#!/usr/bin/env Rscript
# Within-study differential expression for one dataset.
#
# Salmon transcript estimates -> tximport gene-level counts with length offsets (none for
# 3'-end libraries) -> DESeq2 (Wald tests, BH-adjusted p-values) -> apeglm-shrunken log2 fold
# changes.
# Each contrast is fitted with its denominator as the reference level, so that apeglm
# shrinks the exact coefficient being reported. Also writes VST-based PCA coordinates.
#
# Usage: deseq2_within_study.R --spec config/analyses/<dataset>.yaml --quant-dir DIR
#          --tx2gene FILE --outdir DIR
suppressPackageStartupMessages({
  library(optparse); library(yaml); library(data.table)
  library(tximport); library(DESeq2); library(apeglm)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--spec"), make_option("--quant-dir"), make_option("--tx2gene"),
  make_option("--outdir"), make_option("--threads", type = "integer", default = 1L)
)))
# "native.enc": no re-encoding, so a non-ASCII comment in a spec cannot truncate the read
# under a C/POSIX locale (read_yaml's default UTF-8 conversion fails there).
spec <- yaml::read_yaml(opt$spec, fileEncoding = "native.enc")
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
set.seed(20261028)

ss <- fread(spec$sample_sheet, colClasses = "character")
if (!is.null(spec$exclude_samples)) ss <- ss[!sample_id %in% spec$exclude_samples]
for (f in names(spec$factors)) {
  lv <- spec$factors[[f]]$levels
  stopifnot(all(ss[[f]] %in% lv))
  ss[[f]] <- factor(ss[[f]], levels = lv)
}
files <- file.path(opt$`quant-dir`, ss$run, "quant.sf")
names(files) <- ss$sample_id
missing <- files[!file.exists(files)]
if (length(missing)) stop("missing quantifications: ", paste(names(missing), collapse = ", "))

t2g <- fread(opt$tx2gene)
keep_mol <- if (is.null(spec$exclude_molecules)) "rRNA" else spec$exclude_molecules
t2g_use <- t2g[, .(transcript_id, gene_id)]
txi <- tximport(files, type = "salmon", tx2gene = t2g_use, ignoreTxVersion = FALSE)
excluded_genes <- unique(t2g[molecule %in% keep_mol, gene_id])

coldata <- as.data.frame(ss); rownames(coldata) <- coldata$sample_id
design <- as.formula(spec$design)
# 3'-end (tag) libraries: read counts do not scale with transcript length, so the counts are
# used without tximport's average-transcript-length offset (spec length_offset: false; D-015).
use_offset <- is.null(spec$length_offset) || isTRUE(spec$length_offset)
dds0 <- if (use_offset) DESeqDataSetFromTximport(txi, colData = coldata, design = design) else
  DESeqDataSetFromMatrix(round(txi$counts), colData = coldata, design = design)
dds0 <- dds0[!rownames(dds0) %in% excluded_genes, ]
# Independent pre-filter: >= 10 counts in at least the smallest group size.
min_n <- if (is.null(spec$min_group_size)) 3L else as.integer(spec$min_group_size)
dds0 <- dds0[rowSums(counts(dds0) >= 10) >= min_n, ]

fwrite(data.table(gene_id = rownames(dds0), counts(dds0)), file.path(opt$outdir, "gene_counts.tsv.gz"), sep = "\t")
fwrite(data.table(gene_id = rownames(txi$abundance), txi$abundance), file.path(opt$outdir, "gene_tpm.tsv.gz"), sep = "\t")

vsd <- if (nrow(dds0) >= 1000) vst(dds0, blind = TRUE) else varianceStabilizingTransformation(dds0, blind = TRUE)
pca <- prcomp(t(assay(vsd)[order(-rowVars(assay(vsd)))[seq_len(min(2000, nrow(vsd)))], ]))
ve <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 2)
pcs <- data.table(sample_id = rownames(pca$x), pca$x[, seq_len(min(6, ncol(pca$x)))])
fwrite(merge(pcs, as.data.table(coldata), by = "sample_id"), file.path(opt$outdir, "pca_vst_top2000.tsv"), sep = "\t")
fwrite(data.table(pc = paste0("PC", seq_along(ve)), percent_variance = ve), file.path(opt$outdir, "pca_variance.tsv"), sep = "\t")

summary_rows <- list()
for (ct in spec$contrasts) {
  dds <- dds0
  dds[[ct$factor]] <- relevel(dds[[ct$factor]], ref = ct$denominator)
  dds <- DESeq(dds, quiet = TRUE)
  coef <- paste0(ct$factor, "_", make.names(ct$numerator), "_vs_", make.names(ct$denominator))
  if (!coef %in% resultsNames(dds)) stop("coefficient not found: ", coef, " in ", paste(resultsNames(dds), collapse = ", "))
  res <- results(dds, name = coef, alpha = 0.05)
  shr <- lfcShrink(dds, coef = coef, type = "apeglm", quiet = TRUE)
  out <- data.table(gene_id = rownames(res), baseMean = res$baseMean,
                    log2FC_mle = res$log2FoldChange, lfcSE = res$lfcSE, stat = res$stat,
                    pvalue = res$pvalue, padj = res$padj, log2FC_apeglm = shr$log2FoldChange)
  setorder(out, padj, pvalue, na.last = TRUE)
  sig <- out[!is.na(padj) & padj < 0.05]
  # Six significant digits halve the committed table size; the summary counts use `sig`,
  # taken before rounding.
  num <- setdiff(names(out), "gene_id")
  fwrite(out[, (num) := lapply(.SD, signif, 6), .SDcols = num],
         file.path(opt$outdir, paste0("de_", ct$name, ".tsv.gz")), sep = "\t")
  summary_rows[[ct$name]] <- data.table(
    contrast = ct$name, factor = ct$factor, numerator = ct$numerator, denominator = ct$denominator,
    n_numerator = sum(coldata[[ct$factor]] == ct$numerator),
    n_denominator = sum(coldata[[ct$factor]] == ct$denominator),
    genes_tested = sum(!is.na(out$padj)), padj_lt_0.05 = nrow(sig),
    up = sum(sig$log2FC_mle > 0), down = sum(sig$log2FC_mle < 0),
    padj_lt_0.05_abs_lfc_gt_1 = sum(abs(sig$log2FC_mle) > 1))
}
fwrite(rbindlist(summary_rows), file.path(opt$outdir, "de_summary.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(opt$outdir, "sessionInfo.txt"))
