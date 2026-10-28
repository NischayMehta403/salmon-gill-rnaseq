#!/usr/bin/env Rscript
# Export human MSigDB v7.5.1 gene sets (bundled in msigdbr 7.5.1) to GMT files.
# Collections: Hallmark (H), GO biological process (C5 GO:BP), Reactome (C2 CP:REACTOME).
# Usage: export_genesets.R <outdir>
suppressPackageStartupMessages({ library(msigdbr); library(data.table) })
outdir <- commandArgs(trailingOnly = TRUE)[1]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
write_gmt <- function(df, path) {
  dt <- as.data.table(df)[, .(genes = paste(unique(gene_symbol), collapse = "\t")), by = .(gs_name, gs_id)]
  writeLines(paste(dt$gs_name, dt$gs_id, dt$genes, sep = "\t"), path)
  cat(basename(path), nrow(dt), "sets\n")
}
write_gmt(msigdbr(species = "Homo sapiens", category = "H"), file.path(outdir, "msigdb_v7.5.1_hallmark.gmt"))
write_gmt(msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP"), file.path(outdir, "msigdb_v7.5.1_go_bp.gmt"))
write_gmt(msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME"), file.path(outdir, "msigdb_v7.5.1_reactome.gmt"))
writeLines(c(paste("msigdbr", as.character(packageVersion("msigdbr"))), capture.output(sessionInfo())),
           file.path(outdir, "genesets_versions.txt"))
