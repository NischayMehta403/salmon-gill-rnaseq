#!/usr/bin/env bash
# Sensitivity analyses (DECISIONS.md D-012), run after workflow/run_staged.sh has finished:
#   1. Hallmark enrichment with ohnologues collapsed by their mean Wald statistic;
#   2. PRJNA852873 without sample A25 (excluded by the authors as an outlier);
#   3. E-MTAB-8276 seawater response on each sampling day separately.
# The depth check (6 M spots vs full depth) is run separately: python -m sgr.depth_check.
#
# Usage: workflow/run_sensitivity.sh [--local-config FILE]
set -uo pipefail
cd "$(dirname "$0")/.."
SNAKEMAKE=${SNAKEMAKE:-snakemake}
LOCAL=()
if [[ "${1:-}" == "--local-config" ]]; then LOCAL=(--configfile config/config.yaml "$2"); fi
DATASETS=(E-MTAB-8855 PRJNA1244153 GSE179972 GSE166760 PRJNA816922 E-MTAB-8276 PRJNA852873)
TARGETS=(results/de/PRJNA852873_noA25/de_summary.tsv
         results/enrichment/PRJNA852873_noA25/ortholog_mapping_by_contrast.tsv
         results/de/E-MTAB-8276_byday/de_summary.tsv
         results/enrichment/E-MTAB-8276_byday/ortholog_mapping_by_contrast.tsv)
for aid in "${DATASETS[@]}"; do
  TARGETS+=("results/enrichment_mean_collapse/$aid/ortholog_mapping_by_contrast.tsv")
done
"$SNAKEMAKE" "${TARGETS[@]}" -s workflow/Snakefile --cores 4 --rerun-incomplete --keep-going \
  --rerun-triggers mtime "${LOCAL[@]}"
