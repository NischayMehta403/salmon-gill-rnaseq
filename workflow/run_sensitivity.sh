#!/usr/bin/env bash
# Sensitivity and secondary analyses (DECISIONS.md D-012, D-013, D-016 to D-019, D-027), run after workflow/run_staged.sh has finished:
#   1. Hallmark enrichment with ohnologues collapsed by their mean Wald statistic;
#   2. PRJNA852873 without sample A25 (excluded by the authors as an outlier);
#   3. E-MTAB-8276 seawater response on each sampling day separately;
#   4. GSE179972 with all 30 runs, including the four with a liver profile (D-013);
#   5. E-MTAB-8855 without S44, the most extreme site C sample (D-016);
#   6. PRJNA852873 with sex as a covariate (all RAS controls are male; D-017);
#   7. GSE166760 lesion vs distal, paired within fish (D-018);
#   8. PRJNA1116796 peptide effects within fish, a secondary analysis (D-019);
#   9. PRJNA852873 poly I:C response within each rearing origin, with that origin's tanks as
#      blocks (D-027).
# It also writes the tissue-identity check of every analysed dataset (D-013).
# The depth check (6 M spots vs full depth) is run separately: python -m sgr.depth_check.
#
# Usage: workflow/run_sensitivity.sh [--local-config FILE]
set -uo pipefail
cd "$(dirname "$0")/.."
SNAKEMAKE=${SNAKEMAKE:-snakemake}
LOCAL=()
if [[ "${1:-}" == "--local-config" ]]; then LOCAL=(--configfile config/config.yaml "$2"); fi
DATASETS=(E-MTAB-8855 PRJNA1244153 GSE179972 GSE166760 PRJNA816922 E-MTAB-8276 PRJNA852873 PRJNA1116796 PRJNA552604)
TARGETS=(results/de/PRJNA852873_noA25/de_summary.tsv
         results/enrichment/PRJNA852873_noA25/ortholog_mapping_by_contrast.tsv
         results/de/E-MTAB-8276_byday/de_summary.tsv
         results/enrichment/E-MTAB-8276_byday/ortholog_mapping_by_contrast.tsv
         results/de/GSE179972_all30/de_summary.tsv
         results/enrichment/GSE179972_all30/ortholog_mapping_by_contrast.tsv
         results/de/E-MTAB-8855_noS44/de_summary.tsv
         results/enrichment/E-MTAB-8855_noS44/ortholog_mapping_by_contrast.tsv
         results/de/PRJNA852873_sex/de_summary.tsv
         results/enrichment/PRJNA852873_sex/ortholog_mapping_by_contrast.tsv
         results/de/GSE166760_paired/de_summary.tsv
         results/enrichment/GSE166760_paired/ortholog_mapping_by_contrast.tsv
         results/de/PRJNA1116796_peptides/de_summary.tsv
         results/enrichment/PRJNA1116796_peptides/ortholog_mapping_by_contrast.tsv
         results/de/PRJNA852873_RAS/de_summary.tsv
         results/de/PRJNA852873_LOCH/de_summary.tsv)
for aid in "${DATASETS[@]}"; do
  TARGETS+=("results/enrichment_mean_collapse/$aid/ortholog_mapping_by_contrast.tsv"
            "results/qc/$aid/tissue_identity.tsv")
done
"$SNAKEMAKE" "${TARGETS[@]}" -s workflow/Snakefile --cores 4 --rerun-incomplete --keep-going \
  --rerun-triggers mtime "${LOCAL[@]}"
