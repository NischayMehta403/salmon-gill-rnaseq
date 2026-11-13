#!/usr/bin/env bash
# Run the workflow one dataset at a time, so results arrive incrementally. Safe to re-run:
# Snakemake skips finished jobs and --rerun-incomplete repairs interrupted ones.
# --rerun-triggers mtime: only file timestamps decide reruns, so editing a rule's code
# (e.g. a logging change) does not re-quantify finished runs.
#
# Usage: workflow/run_staged.sh [--local-config FILE] [DATASET_ID ...]
#   FILE (optional) is a YAML with machine-specific settings, e.g. the bin: paths of the
#   four environments; see config/config.yaml.
set -uo pipefail
cd "$(dirname "$0")/.."
LOCAL=()
if [[ "${1:-}" == "--local-config" ]]; then LOCAL=(--configfile config/config.yaml "$2"); shift 2; fi
SNAKEMAKE=${SNAKEMAKE:-snakemake}
DATASETS=("$@")
[[ ${#DATASETS[@]} -eq 0 ]] && DATASETS=(GSE179972 PRJNA816922 E-MTAB-8276 E-MTAB-8855 PRJNA1244153 PRJNA852873 GSE166760 PRJNA1116796 PRJNA552604)
for aid in "${DATASETS[@]}"; do
  echo "== $(date -u +%FT%TZ) start $aid"
  # Targets come first: --configfile takes a variable number of values.
  "$SNAKEMAKE" "results/qc/$aid/qc_summary.tsv" "results/de/$aid/de_summary.tsv" \
    "results/enrichment/$aid/ortholog_mapping_by_contrast.tsv" \
    -s workflow/Snakefile --cores 4 --rerun-incomplete --keep-going --rerun-triggers mtime "${LOCAL[@]}"
  status=$?
  echo "== $(date -u +%FT%TZ) end $aid (exit $status)"
done
