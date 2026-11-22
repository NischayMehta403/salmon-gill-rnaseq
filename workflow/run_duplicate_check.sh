#!/usr/bin/env bash
# Effect on differential expression of runs that the genotypes show to be one fish
# (DECISIONS.md D-023, H-G3). Each fish of the group holding the duplicated pair is left out
# in turn; the variants are written to work/duplicate_check/ and compared with the primary
# analysis in results/genotype/duplicate_de_check.tsv. Run after workflow/run_genotypes.sh.
#
# Usage: R=<dir of Rscript> PY=<python> [JOBS=4] workflow/run_duplicate_check.sh
set -euo pipefail
cd "$(dirname "$0")/.."
R=${R:-} ; PY=${PY:-python} ; JOBS=${JOBS:-4}
RSCRIPT="${R:+$R/}Rscript"
OUT=results/genotype/duplicate_de_check.tsv
# analysis spec | group | the two runs of the pair (sample IDs), from results/genotype/flagged_pairs.tsv
CHECKS=("config/analyses/GSE179972.yaml|dpi=d00|d00_F4 d00_F5"
        "config/analyses/PRJNA552604.yaml|condition=susceptible|F468G F558G")
for c in "${CHECKS[@]}"; do
  IFS='|' read -r spec group flagged <<< "$c"
  PYTHONPATH=src "$PY" -m sgr.duplicate_check run --spec "$spec" --group "$group" --flagged $flagged \
    --rscript "$RSCRIPT" --jobs "$JOBS"
  PYTHONPATH=src "$PY" -m sgr.duplicate_check compare --spec "$spec" --group "$group" --flagged $flagged \
    --out "$OUT"
done
