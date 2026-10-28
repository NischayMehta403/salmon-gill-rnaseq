#!/usr/bin/env bash
# Post-processing after workflow/run_staged.sh (and optionally run_sensitivity.sh):
# orthology table copy, cross-study synthesis, replication checks, dataset summary, depth
# check, per-dataset reports and results figures. Every step reads committed results or
# work/ outputs only.
#
# Usage: PY=/path/to/envs/sgr-py/bin/python workflow/collect_results.sh
set -euo pipefail
cd "$(dirname "$0")/.."
PY=${PY:-python}
export PYTHONPATH=src

if [[ -f work/reference/orthology/salmon_to_human.tsv ]]; then
  gzip -nc work/reference/orthology/salmon_to_human.tsv > results/tables/salmon_to_human_orthologs.tsv.gz
fi
"$PY" workflow/scripts/cross_study_synthesis.py
"$PY" -m sgr.replication
"$PY" -m sgr.dataset_summary
# Depth check (D-012): needs the full-depth benchmark in work/bench (see DECISIONS.md D-008).
if [[ -f work/bench/salmon_SRR15110210/quant.sf && -f work/salmon/SRR15110210/quant.sf ]]; then
  "$PY" -m sgr.depth_check --full work/bench/salmon_SRR15110210 --subset 6M_spots=work/salmon/SRR15110210 \
    --subset 2M_pairs=work/bench/q_sa_nobias --out results/qc/subsampling_sensitivity/SRR15110210
fi
for spec in config/analyses/*.yaml config/sensitivity/*.yaml; do
  id=$(basename "$spec" .yaml)
  if [[ -f "results/de/$id/de_summary.tsv" ]]; then
    "$PY" -m sgr.dataset_report --dataset "$id" --spec "$spec"
  fi
done
"$PY" -m sgr.result_figures
