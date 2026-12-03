#!/usr/bin/env bash
# Which fish is mixed into the library F558G? (DECISIONS.md D-032)
#
# Counts alleles at the candidate sites for the first 3 M spots of the other PRJNA552604 runs
# (F493G already has 6 M spots from D-029), then scores each fish as the second fish in
# F558G. Run after workflow/run_mixture_check.sh, whose reference and counts it re-uses.
#
# Usage: BIO=<dir of fastq-dump, fastp> GENO=<dir of bwa-mem2, samtools, bcftools>
#          PY=<python of sgr-py> [THREADS=4] workflow/run_mixture_source.sh [count] [identify]
set -euo pipefail
cd "$(dirname "$0")/.."
BIO=${BIO:-} ; GENO=${GENO:-} ; PY=${PY:-python} ; THREADS=${THREADS:-4}
W=work/mixture
REF=$W/ref/one_per_gene.fa
SPOTS=3000000
STEPS=("$@")
[[ ${#STEPS[@]} -eq 0 ]] && STEPS=(count identify)
# the other PRJNA552604 runs, without F468G (SRR9642658), F558G (SRR9642629) and F493G (SRR9642652)
RUNS=$(awk -F'\t' 'NR > 1 && $2 != "SRR9642658" && $2 != "SRR9642629" && $2 != "SRR9642652" {print $2}' \
  data/curated/sample_sheets/PRJNA552604.tsv)
mkdir -p $W/candidates $W/logs results/genotype/mixture

for step in "${STEPS[@]}"; do
  if [[ $step == count ]]; then
    for run in $RUNS; do
      [[ -s $W/candidates/$run.stats.tsv ]] && continue
      workflow/scripts/genotype_run.sh --run "$run" --layout PAIRED --spots $SPOTS --ref $REF \
        --regions $W/ref/regions.bed --tmp "work/tmp/src_$run" --threads "$THREADS" --bio "$BIO" \
        --geno "$GENO" --out $W/candidates --sites $W/sites.pos.tsv.gz > "$W/logs/$run.candidate.log" 2>&1
    done
    "$PY" -c "import glob, pandas as pd
pd.concat(pd.read_csv(f, sep='\t') for f in sorted(glob.glob('$W/candidates/*.stats.tsv'))).to_csv(
    'results/genotype/mixture/candidate_run_stats.tsv', sep='\t', index=False)"
  elif [[ $step == identify ]]; then
    cands=()
    for run in $RUNS; do cands+=("$run=$W/candidates/$run.sites.tsv"); done
    cands+=("SRR9642652=$W/counts/SRR9642652.sites.tsv")
    PYTHONPATH=src "$PY" -m sgr.mixture identify --sites results/genotype/candidate_sites.tsv.gz \
      --site-table results/genotype/sites.tsv.gz --x $W/counts/SRR9642658.sites.tsv \
      --y $W/counts/SRR9642629.sites.tsv --candidates "${cands[@]}" \
      --positive-control $W/counts/SRR9642652.sites.tsv --positive-control-name SRR9642652 \
      --negative-control $W/counts/SRR15110213.sites.tsv \
      --sheet data/curated/sample_sheets/PRJNA552604.tsv --out-dir results/genotype/mixture
  fi
done
