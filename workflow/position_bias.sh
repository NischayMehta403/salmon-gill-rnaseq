#!/usr/bin/env bash
# Read-position check (DECISIONS.md D-015). For the first run of each analysed dataset, the
# first 300,000 spots are streamed from the AWS open-data mirror and mapped with Salmon
# --writeMappings. src/sgr/position_bias.py then records where reads start along
# transcripts: 3'-end (tag) protocols need gene counts without a length offset.
# Results: results/qc/position_bias.tsv (one row per run).
#
# Usage: BIO=<dir with fastq-dump and salmon>/ PY=<python> workflow/position_bias.sh
set -euo pipefail
cd "$(dirname "$0")/.."
BIO=${BIO:-}
PY=${PY:-python}
SPOTS=${SPOTS:-300000}
INDEX=work/reference/salmon_index_k31
OUT=results/qc/position_bias
mkdir -p "$OUT"
for ds in E-MTAB-8855 PRJNA1244153 GSE179972 GSE166760 PRJNA816922 E-MTAB-8276 PRJNA852873 PRJNA1116796; do
  sheet=data/curated/sample_sheets/$ds.tsv
  run=$(awk -F'\t' 'NR == 2 {print $2}' "$sheet")
  layout=$(awk -F'\t' 'NR == 2 {print $4}' "$sheet")
  if [[ -s "$OUT/$run.tsv" ]]; then continue; fi
  tmp=work/tmp/position_bias/$run
  rm -rf "$tmp"
  mkdir -p "$tmp"
  url=https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run
  if [[ $layout == PAIRED ]]; then
    "${BIO}fastq-dump" --split-files -X "$SPOTS" --skip-technical -O "$tmp" "$url" > /dev/null
    reads=(-1 "$tmp/${run}_1.fastq" -2 "$tmp/${run}_2.fastq")
  else
    "${BIO}fastq-dump" -X "$SPOTS" --skip-technical -O "$tmp" "$url" > /dev/null
    reads=(-r "$tmp/$run.fastq")
  fi
  "${BIO}salmon" quant -i "$INDEX" -l A "${reads[@]}" -p 2 --writeMappings="$tmp/map.sam" \
    -o "$tmp/quant" > "$tmp/salmon.log" 2>&1
  PYTHONPATH=src "$PY" -m sgr.position_bias --sam "$tmp/map.sam" --dataset "$ds" --run "$run" \
    --out "$OUT/$run.tsv"
  rm -rf "$tmp"
done
"$PY" -c "import glob, pandas as pd
pd.concat(pd.read_csv(f, sep='\t') for f in sorted(glob.glob('$OUT/*.tsv'))).to_csv(
    'results/qc/position_bias.tsv', sep='\t', index=False)"
