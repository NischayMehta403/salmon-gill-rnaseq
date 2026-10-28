#!/usr/bin/env bash
# Quantify one run: SRA archive (or local FASTQ) -> fastp -> Salmon.
#
# Reads are streamed out of the .sra archive with fastq-dump (interleaved for paired-end),
# trimmed and quality-filtered by fastp into *uncompressed* temporary files (gzip writing
# was the bottleneck at ~40k pairs/s), quantified with Salmon, and the temporary files
# are deleted. FIFOs are deliberately not used: Salmon 2.x reads a large block of mate 1
# before opening mate 2, which deadlocks with writers that open both outputs up front.
#
# Usage: quantify_run.sh --input <run.sra | r1.fq[.gz]> [--input2 r2.fq[.gz]] --layout PAIRED|SINGLE
#        --max-spots N (0 = all) --index DIR --out DIR --fastp-json F --fastp-html F
#        --threads N --tmp DIR [--bin DIR] [--salmon-extra "..."] [--delete-input]
#
# --delete-input removes a local .sra archive as soon as its reads have been extracted, so
# only the temporary FASTQ occupies disk while Salmon runs.
set -euo pipefail

INPUT2="" ; BIN="" ; DELETE_INPUT=0 ; SALMON_EXTRA="--gcBias --seqBias" ; MAX_SPOTS=0 ; THREADS=4
while [[ $# -gt 0 ]]; do
  case "$1" in
    --input) INPUT="$2"; shift 2;;
    --input2) INPUT2="$2"; shift 2;;
    --layout) LAYOUT="$2"; shift 2;;
    --max-spots) MAX_SPOTS="$2"; shift 2;;
    --index) INDEX="$2"; shift 2;;
    --out) OUT="$2"; shift 2;;
    --fastp-json) FJSON="$2"; shift 2;;
    --fastp-html) FHTML="$2"; shift 2;;
    --threads) THREADS="$2"; shift 2;;
    --tmp) TMP="$2"; shift 2;;
    --bin) BIN="$2"; shift 2;;
    --salmon-extra) SALMON_EXTRA="$2"; shift 2;;
    --delete-input) DELETE_INPUT=1; shift;;
    *) echo "unknown argument $1" >&2; exit 2;;
  esac
done
P="${BIN:+$BIN/}"
mkdir -p "$TMP" "$(dirname "$FJSON")" "$(dirname "$OUT")"
trap 'rm -rf "$TMP"' EXIT

# Emit reads to stdout: interleaved pairs for PAIRED, plain reads for SINGLE.
emit_reads() {
  if [[ "$INPUT" == *.sra || "$INPUT" == http* ]]; then
    local lim=()
    [[ "$MAX_SPOTS" != "0" ]] && lim=(-X "$MAX_SPOTS")
    if [[ "$LAYOUT" == "PAIRED" ]]; then
      "${P}fastq-dump" --split-spot -Z --skip-technical "${lim[@]}" "$INPUT"
    else
      "${P}fastq-dump" -Z --skip-technical "${lim[@]}" "$INPUT"
    fi
  else
    # Local FASTQ input (used by the synthetic end-to-end test).
    local cat1=cat; [[ "$INPUT" == *.gz ]] && cat1="gzip -dc"
    if [[ "$LAYOUT" == "PAIRED" ]]; then
      paste <($cat1 "$INPUT" | paste - - - -) <($cat1 "$INPUT2" | paste - - - -) | tr '\t' '\n'
    else
      $cat1 "$INPUT"
    fi
  fi
}

if [[ "$LAYOUT" == "PAIRED" ]]; then
  emit_reads | "${P}fastp" --stdin --interleaved_in -o "$TMP/r1.fq" -O "$TMP/r2.fq" \
      -w "$THREADS" -j "$FJSON" -h "$FHTML" 2> "$TMP/fastp.log"
  [[ "$DELETE_INPUT" == 1 && "$INPUT" == *.sra ]] && rm -f "$INPUT"
  # shellcheck disable=SC2086
  "${P}salmon" quant -i "$INDEX" -l A -1 "$TMP/r1.fq" -2 "$TMP/r2.fq" -p "$THREADS" \
      $SALMON_EXTRA -o "$OUT" > "$TMP/salmon.log" 2>&1
else
  emit_reads | "${P}fastp" --stdin -o "$TMP/r.fq" -w "$THREADS" -j "$FJSON" -h "$FHTML" \
      2> "$TMP/fastp.log"
  [[ "$DELETE_INPUT" == 1 && "$INPUT" == *.sra ]] && rm -f "$INPUT"
  # shellcheck disable=SC2086
  "${P}salmon" quant -i "$INDEX" -l A -r "$TMP/r.fq" -p "$THREADS" $SALMON_EXTRA \
      -o "$OUT" > "$TMP/salmon.log" 2>&1
fi
cp "$TMP/fastp.log" "$OUT/fastp.log"
cp "$TMP/salmon.log" "$OUT/salmon_stdout.log"
test -s "$OUT/quant.sf"
