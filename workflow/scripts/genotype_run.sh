#!/usr/bin/env bash
# Allele counts for one run (DECISIONS.md D-023).
#
# The first N spots are streamed from the AWS open-data mirror, trimmed with fastp and aligned
# with bwa-mem2 to one transcript per gene plus the mitochondrial genome. Only primary
# alignments with MAPQ >= 30 on the target genes and the mitochondrial genome are kept.
# Outputs, in --out:
#   <run>.mito.tsv    reference and alternative read depths at every mitochondrial position
#   <run>.sites.tsv   read depths at the candidate sites (only with --sites)
#   <run>.stats.tsv   read and alignment counts, wall time
#   <run>.bam         the filtered alignments (only with --keep-bam; discovery panel)
#
# Usage: genotype_run.sh --run ACC --layout PAIRED|SINGLE --spots N --ref FASTA --regions BED
#          --out DIR --tmp DIR [--sites FILE.tsv.gz] [--keep-bam] [--threads N]
#          [--bio DIR] [--geno DIR] [--input FILE.sra] [--from-bam FILE.bam]
#
# --from-bam re-uses the alignments of a discovery-panel run instead of aligning again.
set -euo pipefail

THREADS=2 ; SITES="" ; KEEP_BAM=0 ; BIO="" ; GENO="" ; INPUT="" ; FROM_BAM=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --run) RUN="$2"; shift 2;;
    --layout) LAYOUT="$2"; shift 2;;
    --spots) SPOTS="$2"; shift 2;;
    --ref) REF="$2"; shift 2;;
    --regions) REGIONS="$2"; shift 2;;
    --out) OUT="$2"; shift 2;;
    --tmp) TMP="$2"; shift 2;;
    --sites) SITES="$2"; shift 2;;
    --keep-bam) KEEP_BAM=1; shift;;
    --threads) THREADS="$2"; shift 2;;
    --bio) BIO="$2"; shift 2;;
    --geno) GENO="$2"; shift 2;;
    --input) INPUT="$2"; shift 2;;
    --from-bam) FROM_BAM="$2"; shift 2;;
    *) echo "unknown argument $1" >&2; exit 2;;
  esac
done
B="${BIO:+$BIO/}" ; G="${GENO:+$GENO/}"
[[ -z "$INPUT" ]] && INPUT="https://sra-pub-run-odp.s3.amazonaws.com/sra/$RUN/$RUN"
mkdir -p "$OUT" "$TMP"
trap 'rm -rf "$TMP"' EXIT
start=$(date +%s)

if [[ -n "$FROM_BAM" ]]; then
  cp "$FROM_BAM" "$TMP/$RUN.bam" ; cp "$FROM_BAM.bai" "$TMP/$RUN.bam.bai"
  reads_in=NA
else
  if [[ "$LAYOUT" == "PAIRED" ]]; then
    "${B}fastq-dump" --split-spot -Z --skip-technical -X "$SPOTS" "$INPUT" 2> "$TMP/dump.log" \
      | "${B}fastp" --stdin --interleaved_in -o "$TMP/r1.fq" -O "$TMP/r2.fq" -w "$THREADS" \
          -j "$TMP/fastp.json" -h /dev/null 2> "$TMP/fastp.log"
    reads=("$TMP/r1.fq" "$TMP/r2.fq")
  else
    "${B}fastq-dump" -Z --skip-technical -X "$SPOTS" "$INPUT" 2> "$TMP/dump.log" \
      | "${B}fastp" --stdin -o "$TMP/r.fq" -w "$THREADS" -j "$TMP/fastp.json" -h /dev/null \
          2> "$TMP/fastp.log"
    reads=("$TMP/r.fq")
  fi
  reads_in=$(grep -m1 -A1 '"after_filtering"' "$TMP/fastp.json" | grep -o '[0-9]\+' | head -1)

  # 0x904: unmapped, secondary and supplementary alignments are dropped.
  "${G}bwa-mem2" mem -t "$THREADS" -v 1 "$REF" "${reads[@]}" 2> "$TMP/bwa.log" \
    | "${G}samtools" view -u -q 30 -F 0x904 -L "$REGIONS" - \
    | "${G}samtools" sort -@ 1 -m 600M -T "$TMP/sort" -o "$TMP/$RUN.bam" -
  "${G}samtools" index "$TMP/$RUN.bam"
fi
kept=$("${G}samtools" view -c "$TMP/$RUN.bam")
mito=$("${G}samtools" view -c "$TMP/$RUN.bam" NC_001960.1)

# Mitochondrial genome: depths of every allele at every position (depth capped at 2,000).
"${G}bcftools" mpileup -f "$REF" -r NC_001960.1 -I -q 30 -Q 20 -d 2000 -a AD -Ou "$TMP/$RUN.bam" \
    2> /dev/null \
  | "${G}bcftools" query -f '%POS\t%REF\t%ALT[\t%AD]\n' > "$OUT/$RUN.mito.tsv"

if [[ -n "$SITES" ]]; then
  "${G}bcftools" mpileup -f "$REF" -T "$SITES" -I -q 30 -Q 20 -d 5000 -a AD -Ou "$TMP/$RUN.bam" \
      2> /dev/null \
    | "${G}bcftools" query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' > "$OUT/$RUN.sites.tsv"
fi
if [[ "$KEEP_BAM" == 1 ]]; then
  mv "$TMP/$RUN.bam" "$OUT/$RUN.bam"
  mv "$TMP/$RUN.bam.bai" "$OUT/$RUN.bam.bai"
fi
printf 'run\treads_after_fastp\talignments_kept\tmito_alignments\tseconds\n%s\t%s\t%s\t%s\t%s\n' \
  "$RUN" "$reads_in" "$kept" "$mito" "$(( $(date +%s) - start ))" > "$OUT/$RUN.stats.tsv"
