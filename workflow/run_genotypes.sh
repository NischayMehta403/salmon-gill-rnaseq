#!/usr/bin/env bash
# Genetic provenance and sample identity from the reads (DECISIONS.md D-023).
#
#   reference  one transcript per gene plus the mitochondrial genome; target genes; index
#   runlist    spots per run (300 Mb of sequence in the panel, 150 Mb elsewhere)
#   panel      align the discovery panel (first four runs of each dataset), keep alignments
#   discover   call candidate SNPs jointly on the panel
#   count      allele counts at the candidate sites, and along the mitochondrial genome,
#              for every run
#   analyse    genotypes, lineage PCA, ancestry index, kinship, mitochondrial clades, and the
#              sensitivity analyses on dataset-specific site sets (D-023, deviations)
#
# Safe to re-run: finished runs are skipped. Steps can be named to run a subset.
# Usage: BIO=<dir of fastq-dump, fastp> GENO=<dir of bwa-mem2, samtools, bcftools> PY=<python>
#          [JOBS=2] [THREADS=2] workflow/run_genotypes.sh [STEP ...]
set -uo pipefail
cd "$(dirname "$0")/.."
BIO=${BIO:-} ; GENO=${GENO:-} ; PY=${PY:-python}
JOBS=${JOBS:-2} ; THREADS=${THREADS:-2}
G="${GENO:+$GENO/}"
DATASETS=(PRJNA1116796 GSE166760 PRJNA1244153 PRJNA816922 E-MTAB-8276 E-MTAB-8855 GSE179972 PRJNA852873 PRJNA552604)
# Target genes are defined on the eight phase-1 datasets (D-023).
TPM_DATASETS=(E-MTAB-8855 PRJNA1244153 GSE179972 GSE166760 PRJNA816922 E-MTAB-8276 PRJNA852873 PRJNA1116796)
W=work/genotype
REF=$W/ref/one_per_gene.fa
MITO_FA=work/reference/ncbi/NC_001960.1.fa
STEPS=("$@")
[[ ${#STEPS[@]} -eq 0 ]] && STEPS=(reference runlist panel discover count analyse)
mkdir -p "$W/panel" "$W/counts" "$W/logs" results/genotype

step_reference() {
  if [[ ! -s $MITO_FA ]]; then
    mkdir -p "$(dirname $MITO_FA)"
    curl -sS --fail --retry 4 -o $MITO_FA \
      "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_001960.1&rettype=fasta&retmode=text"
  fi
  if [[ ! -s $W/ref/reference.json ]]; then
    tpm=() ; for d in "${TPM_DATASETS[@]}"; do tpm+=("$d=results/de/$d/gene_tpm.tsv.gz"); done
    PYTHONPATH=src "$PY" -m sgr.genotype reference --tx2gene work/reference/Salmo_salar_refseq_rna.tx2gene.tsv \
      --fasta work/reference/Salmo_salar_refseq_rna.fa --mito $MITO_FA --tpm "${tpm[@]}" --out-dir $W/ref
  fi
  [[ -s $REF.bwt.2bit.64 ]] || "${G}bwa-mem2" index $REF
  [[ -s $REF.fai ]] || "${G}samtools" faidx $REF
}

step_runlist() {
  sheets=() ; for d in "${DATASETS[@]}"; do sheets+=("$d=data/curated/sample_sheets/$d.tsv"); done
  # 300 Mb per run in the discovery panel, 150 Mb per run elsewhere (D-023, deviations).
  PYTHONPATH=src "$PY" -m sgr.genotype runlist --sheets "${sheets[@]}" --target-bases 3e8 \
    --other-bases 1.5e8 --panel-size 4 --out results/genotype/run_list.tsv
}

# One run. Arguments: run layout spots mode (panel | count).
one_run() {
  local run=$1 layout=$2 spots=$3 mode=$4
  local common=(--run "$run" --layout "$layout" --spots "$spots" --ref "$REF"
                --regions "$W/ref/regions.bed" --tmp "work/tmp/geno_$run" --threads "$THREADS"
                --bio "$BIO" --geno "$GENO")
  if [[ $mode == panel ]]; then
    [[ -s $W/panel/$run.bam.bai ]] && return 0
    workflow/scripts/genotype_run.sh "${common[@]}" --out "$W/panel" --keep-bam > "$W/logs/$run.panel.log" 2>&1
  else
    [[ -s $W/counts/$run.stats.tsv ]] && return 0
    local extra=()
    [[ -s $W/panel/$run.bam.bai ]] && extra=(--from-bam "$W/panel/$run.bam")
    workflow/scripts/genotype_run.sh "${common[@]}" --out "$W/counts" --sites "$W/sites.pos.tsv.gz" \
      "${extra[@]}" > "$W/logs/$run.count.log" 2>&1
  fi || echo "FAILED $run ($mode)" >&2
}
export -f one_run
export REF W THREADS BIO GENO

step_panel() {
  awk -F'\t' 'NR > 1 && $7 == 1 {print $3, $4, $6, "panel"}' results/genotype/run_list.tsv \
    | xargs -P "$JOBS" -L 1 bash -c 'one_run "$@"' _
}

step_discover() {
  ls $W/panel/*.bam > $W/panel.bamlist
  # Four chunks of target transcripts with about equal total length, called in parallel.
  awk -v n=4 '{len[NR] = $3; line[NR] = $0; total += $3}
       END {c = 1; for (i = 1; i <= NR; i++) {print line[i] > ("'$W'/targets.chunk" c ".bed");
            acc += len[i]; if (acc > c * total / n && c < n) c++}}' $W/ref/targets.bed
  for c in 1 2 3 4; do
    ( "${G}bcftools" mpileup -f $REF -R $W/targets.chunk$c.bed -b $W/panel.bamlist -q 30 -Q 20 -d 500 \
          -a AD -Ou 2> $W/logs/discover.$c.log \
        | "${G}bcftools" call -mv -Ou 2>> $W/logs/discover.$c.log \
        | "${G}bcftools" filter -g 5 -Ou \
        | "${G}bcftools" view -f PASS,. -v snps -m2 -M2 -i 'QUAL>=50' -Oz -o $W/panel.chunk$c.vcf.gz ) &
  done
  wait
  for c in 1 2 3 4; do "${G}bcftools" query -f '%CHROM\t%POS\t%REF\t%ALT\n' $W/panel.chunk$c.vcf.gz; done \
    | sort -k1,1 -k2,2n > results/genotype/candidate_sites.tsv
  cut -f1,2 results/genotype/candidate_sites.tsv | "${G}bgzip" -c > $W/sites.pos.tsv.gz
  "${G}tabix" -f -s1 -b2 -e2 $W/sites.pos.tsv.gz
  gzip -9 -n -f results/genotype/candidate_sites.tsv
  echo "candidate sites: $(zcat results/genotype/candidate_sites.tsv.gz | wc -l)"
}

step_count() {
  # Panel runs first (their alignments exist), then the rest in the order of DATASETS.
  awk -F'\t' 'NR > 1 {print $7, NR, $3, $4, $6}' results/genotype/run_list.tsv | sort -k1,1nr -k2,2n \
    | awk '{print $3, $4, $5, "count"}' | xargs -P "$JOBS" -L 1 bash -c 'one_run "$@"' _
  "$PY" -c "import glob, pandas as pd
pd.concat(pd.read_csv(f, sep='\t') for f in sorted(glob.glob('$W/counts/*.stats.tsv'))).to_csv(
    'results/genotype/run_stats.tsv', sep='\t', index=False)"
}

step_analyse() {
  PYTHONPATH=src "$PY" -m sgr.genotype analyse --runs results/genotype/run_list.tsv \
    --sites results/genotype/candidate_sites.tsv.gz --counts-dir $W/counts \
    --sheet-dir data/curated/sample_sheets --reference-json $W/ref/reference.json \
    --out-dir results/genotype --tpm-dir results/de \
    --synthesis config/synthesis.yaml
}

for s in "${STEPS[@]}"; do
  echo "== $(date -u +%FT%TZ) start $s"
  "step_$s"
  echo "== $(date -u +%FT%TZ) end $s (exit $?)"
done
