#!/usr/bin/env bash
# Ss4R ohnologue pairs and their responses (DECISIONS.md D-024).
#
#   download      RefSeq feature tables and proteins of salmon (fSalSal1) and northern pike
#   map           longest protein per gene, DIAMOND all-against-all, MCScanX, Ss4R pairs
#   separability  simulate reads from one copy at a time, quantify with the phase-1 Salmon
#                 index, and record how many reads go to the other copy
#   responses     co-response across the phase-1 contrasts and reproducibility of copy
#                 differences between independent studies
#
# Needs work/reference/salmon_index_k31 and work/genotype/ref/one_per_gene.fa (built by
# workflow/run_staged.sh and workflow/run_genotypes.sh reference).
# Usage: BIO=<dir of diamond, salmon> GENO=<dir of MCScanX> PY=<python> workflow/run_ohnologues.sh [STEP ...]
set -euo pipefail
cd "$(dirname "$0")/.."
BIO=${BIO:-} ; GENO=${GENO:-} ; PY=${PY:-python}
B="${BIO:+$BIO/}" ; G="${GENO:+$GENO/}"
N=work/reference/ncbi ; W=work/ohnologues ; R=results/ohnologues
SALMON_ASM=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/965/601/325/GCF_965601325.2_fSalSal1
PIKE_ASM=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/011/004/845/GCF_011004845.1_fEsoLuc1.pri
M8="6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"
STEPS=("$@")
[[ ${#STEPS[@]} -eq 0 ]] && STEPS=(download map separability responses)
mkdir -p $N $W $R

get() {  # get URL FILE: download once
  [[ -s $2 ]] || curl -sS --fail --retry 4 --retry-delay 2 -o "$2" "$1"
}

step_download() {
  get $SALMON_ASM/GCF_965601325.2_fSalSal1_feature_table.txt.gz $N/fSalSal1_feature_table.txt.gz
  get $SALMON_ASM/GCF_965601325.2_fSalSal1_protein.faa.gz $N/fSalSal1_protein.faa.gz
  get $SALMON_ASM/GCF_965601325.2_fSalSal1_rna.fna.gz $N/fSalSal1_rna.fna.gz
  get $PIKE_ASM/GCF_011004845.1_fEsoLuc1.pri_feature_table.txt.gz $N/fEsoLuc1_feature_table.txt.gz
  get $PIKE_ASM/GCF_011004845.1_fEsoLuc1.pri_protein.faa.gz $N/fEsoLuc1_protein.faa.gz
  ( cd $N && md5sum fSalSal1_feature_table.txt.gz fSalSal1_protein.faa.gz fSalSal1_rna.fna.gz \
      fEsoLuc1_feature_table.txt.gz fEsoLuc1_protein.faa.gz ) \
    | awk 'BEGIN {print "md5\tfile"} {print $1 "\t" $2}' > data/reference/ncbi_files.tsv
}

step_map() {
  PYTHONPATH=src "$PY" -m sgr.ohnologues prepare --salmon-features $N/fSalSal1_feature_table.txt.gz \
    --salmon-proteins $N/fSalSal1_protein.faa.gz --pike-features $N/fEsoLuc1_feature_table.txt.gz \
    --pike-proteins $N/fEsoLuc1_protein.faa.gz --out-dir $W
  "${B}diamond" makedb --in $W/salmon.faa -d $W/salmon --quiet
  "${B}diamond" makedb --in $W/pike.faa -d $W/pike --quiet
  "${B}diamond" blastp -q $W/salmon.faa -d $W/salmon --sensitive -e 1e-10 -k 25 -p 4 --quiet \
    --outfmt $M8 -o $W/salmon_self.m8
  "${B}diamond" blastp -q $W/salmon.faa -d $W/pike --sensitive -e 1e-10 -k 5 -p 4 --quiet \
    --outfmt $M8 -o $W/salmon_pike.m8
  PYTHONPATH=src "$PY" -m sgr.ohnologues mcscanx-input --genes $W/salmon_genes.tsv \
    --self-hits $W/salmon_self.m8 --prefix $W/ss
  "${G}MCScanX" $W/ss > $W/mcscanx.log 2>&1
  PYTHONPATH=src "$PY" -m sgr.ohnologues pairs --genes $W/salmon_genes.tsv --self-hits $W/salmon_self.m8 \
    --pike-hits $W/salmon_pike.m8 --collinearity $W/ss.collinearity --out-dir $R
}

step_separability() {
  PYTHONPATH=src "$PY" -m sgr.ohnologues simulate --pairs $R/ss4r_pairs.tsv.gz \
    --transcripts work/genotype/ref/one_per_gene.fa --genes work/genotype/ref/one_per_gene.tsv \
    --out-dir $W/sim
  for design in se101 tag101 pe150; do
    for side in a b; do
      if [[ $design == pe150 ]]; then reads=(-1 $W/sim/$design.$side.1.fq -2 $W/sim/$design.$side.2.fq)
      else reads=(-r $W/sim/$design.$side.1.fq); fi
      "${B}salmon" quant -i work/reference/salmon_index_k31 -l A "${reads[@]}" -p 4 \
        -o $W/quant/$design.$side > $W/quant_$design.$side.log 2>&1
    done
  done
  rm -rf $W/sim
  PYTHONPATH=src "$PY" -m sgr.ohnologues separability --pairs $R/ss4r_pairs.tsv.gz \
    --tx2gene work/reference/Salmo_salar_refseq_rna.tx2gene.tsv --quant-dir $W/quant \
    --out $R/separability.tsv.gz
}

step_responses() {
  PYTHONPATH=src "$PY" -m sgr.ohnologues responses --pairs $R/ss4r_pairs.tsv.gz \
    --separability $R/separability.tsv.gz --synthesis config/synthesis.yaml --de-root results/de \
    --out-dir $R
}

for s in "${STEPS[@]}"; do
  echo "== $(date -u +%FT%TZ) start $s"
  "step_$s"
  echo "== $(date -u +%FT%TZ) end $s"
done
