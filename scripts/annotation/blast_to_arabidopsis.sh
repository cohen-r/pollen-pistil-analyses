#!/usr/bin/env bash
###############################################################################
# BLASTp of each maternal species' proteome against Arabidopsis thaliana
# (Araport11 proteins), used for GO annotation of DEGs and WGCNA modules.
#
#   bash scripts/annotation/blast_to_arabidopsis.sh            # both species
#   bash scripts/annotation/blast_to_arabidopsis.sh pedicularis
#
# Output: results/annotation/<species>_vs_athal_blastp.tsv
#   (outfmt 6: qseqid sseqid pident length evalue bitscore)
# A full proteome takes a few hours with 8 threads; finished species are skipped.
###############################################################################
set -euo pipefail

THREADS=${THREADS:-8}
EVALUE=1e-5
MAX_TARGETS=10
DB_DIR="results/annotation/blastdb"
OUT_DIR="results/annotation"
mkdir -p "$DB_DIR" "$OUT_DIR"

declare -A PROTEOME=(
  [pedicularis]="data/annotation/Pgroenlandica_proteins.fa.gz"
  [mimulus]="data/annotation/Mguttatus_proteins.fa.gz"
)
SPECIES=("$@")
[[ ${#SPECIES[@]} -eq 0 ]] && SPECIES=(pedicularis mimulus)

if [[ ! -s "$DB_DIR/athal_prot_db.pin" ]]; then
  echo "Building Arabidopsis protein database"
  gunzip -c data/annotation/Athaliana_447_Araport11.protein.fa.gz > "$DB_DIR/athal_proteins.fa"
  makeblastdb -in "$DB_DIR/athal_proteins.fa" -dbtype prot -out "$DB_DIR/athal_prot_db" > /dev/null
fi

for sp in "${SPECIES[@]}"; do
  out="$OUT_DIR/${sp}_vs_athal_blastp.tsv"
  if [[ -s "$out" ]]; then echo "$sp: $out already exists"; continue; fi
  echo "BLASTp: $sp"
  gunzip -c "${PROTEOME[$sp]}" > "$DB_DIR/${sp}_query.fa"
  blastp -query "$DB_DIR/${sp}_query.fa" -db "$DB_DIR/athal_prot_db" \
    -evalue "$EVALUE" -max_target_seqs "$MAX_TARGETS" -num_threads "$THREADS" \
    -outfmt "6 qseqid sseqid pident length evalue bitscore" -out "$out.tmp"
  mv "$out.tmp" "$out"
  rm "$DB_DIR/${sp}_query.fa"
done
