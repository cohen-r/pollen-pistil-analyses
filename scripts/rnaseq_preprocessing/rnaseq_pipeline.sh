#!/usr/bin/env bash
###############################################################################
# RNA-seq preprocessing: raw reads -> gene-level count matrix
#
#   1. qc_raw       FastQC on raw reads
#   2. trim         Trim Galore: Illumina adapters + quality, then Nextera adapters
#   3. rrna         RiboDetector: remove ribosomal RNA reads
#   4. qc_filtered  FastQC on trimmed, rRNA-filtered reads
#   5. index        STAR genome index
#   6. align        STAR alignment (sorted BAM per sample)
#   7. count        featureCounts gene-level counts for all samples
#
# Usage (from the repository root):
#   bash scripts/rnaseq_preprocessing/rnaseq_pipeline.sh scripts/rnaseq_preprocessing/pedicularis.conf
#   bash scripts/rnaseq_preprocessing/rnaseq_pipeline.sh scripts/rnaseq_preprocessing/mimulus.conf align count
#
# With no step names, all steps run in order. Steps skip any sample whose
# output already exists, so an interrupted run can be restarted safely.
# Tools: see environment.yml (conda env create -f environment.yml).
###############################################################################
set -euo pipefail

if [[ $# -lt 1 ]]; then
  echo "Usage: bash $0 <species.conf> [step ...]" >&2
  exit 1
fi
CONF="$1"; shift
# shellcheck source=/dev/null
source "$CONF"

ALL_STEPS=(qc_raw trim rrna qc_filtered index align count)
STEPS=("$@")
[[ ${#STEPS[@]} -eq 0 ]] && STEPS=("${ALL_STEPS[@]}")

FASTQC_RAW="${OUT_DIR}/fastqc_raw"
TRIM1_DIR="${OUT_DIR}/trim_pass1_illumina"
TRIM_DIR="${OUT_DIR}/trimmed"
NORRNA_DIR="${OUT_DIR}/norrna"
FASTQC_FILT="${OUT_DIR}/fastqc_filtered"
ALIGN_DIR="${OUT_DIR}/star_alignments"
COUNT_DIR="${OUT_DIR}/featurecounts"
LOG_DIR="${OUT_DIR}/logs"
mkdir -p "$FASTQC_RAW" "$TRIM1_DIR" "$TRIM_DIR" "$NORRNA_DIR" "$FASTQC_FILT" \
         "$ALIGN_DIR" "$COUNT_DIR" "$LOG_DIR" "$STAR_INDEX_DIR"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

# Sample sheet: tab-separated, header line, columns sample_id  r1  r2
mapfile -t SAMPLES < <(awk -F'\t' 'NR > 1 && $1 != "" {print $1}' "$SAMPLESHEET")
r1_of() { awk -F'\t' -v s="$1" 'NR > 1 && $1 == s {print $2}' "$SAMPLESHEET"; }
r2_of() { awk -F'\t' -v s="$1" 'NR > 1 && $1 == s {print $3}' "$SAMPLESHEET"; }
log "Species: ${SPECIES} | ${#SAMPLES[@]} samples | steps: ${STEPS[*]}"

step_qc_raw() {
  for s in "${SAMPLES[@]}"; do
    log "FastQC (raw): $s"
    fastqc -t "$THREADS" -o "$FASTQC_RAW" "$(r1_of "$s")" "$(r2_of "$s")" \
      > "$LOG_DIR/${s}_fastqc_raw.log" 2>&1
  done
}

step_trim() {
  for s in "${SAMPLES[@]}"; do
    if [[ -s "$TRIM_DIR/${s}_val_1.fq.gz" ]]; then log "Trim: $s already done"; continue; fi
    log "Trim Galore pass 1 (Illumina adapters, quality < Q${TRIM_QUALITY}): $s"
    trim_galore --paired --illumina --quality "$TRIM_QUALITY" --cores "$TRIM_CORES" \
      --basename "$s" -o "$TRIM1_DIR" "$(r1_of "$s")" "$(r2_of "$s")" \
      > "$LOG_DIR/${s}_trim_pass1.log" 2>&1
    log "Trim Galore pass 2 (Nextera adapters): $s"
    trim_galore --paired --nextera --quality "$TRIM_QUALITY" --cores "$TRIM_CORES" \
      --basename "$s" -o "$TRIM_DIR" \
      "$TRIM1_DIR/${s}_val_1.fq.gz" "$TRIM1_DIR/${s}_val_2.fq.gz" \
      > "$LOG_DIR/${s}_trim_pass2.log" 2>&1
  done
}

step_rrna() {
  for s in "${SAMPLES[@]}"; do
    if [[ -s "$NORRNA_DIR/${s}_norrna_R1.fq.gz" ]]; then log "RiboDetector: $s already done"; continue; fi
    log "RiboDetector: $s"
    ribodetector_cpu -t "$THREADS" -l "$READ_LENGTH" \
      -i "$TRIM_DIR/${s}_val_1.fq.gz" "$TRIM_DIR/${s}_val_2.fq.gz" \
      -e rrna --chunk_size 256 \
      -o "$NORRNA_DIR/${s}_norrna_R1.fq.gz" "$NORRNA_DIR/${s}_norrna_R2.fq.gz" \
      > "$LOG_DIR/${s}_ribodetector.log" 2>&1
  done
}

step_qc_filtered() {
  for s in "${SAMPLES[@]}"; do
    log "FastQC (filtered): $s"
    fastqc -t "$THREADS" -o "$FASTQC_FILT" \
      "$NORRNA_DIR/${s}_norrna_R1.fq.gz" "$NORRNA_DIR/${s}_norrna_R2.fq.gz" \
      > "$LOG_DIR/${s}_fastqc_filtered.log" 2>&1
  done
}

step_index() {
  if [[ -s "$STAR_INDEX_DIR/SA" ]]; then log "STAR index already exists"; return; fi
  log "STAR genomeGenerate"
  # shellcheck disable=SC2086
  STAR --runThreadN "$THREADS" --runMode genomeGenerate \
    --genomeDir "$STAR_INDEX_DIR" \
    --genomeFastaFiles "$GENOME_FASTA" \
    --sjdbGTFfile "$STAR_ANNOTATION" $STAR_ANNOTATION_OPTS \
    --sjdbOverhang "$SJDB_OVERHANG" \
    --genomeSAindexNbases "$SA_INDEX_NBASES" \
    --outFileNamePrefix "$STAR_INDEX_DIR/" \
    > "$LOG_DIR/star_index.log" 2>&1
}

step_align() {
  for s in "${SAMPLES[@]}"; do
    if [[ -s "$ALIGN_DIR/${s}_Aligned.sortedByCoord.out.bam" ]]; then log "STAR: $s already done"; continue; fi
    log "STAR align: $s"
    STAR --runThreadN "$THREADS" --genomeDir "$STAR_INDEX_DIR" \
      --readFilesIn "$NORRNA_DIR/${s}_norrna_R1.fq.gz" "$NORRNA_DIR/${s}_norrna_R2.fq.gz" \
      --readFilesCommand zcat \
      --outSAMtype BAM SortedByCoordinate \
      --quantMode GeneCounts \
      --outFileNamePrefix "$ALIGN_DIR/${s}_" \
      > "$LOG_DIR/${s}_star.log" 2>&1
  done
}

step_count() {
  log "featureCounts: ${#SAMPLES[@]} samples"
  bams=()
  for s in "${SAMPLES[@]}"; do bams+=("${s}_Aligned.sortedByCoord.out.bam"); done
  # Run inside the alignment folder so the count-matrix column names are the
  # bare BAM file names (e.g. pgxpg1_Aligned.sortedByCoord.out.bam), as in data/rnaseq/.
  # Options match the published count files: paired-end (-p), reverse-stranded (-s 2),
  # multimapping reads counted fractionally (-M --fraction).
  # Note: featureCounts >= 2.0.2 counts reads, not fragments, with -p unless
  # --countReadPairs is added; the published counts were produced without it.
  local annot out
  annot="$(realpath "$COUNT_ANNOTATION")"
  out="$(realpath "$COUNT_DIR")/${COUNTS_FILE}"
  ( cd "$ALIGN_DIR" && \
    featureCounts -p -g gene_id -s 2 -T "$THREADS" -M --fraction -F GTF \
      -a "$annot" -o "$out" "${bams[@]}" ) \
    > "$LOG_DIR/featurecounts.log" 2>&1
  log "Counts written to $COUNT_DIR/${COUNTS_FILE}"
}

for step in "${STEPS[@]}"; do
  if [[ " ${ALL_STEPS[*]} " != *" $step "* ]]; then
    echo "Unknown step: $step (choose from: ${ALL_STEPS[*]})" >&2; exit 1
  fi
  "step_${step}"
done
log "Done"
