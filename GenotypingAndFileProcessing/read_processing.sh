#!/usr/bin/env bash
set -euo pipefail

# Purpose: Trim, align, and mark duplicate reads.
# Edit the settings below; run with all or one of the stage names.

RAW_DIR="<path/to/raw_reads_dir>"
TRIMMED_DIR="<path/to/trimmed_reads_dir>"
FASTP_LOG_DIR="<path/to/fastp_log_dir>"
REFERENCE="<path/to/reference_genome.fasta>"
ALIGNED_DIR="<path/to/aligned_sorted_bam_dir>"
DEDUP_DIR="<path/to/deduplicated_bam_dir>"
READ_GROUPS="<path/to/read_group_metadata.csv>"
SAMPLE_LIST="<path/to/sample_id_list.txt>"
ALIGN_THREADS=32
SORT_THREADS=4
SORT_MEMORY="4G"

trim() (

  mkdir -p "$TRIMMED_DIR" "$FASTP_LOG_DIR"

  find "$RAW_DIR" -maxdepth 1 -type f -name "*1.fq.gz" | sort | while read -r READ1; do
    base="$(basename "$READ1")"
    prefix="${base%1.fq.gz}"
    RUN_ID="${prefix%[_.]}"

    READ2="${RAW_DIR}/${prefix}2.fq.gz"
    [[ -f "$READ2" ]] || continue

    fastp \
      -i "$READ1" \
      -I "$READ2" \
      -o "${TRIMMED_DIR}/${RUN_ID}_1_trimmed.fastq.gz" \
      -O "${TRIMMED_DIR}/${RUN_ID}_2_trimmed.fastq.gz" \
      -j "${FASTP_LOG_DIR}/${RUN_ID}_fastp.json" \
      -h "${FASTP_LOG_DIR}/${RUN_ID}_fastp.html"
  done
)

align() (

  mkdir -p "$ALIGNED_DIR"

  bwa-mem2 index "$REFERENCE"

  while read -r PREFIX; do
    [[ -n "$PREFIX" ]] || continue

    READ1="${TRIMMED_DIR}/${PREFIX}_1_trimmed.fastq.gz"
    READ2="${TRIMMED_DIR}/${PREFIX}_2_trimmed.fastq.gz"
    OUTPUT_BAM="${ALIGNED_DIR}/${PREFIX}_sorted_RG.bam"

    IFS=',' read -r id run biosample platform flowcell < <(grep "^.*,${PREFIX}," "$READ_GROUPS")

    RGLB="${biosample}_${run}"
    RGPU="$flowcell"

    bwa-mem2 mem -v 2 -M -t "$ALIGN_THREADS" \
      -R "@RG\tID:${run}\tLB:${RGLB}\tPL:${platform}\tPU:${RGPU}\tSM:${biosample}" \
      "$REFERENCE" "$READ1" "$READ2" \
    | samtools sort \
        -m "$SORT_MEMORY" \
        -@ "$SORT_THREADS" \
        -O BAM \
        -o "$OUTPUT_BAM"

    samtools quickcheck "$OUTPUT_BAM"
    samtools index "$OUTPUT_BAM"
  done < "$SAMPLE_LIST"
)

mark_duplicates() (

  mkdir -p "$DEDUP_DIR"

  while read -r SAMPLE_ID; do
    [[ -n "$SAMPLE_ID" ]] || continue

    INPUT_BAM="${ALIGNED_DIR}/${SAMPLE_ID}_sorted_RG.bam"
    OUTPUT_BAM="${DEDUP_DIR}/${SAMPLE_ID}_deduplicated.bam"
    METRICS_FILE="${DEDUP_DIR}/${SAMPLE_ID}_metrics.txt"

    gatk MarkDuplicatesSpark \
      -I "$INPUT_BAM" \
      -O "$OUTPUT_BAM" \
      -M "$METRICS_FILE"
  done < "$SAMPLE_LIST"
)

case "${1:-all}" in
  all) trim; align; mark_duplicates ;;
  trim) trim ;;
  align) align ;;
  mark_duplicates) mark_duplicates ;;
  *) printf 'Usage: %s [all|trim|align|mark_duplicates]\n' "$0" >&2; exit 2 ;;
esac
