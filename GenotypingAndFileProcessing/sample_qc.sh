#!/usr/bin/env bash
set -euo pipefail

# Purpose: Assemble and screen mitochondria, and estimate relatedness with KING.
# Edit the settings below; run with all or one of the stage names.

SAMPLE_LIST="<path/to/sample_list.txt>"
MAPFILE="<path/to/sample_to_read_prefix_map.txt>"
READ_DIR="<path/to/trimmed_reads_dir>"
SEED="<path/to/mitochondrial_seed.fasta>"
ASSEMBLY_DIR="<path/to/getorganelle_output_dir>"
FASTA_DIR="<path/to/mitochondrial_fasta_dir>"
REF_DIR="<path/to/reference_mitochondrial_fastas>"
DB_DIR="<path/to/blast_database_dir>"
BLAST_DIR="<path/to/blast_output_dir>"
DATASET_LABEL="<dataset_label>"
PLINK_PREFIX="<path/to/plink_dataset_prefix>"
KING_PREFIX="<path/to/king_output_prefix>"
THREADS=16
ORGANELLE_TYPE="animal_mt"

assemble_mitochondria() (

  mkdir -p "$ASSEMBLY_DIR" "$FASTA_DIR"

  while read -r SAMPLE_ID; do
    [[ -n "$SAMPLE_ID" ]] || continue

    MERGED_NAME="$(awk -v id="$SAMPLE_ID" '$1 == id {print $2; exit}' "$MAPFILE")"
    [[ -n "$MERGED_NAME" ]] || continue

    READ_PREFIX="$MERGED_NAME"

    READ1="${READ_DIR}/${READ_PREFIX}_1_trimmed.fastq.gz"
    READ2="${READ_DIR}/${READ_PREFIX}_2_trimmed.fastq.gz"
    SAMPLE_OUT="${ASSEMBLY_DIR}/${SAMPLE_ID}"

    [[ -f "$READ1" && -f "$READ2" ]] || continue

    rm -rf "$SAMPLE_OUT"

    get_organelle_from_reads.py \
      -1 "$READ1" \
      -2 "$READ2" \
      -o "$SAMPLE_OUT" \
      -F "$ORGANELLE_TYPE" \
      -s "$SEED" \
      -t "$THREADS"
  done < "$SAMPLE_LIST"

  for path in "$ASSEMBLY_DIR"/*/*graph1.1.path_sequence.fasta; do
    [[ -e "$path" ]] || continue

    sample="$(basename "$(dirname "$path")")"

    if [[ "$path" == *complete.graph1.1.path_sequence.fasta ]]; then
      new_name="${sample}_complete_mito.fasta"
    else
      new_name="${sample}_partial_mito.fasta"
    fi

    cp "$path" "${FASTA_DIR}/${new_name}"
  done

  for file in "$FASTA_DIR"/*.fasta; do
    [[ -e "$file" ]] || continue

    sample="$(basename "$file" .fasta)"
    tmp="${file}.tmp"

    if [[ "$file" == *_complete_mito.fasta ]]; then
      printf '>%s\n' "$sample" > "$tmp"
      awk 'NR > 1' "$file" >> "$tmp"
      mv "$tmp" "$file"
    elif [[ "$file" == *_partial_mito.fasta ]]; then
      awk -v prefix="$sample" '
        /^>/ {
          i++
          print ">" prefix "_partial_" i
          next
        }
        { print }
      ' "$file" > "$tmp"
      mv "$tmp" "$file"
    fi
  done
)

build_blast_database() (
  REFS_FASTA="${DB_DIR}/mito_refs.fasta"
  DB_PREFIX="${DB_DIR}/mito_refs_db"

  mkdir -p "$DB_DIR"

  find "$DB_DIR" -maxdepth 1 -type f \( -name "mito_refs_db.*" -o -name "mito_refs.fasta" \) -delete

  shopt -s nullglob
  REF_FILES=( "$REF_DIR"/*.fa "$REF_DIR"/*.fasta )

  cat "${REF_FILES[@]}" > "$REFS_FASTA"

  makeblastdb \
    -in "$REFS_FASTA" \
    -dbtype nucl \
    -out "$DB_PREFIX"
)

screen_mitochondria() (
  DB_PREFIX="${DB_DIR}/mito_refs_db"

  mkdir -p "$BLAST_DIR"

  SUMMARY="${BLAST_DIR}/${DATASET_LABEL}_blast_summary.tsv"
  printf 'Sample\tRank\tTopHit\tPercentIdentity\tAlignLength\n' > "$SUMMARY"

  find "$FASTA_DIR" -maxdepth 1 -type f -name "*.fasta" | sort | while read -r SAMPLE; do
    PREFIX="$(basename "$SAMPLE" .fasta)"
    OUT_TSV="${BLAST_DIR}/${PREFIX}_vs_mito_refs.tsv"

    blastn \
      -query "$SAMPLE" \
      -db "$DB_PREFIX" \
      -outfmt 6 \
      -max_target_seqs 10 \
      -evalue 1e-3 \
      > "$OUT_TSV"

    if [[ -s "$OUT_TSV" ]]; then
      awk -v prefix="$PREFIX" 'NR <= 2 {printf "%s\t%d\t%s\t%s%%\t%s\n", prefix, NR, $2, $3, $4}' "$OUT_TSV" >> "$SUMMARY"
    else
      printf '%s\t1\tNoHit\tNA\tNA\n' "$PREFIX" >> "$SUMMARY"
      printf '%s\t2\tNoHit\tNA\tNA\n' "$PREFIX" >> "$SUMMARY"
    fi
  done
)

relatedness() (

  mkdir -p "$(dirname "$KING_PREFIX")"

  king \
    -b "${PLINK_PREFIX}.bed" \
    --ibs \
    --prefix "$KING_PREFIX"
)

case "${1:-all}" in
  all) assemble_mitochondria; build_blast_database; screen_mitochondria; relatedness ;;
  assemble_mitochondria) assemble_mitochondria ;;
  build_blast_database) build_blast_database ;;
  screen_mitochondria) screen_mitochondria ;;
  relatedness) relatedness ;;
  *) printf 'Usage: %s [all|assemble_mitochondria|build_blast_database|screen_mitochondria|relatedness]\n' "$0" >&2; exit 2 ;;
esac
