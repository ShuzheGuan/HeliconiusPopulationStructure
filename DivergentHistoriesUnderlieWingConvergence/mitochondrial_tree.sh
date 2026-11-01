#!/usr/bin/env bash
set -euo pipefail

# Purpose: Align mitochondrial assemblies, trim sites, and infer an ML tree.
# Edit the settings below; run with all or one of the stage names.

INPUT_FASTA_DIR="<path/to/mitochondrial_fasta_dir>"
OUTPUT_DIR="<path/to/mitochondrial_tree_output_dir>"
ALIGNMENT="${OUTPUT_DIR}/mito_concat_aligned.fasta"
TRIMMED_ALIGNMENT="${OUTPUT_DIR}/mito_concat_aligned_trimAI_trimmed.fasta"
TRIMMING_HTML="${OUTPUT_DIR}/mito_concat_aligned_trimAI_summary.html"
TREE_PREFIX="${OUTPUT_DIR}/mito"
ALIGN_THREADS=32
TREE_THREADS="AUTO"

align() (
  OUTPUT_DIR="$(dirname "$ALIGNMENT")"

  mkdir -p "$OUTPUT_DIR"

  [[ -d "$INPUT_FASTA_DIR" ]] || exit 1

  shopt -s nullglob
  FASTA_FILES=( "$INPUT_FASTA_DIR"/*.fasta )
  [[ "${#FASTA_FILES[@]}" -gt 0 ]] || exit 1

  TMP_CONCAT="$(mktemp "${OUTPUT_DIR}/mito_concat_XXXXXX.fasta")"
  trap 'rm -f "$TMP_CONCAT"' EXIT

  cat "${FASTA_FILES[@]}" > "$TMP_CONCAT"

  mafft \
    --maxiterate 1000 \
    --localpair \
    --adjustdirectionaccurately \
    --thread "$ALIGN_THREADS" \
    "$TMP_CONCAT" \
  > "$ALIGNMENT"
)

trim() (

  mkdir -p "$(dirname "$TRIMMED_ALIGNMENT")" "$(dirname "$TRIMMING_HTML")"

  [[ -s "$ALIGNMENT" ]] || exit 1

  trimal \
    -in "$ALIGNMENT" \
    -out "$TRIMMED_ALIGNMENT" \
    -automated1 \
    -htmlout "$TRIMMING_HTML"
)

tree() (

  mkdir -p "$(dirname "$TREE_PREFIX")"

  [[ -s "$TRIMMED_ALIGNMENT" ]] || exit 1

  iqtree2 \
    -s "$TRIMMED_ALIGNMENT" \
    -m MFP \
    -bb 1000 \
    -bnni \
    -alrt 1000 \
    -abayes \
    -nt "$TREE_THREADS" \
    -pre "$TREE_PREFIX"
)

case "${1:-all}" in
  all) align; trim; tree ;;
  align) align ;;
  trim) trim ;;
  tree) tree ;;
  *) printf 'Usage: %s [all|align|trim|tree]\n' "$0" >&2; exit 2 ;;
esac
