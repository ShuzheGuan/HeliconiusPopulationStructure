#!/usr/bin/env bash
set -euo pipefail

# Purpose: Prepare population allele counts and fit TreeMix models.
# Edit the settings below; run with all or one of the stage names.

PLINK_PREFIX="<path/to/plink_prefix_without_extension>"
SAMPLE_POP_TSV="<path/to/sample_population_labels.tsv>"
OUTPUT_ROOT="<path/to/treemix_output_dir>"
OUTPUT_PREFIX="<dataset_label>"
CHR_SET="<species_chr_set>"
ROOT_POP="<root_population_label>"
FREQ_DIR="${OUTPUT_ROOT}/frequencies"
TREE_DIR="${OUTPUT_ROOT}/trees"
FRQ_STRAT="${FREQ_DIR}/${OUTPUT_PREFIX}_freq.frq.strat"
FRQ_GZ="${FREQ_DIR}/${OUTPUT_PREFIX}.frq.gz"
MAC=2
GENO=0.05
M_START=0
M_END=10
K=50

frequencies() (

  mkdir -p "$FREQ_DIR"

  KEEP_FILE="${FREQ_DIR}/${OUTPUT_PREFIX}.keep"
  WITHIN_FILE="${FREQ_DIR}/${OUTPUT_PREFIX}.within"
  FILTERED_PREFIX="${FREQ_DIR}/${OUTPUT_PREFIX}_filtered"
  FREQ_PREFIX="${FREQ_DIR}/${OUTPUT_PREFIX}_freq"

  awk 'BEGIN {OFS="\t"} NR > 1 && $1 != "" && $2 != "" {print $1, $1}' \
    "$SAMPLE_POP_TSV" > "$KEEP_FILE"

  awk 'BEGIN {OFS="\t"} NR > 1 && $1 != "" && $2 != "" {print $1, $1, $2}' \
    "$SAMPLE_POP_TSV" > "$WITHIN_FILE"

  plink \
    --bfile "$PLINK_PREFIX" \
    --keep "$KEEP_FILE" \
    --mac "$MAC" \
    --geno "$GENO" \
    --chr-set "$CHR_SET" \
    --make-bed \
    --out "$FILTERED_PREFIX"

  plink \
    --bfile "$FILTERED_PREFIX" \
    --freq \
    --within "$WITHIN_FILE" \
    --chr-set "$CHR_SET" \
    --out "$FREQ_PREFIX"
)

counts() (

  mkdir -p "$(dirname "$FRQ_GZ")"

  export FRQ_STRAT FRQ_GZ

  python3 - <<'PY'
import gzip
import os
import pandas as pd

df = pd.read_csv(os.environ["FRQ_STRAT"], sep=r"\s+")
cols = {c.upper(): c for c in df.columns}

snp_col = cols["SNP"]
pop_col = cols["CLST"]
nchr = pd.to_numeric(df[cols["NCHROBS"]], errors="coerce").fillna(0).astype(int)

if "MAC" in cols:
    a1_count = pd.to_numeric(df[cols["MAC"]], errors="coerce").fillna(0).astype(int)
else:
    maf = pd.to_numeric(df[cols["MAF"]], errors="coerce").fillna(0)
    a1_count = (maf * nchr).round().astype(int)

df["counts"] = a1_count.astype(str) + "," + (nchr - a1_count).clip(lower=0).astype(str)

snp_order = df[snp_col].drop_duplicates().tolist()
pop_order = df[pop_col].drop_duplicates().tolist()

matrix = df.pivot(index=snp_col, columns=pop_col, values="counts")
matrix = matrix.reindex(index=snp_order, columns=pop_order).fillna("0,0")

with gzip.open(os.environ["FRQ_GZ"], "wt") as out:
    out.write("\t".join(map(str, matrix.columns)) + "\n")
    for _, row in matrix.iterrows():
        out.write("\t".join(row.astype(str)) + "\n")
PY
)

fit() (

  mkdir -p "$TREE_DIR"

  for M in $(seq "$M_START" "$M_END"); do
    treemix \
      -i "$FRQ_GZ" \
      -o "${TREE_DIR}/${OUTPUT_PREFIX}_m${M}" \
      -root "$ROOT_POP" \
      -m "$M" \
      -k "$K" \
      -global \
      -se \
      -bootstrap
  done
)

case "${1:-all}" in
  all) frequencies; counts; fit ;;
  frequencies) frequencies ;;
  counts) counts ;;
  fit) fit ;;
  *) printf 'Usage: %s [all|frequencies|counts|fit]\n' "$0" >&2; exit 2 ;;
esac
