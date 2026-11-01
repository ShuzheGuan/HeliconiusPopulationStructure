#!/usr/bin/env bash
set -euo pipefail

# Purpose: Convert population VCFs and evaluate SMC++ demographic settings.
# Edit the settings below; run with all or one of the stage names.

JOB_LIST="<path/to/vcf2smcpp_job.list>"
VCF="<path/to/invariant_biallelic.vcf.gz>"
POPULATION_TSV="<path/to/sample_population_labels.tsv>"
MASK_BED="<path/to/inaccessible.bed.gz>"
SMCPP_CONTAINER="<path/to/smcpp.sif>"
SMCPP_DIR="<path/to/smc_files_dir>"
POPULATIONS_FILE="<path/to/populations.txt>"
OUTPUT_ROOT="<path/to/smcpp_parameter_test_output_dir>"
DATASET_LABEL="<dataset_label>"
MUTATION_RATE="<mutation_rate_per_site_per_generation>"
CONVERSION_CORES=8
ESTIMATE_CORES=16
W_LIST=(20 50 100)
RP_LIST=(6 5 4)
EM_ITERATIONS=50
KNOTS=12
TIMEPOINT_LOWER=10000
TIMEPOINT_UPPER=1000000

convert() (

  mkdir -p "$SMCPP_DIR"

  while read -r POP CONTIG; do
    [[ -n "${POP:-}" && -n "${CONTIG:-}" ]] || continue
    [[ "$POP" == "population" ]] && continue

    mapfile -t INDIVIDUALS < <(awk -F '\t' -v pop="$POP" '$2 == pop {print $1}' "$POPULATION_TSV")
    INDIVIDUAL_CSV="$(IFS=,; echo "${INDIVIDUALS[*]}")"

    for INDIVIDUAL in "${INDIVIDUALS[@]}"; do
      singularity exec "$SMCPP_CONTAINER" \
        smc++ vcf2smc \
          --cores "$CONVERSION_CORES" \
          -m "$MASK_BED" \
          "$VCF" \
          "${SMCPP_DIR}/${POP}_${INDIVIDUAL}_${CONTIG}.smc.gz" \
          "$CONTIG" \
          "${POP}:${INDIVIDUAL_CSV}" \
          -d "$INDIVIDUAL" "$INDIVIDUAL"
    done
  done < "$JOB_LIST"
)

estimate() (

  mkdir -p "$OUTPUT_ROOT"

  while read -r POP; do
    [[ -n "$POP" ]] || continue

    mapfile -t INPUT_FILES < <(
      for FILE in "$SMCPP_DIR"/*.smc.gz; do
        PID="$(zcat -f "$FILE" 2>/dev/null | head -n 1 | sed -n 's/.*"pids":[[:space:]]*\["\([^"]*\)".*/\1/p')"
        [[ "$PID" == "$POP" ]] && printf '%s\n' "$FILE"
      done
    )

    for W in "${W_LIST[@]}"; do
      for RP in "${RP_LIST[@]}"; do
        OUTDIR="${OUTPUT_ROOT}/${DATASET_LABEL}_${POP}_rp${RP}_w${W}"
        mkdir -p "$OUTDIR"

        singularity exec --pwd "$OUTDIR" "$SMCPP_CONTAINER" \
          smc++ estimate \
            --em-iterations "$EM_ITERATIONS" \
            --spline cubic \
            --regularization-penalty "$RP" \
            --timepoints "$TIMEPOINT_LOWER" "$TIMEPOINT_UPPER" \
            --knots "$KNOTS" \
            -w "$W" \
            --cores "$ESTIMATE_CORES" \
            -o "$OUTDIR" \
            "$MUTATION_RATE" \
            "${INPUT_FILES[@]}"
      done
    done
  done < "$POPULATIONS_FILE"
)

case "${1:-all}" in
  all) convert; estimate ;;
  convert) convert ;;
  estimate) estimate ;;
  *) printf 'Usage: %s [all|convert|estimate]\n' "$0" >&2; exit 2 ;;
esac
