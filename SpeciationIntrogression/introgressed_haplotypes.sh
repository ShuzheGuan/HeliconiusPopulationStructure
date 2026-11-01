#!/usr/bin/env bash
set -euo pipefail

# Purpose: Filter/impute genotypes and infer SPrime haplotypes.
# Edit the settings below; run with all or one of the stage names.

INPUT_VCF="<path/to/input.vcf.gz>"
OUTPUT_DIR="<path/to/introgressed_haplotype_output_dir>"
FILTERED_VCF="${OUTPUT_DIR}/missingness_filtered.vcf.gz"
IMPUTED_PREFIX="${OUTPUT_DIR}/imputed"
IMPUTED_VCF="${IMPUTED_PREFIX}.vcf.gz"
GENETIC_MAP="<path/to/genetic_map.txt>"
BEAGLE_JAR="<path/to/beagle.jar>"
OUTGROUP_LIST="<path/to/outgroup_samples.list>"
SPRIME_JAR="<path/to/sprime.jar>"
SPRIME_PREFIX="${OUTPUT_DIR}/sprime"
MAX_MISSING=0.05
THREADS=32
JAVA_MEM="95g"
MUTATION_RATE="2.9e-9"
mkdir -p "$OUTPUT_DIR"

impute() (

  bcftools +fill-tags "$INPUT_VCF" -Ou -- -t F_MISSING \
    | bcftools view -Oz -o "$FILTERED_VCF" -i "F_MISSING<=${MAX_MISSING}"

  tabix -p vcf "$FILTERED_VCF"

  java -Xmx"$JAVA_MEM" -jar "$BEAGLE_JAR" \
    gt="$FILTERED_VCF" \
    map="$GENETIC_MAP" \
    out="$IMPUTED_PREFIX" \
    nthreads="$THREADS"

  tabix -p vcf "${IMPUTED_PREFIX}.vcf.gz"
)

sprime() (

  java -Xmx"$JAVA_MEM" -jar "$SPRIME_JAR" \
    gt="$IMPUTED_VCF" \
    outgroup="$OUTGROUP_LIST" \
    map="$GENETIC_MAP" \
    out="$SPRIME_PREFIX" \
    mu="$MUTATION_RATE"
)

case "${1:-all}" in
  all) impute; sprime ;;
  impute) impute ;;
  sprime) sprime ;;
  *) printf 'Usage: %s [all|impute|sprime]\n' "$0" >&2; exit 2 ;;
esac
