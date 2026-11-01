#!/usr/bin/env bash
set -euo pipefail

# Purpose: Call GVCFs, import GenomicsDB, and jointly genotype each interval.
# Edit the settings below; run with all or one of the stage names.

BAM_DIR="<path/to/deduplicated_bam_dir>"
GVCF_DIR="<path/to/gvcf_dir>"
SAMPLE_LIST="<path/to/sample_id_list.txt>"
REFERENCE="<path/to/reference_genome.fasta>"
INTERVALS_LIST="<path/to/genome_intervals.list>"
SAMPLE_NAME_MAP="<path/to/sample_name_map.txt>"
WORKSPACE_DIR="<path/to/genomicsdb_workspace_dir>"
JOINT_VCF_DIR="<path/to/joint_vcf_dir>"
CALL_THREADS=8
READER_THREADS=4

call_gvcfs() (

  mkdir -p "$GVCF_DIR"

  samtools faidx "$REFERENCE"
  gatk CreateSequenceDictionary \
    -R "$REFERENCE" \
    -O "${REFERENCE%.*}.dict"

  while read -r SAMPLE_ID; do
    [[ -n "$SAMPLE_ID" ]] || continue

    INPUT_BAM="${BAM_DIR}/${SAMPLE_ID}_deduplicated.bam"
    OUTPUT_GVCF="${GVCF_DIR}/${SAMPLE_ID}.g.vcf.gz"

    gatk HaplotypeCaller \
      -R "$REFERENCE" \
      -I "$INPUT_BAM" \
      -O "$OUTPUT_GVCF" \
      --emit-ref-confidence GVCF \
      --native-pair-hmm-threads "$CALL_THREADS" \
      --output-mode EMIT_ALL_CONFIDENT_SITES
  done < "$SAMPLE_LIST"
)

import_gvcfs() (

  mkdir -p "$WORKSPACE_DIR"

  while read -r INTERVAL; do
    [[ -n "$INTERVAL" ]] || continue

    INTERVAL_WORKSPACE="${WORKSPACE_DIR}/workspace_${INTERVAL}"

    gatk GenomicsDBImport \
      --genomicsdb-workspace-path "$INTERVAL_WORKSPACE" \
      --sample-name-map "$SAMPLE_NAME_MAP" \
      --intervals "$INTERVAL" \
      --reader-threads "$READER_THREADS"
  done < "$INTERVALS_LIST"
)

joint_genotype() (

  mkdir -p "$JOINT_VCF_DIR"

  while read -r INTERVAL; do
    [[ -n "$INTERVAL" ]] || continue

    INTERVAL_WORKSPACE="${WORKSPACE_DIR}/workspace_${INTERVAL}"
    OUTPUT_VCF="${JOINT_VCF_DIR}/${INTERVAL}.vcf.gz"

    gatk GenotypeGVCFs \
      -R "$REFERENCE" \
      -V "gendb://${INTERVAL_WORKSPACE}" \
      -O "$OUTPUT_VCF" \
      --include-non-variant-sites
  done < "$INTERVALS_LIST"
)

case "${1:-all}" in
  all) call_gvcfs; import_gvcfs; joint_genotype ;;
  call_gvcfs) call_gvcfs ;;
  import_gvcfs) import_gvcfs ;;
  joint_genotype) joint_genotype ;;
  *) printf 'Usage: %s [all|call_gvcfs|import_gvcfs|joint_genotype]\n' "$0" >&2; exit 2 ;;
esac
