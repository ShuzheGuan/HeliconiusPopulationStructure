#!/usr/bin/env bash
set -euo pipefail

# Purpose: Split variant classes and apply their high-confidence filters.
# Edit the settings below; run with all or one of the stage names.

INPUT_VCF="<path/to/accessible_genome_input.vcf.gz>"
SAMPLE_LIST="<path/to/sample_id_list.txt>"
REFERENCE="<path/to/reference_genome.fasta>"
OUTPUT_ROOT="<path/to/variant_filtering_output_dir>"
PREFIX="<output_prefix>"
SPLIT_DIR="${OUTPUT_ROOT}/split"
SNP_DIR="${OUTPUT_ROOT}/snps"
INDEL_DIR="${OUTPUT_ROOT}/indels"
INVARIANT_DIR="${OUTPUT_ROOT}/invariant"
SNP_VCF="${SPLIT_DIR}/${PREFIX}_biallelic.vcf.gz"
INDEL_INPUT="${SPLIT_DIR}/${PREFIX}_indel.vcf.gz"
INVARIANT_VCF="${SPLIT_DIR}/${PREFIX}_invariant.vcf.gz"
THREADS=32
GQ=30
AD=3
MAX_MISSING=0.50
SNP_MAC=2
INDEL_MAC=5
DP_THRESHOLD=8

split_classes() (

  mkdir -p "$SPLIT_DIR"

  SELECTED_VCF="${SPLIT_DIR}/${PREFIX}.vcf.gz"
  OUT_INDEL="${SPLIT_DIR}/${PREFIX}_indel.vcf.gz"
  OUT_BIALLELIC="${SPLIT_DIR}/${PREFIX}_biallelic.vcf.gz"
  OUT_MULTIALLELIC="${SPLIT_DIR}/${PREFIX}_multiallelic.vcf.gz"
  OUT_OVERLAP="${SPLIT_DIR}/${PREFIX}_overlap.vcf.gz"
  OUT_INVARIANT="${SPLIT_DIR}/${PREFIX}_invariant.vcf.gz"

  SAMPLE_ARGS=()
  while read -r SAMPLE; do
    [[ -n "$SAMPLE" ]] || continue
    SAMPLE_ARGS+=(--sample-name "$SAMPLE")
  done < "$SAMPLE_LIST"

  gatk SelectVariants \
    -V "$INPUT_VCF" \
    -O "$SELECTED_VCF" \
    --remove-unused-alternates \
    "${SAMPLE_ARGS[@]}"

  tabix -p vcf "$SELECTED_VCF"

  bcftools view --threads "$THREADS" -v indels "$SELECTED_VCF" -Oz -o "$OUT_INDEL"
  tabix -p vcf "$OUT_INDEL"
  bcftools stats --threads "$THREADS" "$OUT_INDEL" > "${OUT_INDEL%.vcf.gz}.stats.txt"

  bcftools view --threads "$THREADS" -v snps -m2 -M2 "$SELECTED_VCF" -Oz -o "$OUT_BIALLELIC"
  tabix -p vcf "$OUT_BIALLELIC"
  bcftools stats --threads "$THREADS" "$OUT_BIALLELIC" > "${OUT_BIALLELIC%.vcf.gz}.stats.txt"

  bcftools view --threads "$THREADS" -v snps -m3 -e 'TYPE~"indel" || TYPE~"overlap"' "$SELECTED_VCF" -Oz -o "$OUT_MULTIALLELIC"
  tabix -p vcf "$OUT_MULTIALLELIC"
  bcftools stats --threads "$THREADS" "$OUT_MULTIALLELIC" > "${OUT_MULTIALLELIC%.vcf.gz}.stats.txt"

  bcftools view --threads "$THREADS" -i 'TYPE~"overlap" && TYPE!~"indel"' "$SELECTED_VCF" -Oz -o "$OUT_OVERLAP"
  tabix -p vcf "$OUT_OVERLAP"
  bcftools stats --threads "$THREADS" "$OUT_OVERLAP" > "${OUT_OVERLAP%.vcf.gz}.stats.txt"

  bcftools view --threads "$THREADS" -i 'ALT="."' "$SELECTED_VCF" -Oz -o "$OUT_INVARIANT"
  tabix -p vcf "$OUT_INVARIANT"
  bcftools stats --threads "$THREADS" "$OUT_INVARIANT" > "${OUT_INVARIANT%.vcf.gz}.stats.txt"
)

snps() (

  mkdir -p "$SNP_DIR"

  GATK_VCF="${SNP_DIR}/${PREFIX}_GATKfiltering_GQ${GQ}_AD${AD}.vcf.gz"
  PASS_VCF="${SNP_DIR}/${PREFIX}_filtered_GQ${GQ}_AD${AD}.vcf.gz"
  MISS_VCF="${SNP_DIR}/${PREFIX}_filtered_GQ${GQ}_AD${AD}_maxmissing${MAX_MISSING}.vcf.gz"
  FINAL_VCF="${SNP_DIR}/${PREFIX}_filtered_GQ${GQ}_AD${AD}_maxmissing${MAX_MISSING}_MAC${SNP_MAC}.vcf.gz"

  gatk VariantFiltration \
    -V "$SNP_VCF" \
    -filter "QD < 2.0" --filter-name "QD2" \
    -filter "QUAL < 30.0" --filter-name "QUAL30" \
    -filter "SOR > 3.0" --filter-name "SOR3" \
    -filter "FS > 60.0" --filter-name "FS60" \
    -filter "MQ < 40.0" --filter-name "MQ40" \
    --genotype-filter-expression "GQ < ${GQ}.0" --genotype-filter-name "lowGQ" \
    --genotype-filter-expression "isHet == 1 && (AD[0] < ${AD} || AD[1] < ${AD})" --genotype-filter-name "lowSupport_Het" \
    --genotype-filter-expression "isHomRef == 1 && AD[0] < ${AD}" --genotype-filter-name "lowSupport_HomRef" \
    --genotype-filter-expression "isHomVar == 1 && AD[1] < ${AD}" --genotype-filter-name "lowSupport_HomAlt" \
    --set-filtered-genotype-to-no-call \
    -O "$GATK_VCF"
  tabix -p vcf "$GATK_VCF"

  bcftools view -f PASS --threads "$THREADS" "$GATK_VCF" -Oz -o "$PASS_VCF"
  tabix -p vcf "$PASS_VCF"

  bcftools filter -i "F_MISSING <= ${MAX_MISSING}" --threads "$THREADS" "$PASS_VCF" -Oz -o "$MISS_VCF"
  tabix -p vcf "$MISS_VCF"

  bcftools view -i "MAC>=${SNP_MAC}" --threads "$THREADS" "$MISS_VCF" -Oz -o "$FINAL_VCF"
  tabix -p vcf "$FINAL_VCF"
)

indels() (

  mkdir -p "$INDEL_DIR"

  NORM_VCF="${INDEL_DIR}/${PREFIX}_norm.vcf.gz"
  INDEL_VCF="${INDEL_DIR}/${PREFIX}_norm_indel.vcf.gz"
  GATK_VCF="${INDEL_DIR}/${PREFIX}_norm_indel_GATKfiltering_GQ${GQ}_AD${AD}.vcf.gz"
  PASS_VCF="${INDEL_DIR}/${PREFIX}_norm_indel_filtered_GQ${GQ}_AD${AD}.vcf.gz"
  MISS_VCF="${INDEL_DIR}/${PREFIX}_norm_indel_filtered_GQ${GQ}_AD${AD}_maxmissing${MAX_MISSING}.vcf.gz"
  FINAL_VCF="${INDEL_DIR}/${PREFIX}_norm_indel_filtered_GQ${GQ}_AD${AD}_maxmissing${MAX_MISSING}_MAC${INDEL_MAC}.vcf.gz"

  bcftools norm -m -both -f "$REFERENCE" "$INDEL_INPUT" -Oz -o "$NORM_VCF"
  tabix -p vcf "$NORM_VCF"

  bcftools view -i 'TYPE~"indel"' --threads "$THREADS" "$NORM_VCF" -Oz -o "$INDEL_VCF"
  tabix -p vcf "$INDEL_VCF"

  gatk VariantFiltration \
    -V "$INDEL_VCF" \
    -filter "QD < 2.0" --filter-name "QD2" \
    -filter "QUAL < 30.0" --filter-name "QUAL30" \
    -filter "FS > 200.0" --filter-name "FS200" \
    -filter "ReadPosRankSum < -20.0" --filter-name "ReadPosRankSum-20" \
    --genotype-filter-expression "GQ < ${GQ}.0" --genotype-filter-name "lowGQ" \
    --genotype-filter-expression "isHet == 1 && (AD[0] < ${AD} || AD[1] < ${AD})" --genotype-filter-name "lowSupport_Het" \
    --genotype-filter-expression "isHomRef == 1 && AD[0] < ${AD}" --genotype-filter-name "lowSupport_HomRef" \
    --genotype-filter-expression "isHomVar == 1 && AD[1] < ${AD}" --genotype-filter-name "lowSupport_HomAlt" \
    --set-filtered-genotype-to-no-call \
    -O "$GATK_VCF"
  tabix -p vcf "$GATK_VCF"

  bcftools view -f PASS --threads "$THREADS" "$GATK_VCF" -Oz -o "$PASS_VCF"
  tabix -p vcf "$PASS_VCF"

  bcftools filter -i "F_MISSING <= ${MAX_MISSING}" --threads "$THREADS" "$PASS_VCF" -Oz -o "$MISS_VCF"
  tabix -p vcf "$MISS_VCF"

  bcftools view -i "MAC>=${INDEL_MAC}" --threads "$THREADS" "$MISS_VCF" -Oz -o "$FINAL_VCF"
  tabix -p vcf "$FINAL_VCF"
)

invariant() (

  mkdir -p "$INVARIANT_DIR"

  VCF_STEP1="${INVARIANT_DIR}/${PREFIX}_DP${DP_THRESHOLD}_GATKfiltered.vcf.gz"
  VCF_STEP2="${INVARIANT_DIR}/${PREFIX}_DP${DP_THRESHOLD}_maxmissing${MAX_MISSING}.vcf.gz"

  gatk VariantFiltration \
    -V "$INVARIANT_VCF" \
    --genotype-filter-expression "DP < ${DP_THRESHOLD}" \
    --genotype-filter-name "lowDP" \
    --set-filtered-genotype-to-no-call \
    -O "$VCF_STEP1"

  tabix -p vcf "$VCF_STEP1"
  bcftools stats --threads "$THREADS" "$VCF_STEP1" > "${VCF_STEP1%.vcf.gz}.stats.txt"

  bcftools filter \
    -i "F_MISSING <= ${MAX_MISSING}" \
    --threads "$THREADS" \
    -Oz \
    -o "$VCF_STEP2" \
    "$VCF_STEP1"

  tabix -p vcf "$VCF_STEP2"
  bcftools stats --threads "$THREADS" "$VCF_STEP2" > "${VCF_STEP2%.vcf.gz}.stats.txt"
)

case "${1:-all}" in
  all) split_classes; snps; indels; invariant ;;
  split_classes) split_classes ;;
  snps) snps ;;
  indels) indels ;;
  invariant) invariant ;;
  *) printf 'Usage: %s [all|split_classes|snps|indels|invariant]\n' "$0" >&2; exit 2 ;;
esac
