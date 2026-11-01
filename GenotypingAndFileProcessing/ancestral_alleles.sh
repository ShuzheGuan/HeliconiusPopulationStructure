#!/usr/bin/env bash
set -euo pipefail

# Purpose: Genotype outgroups and polarize alleles using fixed outgroup calls.
# Edit the settings below; run with all or one of the stage names.

BAM_DIR="<path/to/outgroup_deduplicated_bam_dir>"
GVCF_DIR="<path/to/outgroup_gvcf_dir>"
OUTGROUP_DIR="<path/to/outgroup_genotyping_output_dir>"
REFERENCE="<path/to/reference_genome.fasta>"
SITES_VCF="<path/to/ingroup_biallelic_sites.vcf.gz>"
INGROUP_VCF="<path/to/ingroup_biallelic.vcf.gz>"
OUTGROUP_SAMPLE_LIST="<path/to/outgroup_sample_ids.txt>"
POLARIZED_DIR="<path/to/polarized_plink_output_dir>"
OUTPUT_PREFIX="<dataset_label>"
THREADS=8
INTERVAL_PADDING=100
GQ=30
AD=3
POLARIZATION_VCF="${OUTGROUP_DIR}/ingroup_outgroup_merged_biallelic_only_GATKfiltering_GQ${GQ}_AD${AD}.vcf.gz"

genotype_outgroups() (

  mkdir -p "$GVCF_DIR" "$OUTGROUP_DIR"

  for BAM in "$BAM_DIR"/*_deduplicated.bam; do
    SAMPLE="$(basename "${BAM%_deduplicated.bam}")"
    gatk HaplotypeCaller \
      -R "$REFERENCE" \
      -I "$BAM" \
      -O "${GVCF_DIR}/${SAMPLE}.g.vcf.gz" \
      --emit-ref-confidence GVCF \
      --output-mode EMIT_ALL_CONFIDENT_SITES \
      --alleles "$SITES_VCF" \
      -L "$SITES_VCF" \
      -ip "$INTERVAL_PADDING" \
      --native-pair-hmm-threads "$THREADS"
    tabix -p vcf "${GVCF_DIR}/${SAMPLE}.g.vcf.gz"
  done

  GVCF_ARGS=()
  for GVCF in "$GVCF_DIR"/*.g.vcf.gz; do
    GVCF_ARGS+=(-V "$GVCF")
  done

  COMBINED_GVCF="${OUTGROUP_DIR}/outgroup_combined.g.vcf.gz"
  OUTGROUP_VCF="${OUTGROUP_DIR}/outgroup_genotyped_exact_sites.vcf.gz"
  OUTGROUP_BIALLELIC="${OUTGROUP_DIR}/outgroup_genotyped_exact_sites_biallelic.vcf.gz"
  MERGED_VCF="${OUTGROUP_DIR}/ingroup_outgroup_merged.vcf.gz"
  MERGED_BIALLELIC="${OUTGROUP_DIR}/ingroup_outgroup_merged_biallelic_only.vcf.gz"
  FILTERED_VCF="${OUTGROUP_DIR}/ingroup_outgroup_merged_biallelic_only_GATKfiltering_GQ${GQ}_AD${AD}.vcf.gz"
  REGIONS_BED="${OUTGROUP_DIR}/outgroup_sites.bed"

  gatk CombineGVCFs -R "$REFERENCE" "${GVCF_ARGS[@]}" -O "$COMBINED_GVCF"
  gatk GenotypeGVCFs -R "$REFERENCE" -V "$COMBINED_GVCF" -L "$SITES_VCF" -O "$OUTGROUP_VCF"

  bcftools view --threads "$THREADS" -v snps -m2 -M2 "$OUTGROUP_VCF" -Oz -o "$OUTGROUP_BIALLELIC"
  tabix -p vcf "$OUTGROUP_BIALLELIC"

  bcftools query -f'%CHROM\t%POS\n' "$OUTGROUP_BIALLELIC" \
  | awk 'BEGIN {OFS="\t"} {print $1, $2 - 1, $2}' \
  | sort -k1,1 -k2,2n -u \
  > "$REGIONS_BED"

  bcftools merge --threads "$THREADS" -R "$REGIONS_BED" "$INGROUP_VCF" "$OUTGROUP_BIALLELIC" -Oz -o "$MERGED_VCF"
  tabix -p vcf "$MERGED_VCF"

  bcftools view --threads "$THREADS" -v snps -m2 -M2 "$MERGED_VCF" -Oz -o "$MERGED_BIALLELIC"
  tabix -p vcf "$MERGED_BIALLELIC"

  gatk VariantFiltration \
    -V "$MERGED_BIALLELIC" \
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
    -O "$FILTERED_VCF"
  tabix -p vcf "$FILTERED_VCF"
)

polarize() (

  mkdir -p "$POLARIZED_DIR"

  [[ -s "$POLARIZATION_VCF" ]] || exit 1
  [[ -s "$OUTGROUP_SAMPLE_LIST" ]] || exit 1

  DERIVED_ALLELE_MAP="${POLARIZED_DIR}/${OUTPUT_PREFIX}_derived_alleles.tsv"
  TARGETS="${POLARIZED_DIR}/${OUTPUT_PREFIX}_polarized_targets.tsv"
  FILTERED_VCF="${POLARIZED_DIR}/${OUTPUT_PREFIX}_polarized_sites.vcf.gz"
  POLARIZED_ID_VCF="${POLARIZED_DIR}/${OUTPUT_PREFIX}_polarized_sites_with_ids.vcf.gz"
  POLARIZED_PREFIX="${POLARIZED_DIR}/${OUTPUT_PREFIX}_polarized"

  bcftools view -S "$OUTGROUP_SAMPLE_LIST" -m2 -M2 -v snps -Ou "$POLARIZATION_VCF" \
  | bcftools query -f '%CHROM:%POS:%REF:%ALT\t%REF\t%ALT[\t%GT]\n' \
  | awk '
    BEGIN { OFS = "\t" }
    {
      id = $1
      ref = $2
      alt = $3
      n00 = 0
      n11 = 0
      nhet = 0
      nmiss = 0
      ntotal = 0

      for (i = 4; i <= NF; i++) {
        g = $i
        ntotal++
        if (g == "./.") { nmiss++; continue }
        if (g == "0/0") { n00++; continue }
        if (g == "1/1") { n11++; continue }
        nhet++
      }

      nonmiss = ntotal - nmiss
      if (nonmiss == 0) next
      if (nhet > 0) next
      if (n00 > 0 && n11 == 0) {
        print id, alt
      } else if (n11 > 0 && n00 == 0) {
        print id, ref
      }
    }
  ' > "$DERIVED_ALLELE_MAP"

  [[ -s "$DERIVED_ALLELE_MAP" ]] || exit 1

  cut -f 1 "$DERIVED_ALLELE_MAP" \
  | tr ':' '\t' \
  | awk 'BEGIN { OFS = "\t" } { print $1, $2 }' \
  > "$TARGETS"

  bcftools view -R "$TARGETS" -Oz -o "$FILTERED_VCF" "$POLARIZATION_VCF"
  bcftools index -f "$FILTERED_VCF"

  bcftools annotate -Oz -o "$POLARIZED_ID_VCF" -I +'%CHROM:%POS:%REF:%ALT' "$FILTERED_VCF"
  bcftools index -f "$POLARIZED_ID_VCF"

  plink \
    --vcf "$POLARIZED_ID_VCF" \
    --a1-allele "$DERIVED_ALLELE_MAP" 2 1 \
    --allow-extra-chr \
    --make-bed \
    --out "$POLARIZED_PREFIX"
)

case "${1:-all}" in
  all) genotype_outgroups; polarize ;;
  genotype_outgroups) genotype_outgroups ;;
  polarize) polarize ;;
  *) printf 'Usage: %s [all|genotype_outgroups|polarize]\n' "$0" >&2; exit 2 ;;
esac
