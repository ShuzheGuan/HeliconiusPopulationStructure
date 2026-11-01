#!/usr/bin/env bash
set -euo pipefail

# Purpose: Prepare filtered, LD-controlled PLINK and labelled EIGENSTRAT data.
# Edit the settings below; run with all or one of the stage names.

INPUT_VCF="<path/to/highconfidence_biallelic_filtered.vcf.gz>"
OUTPUT_ROOT="<path/to/structure_data_output_dir>"
PREFIX="<output_prefix>"
CHR_SET="<species_chr_set>"
LABEL_TSV="<path/to/sample_label.tsv>"
THREADS=16
CONVERT_THREADS=8
GENO_THRESHOLD=0.10
MAF_THRESHOLD=0.05
BP_SPACE=2000
LD_WINDOW="5kb"
LD_STEP=5
LD_R2=0.2
RAW_BASENAME="${PREFIX}_raw"
RAW_PREFIX="${OUTPUT_ROOT}/${RAW_BASENAME}"
NUMERIC_PREFIX="${OUTPUT_ROOT}/${PREFIX}_numeric"
FILTER_DIR="${OUTPUT_ROOT}/filtered"
LD_DIR="${OUTPUT_ROOT}/ld"
EIGEN_DIR="${OUTPUT_ROOT}/eigenstrat"
SCRATCH_DIR="${OUTPUT_ROOT}/scratch"
# Change these selections for the rare-allele or physical-thinning sensitivity panels.
FILTERED_PREFIX="${FILTER_DIR}/${PREFIX}_geno${GENO_THRESHOLD}_maf${MAF_THRESHOLD}"
PCA_PLINK_PREFIX="${LD_DIR}/${PREFIX}_rsquare_ld"
INPUT_IND="${EIGEN_DIR}/${PREFIX}.ind"
LABELLED_IND="${EIGEN_DIR}/${PREFIX}.labelled.ind"

vcf_to_plink() (

  mkdir -p "$OUTPUT_ROOT"

  plink \
    --vcf "$INPUT_VCF" \
    --allow-extra-chr \
    --threads "$THREADS" \
    --make-bed \
    --out "${OUTPUT_ROOT}/${RAW_BASENAME}"
)

numeric_contigs() (

  mkdir -p "$(dirname "$NUMERIC_PREFIX")"

  cp "${RAW_PREFIX}.bed" "${NUMERIC_PREFIX}.bed"
  cp "${RAW_PREFIX}.fam" "${NUMERIC_PREFIX}.fam"

  awk -v OFS="\t" '
  BEGIN {
    CONTIG_COUNTER = 0
  }
  {
    if (!($1 in CONTIG_MAP)) {
      CONTIG_COUNTER++
      CONTIG_MAP[$1] = CONTIG_COUNTER
    }

    ORIGINAL_CONTIG = $1
    $1 = CONTIG_MAP[$1]
    $2 = "snp_" ORIGINAL_CONTIG "_" $4
    print
  }
  ' "${RAW_PREFIX}.bim" > "${NUMERIC_PREFIX}.bim"
)

site_filters() (

  mkdir -p "$FILTER_DIR"

  plink \
    --bfile "$NUMERIC_PREFIX" \
    --chr-set "$CHR_SET" \
    --geno "$GENO_THRESHOLD" \
    --maf "$MAF_THRESHOLD" \
    --make-bed \
    --out "${FILTER_DIR}/${PREFIX}_geno${GENO_THRESHOLD}_maf${MAF_THRESHOLD}" \
    --threads "$THREADS"

  plink \
    --bfile "$NUMERIC_PREFIX" \
    --chr-set "$CHR_SET" \
    --geno "$GENO_THRESHOLD" \
    --make-bed \
    --out "${FILTER_DIR}/${PREFIX}_geno${GENO_THRESHOLD}" \
    --threads "$THREADS"
)

ld_control() (

  mkdir -p "$LD_DIR"

  plink \
    --bfile "$FILTERED_PREFIX" \
    --chr-set "$CHR_SET" \
    --bp-space "$BP_SPACE" \
    --make-bed \
    --out "${LD_DIR}/${PREFIX}_${BP_SPACE}bp_thinned" \
    --threads "$THREADS"

  TMP_PREFIX="${LD_DIR}/${PREFIX}_rsquare_ld_tmp"

  plink \
    --bfile "$FILTERED_PREFIX" \
    --chr-set "$CHR_SET" \
    --indep-pairwise "$LD_WINDOW" "$LD_STEP" "$LD_R2" \
    --out "$TMP_PREFIX" \
    --threads "$THREADS"

  plink \
    --bfile "$FILTERED_PREFIX" \
    --chr-set "$CHR_SET" \
    --extract "${TMP_PREFIX}.prune.in" \
    --make-bed \
    --out "${LD_DIR}/${PREFIX}_rsquare_ld" \
    --threads "$THREADS"
)

eigenstrat() (

  mkdir -p "$EIGEN_DIR" "$SCRATCH_DIR"

  PED_PREFIX="${SCRATCH_DIR}/${PREFIX}"
  EIGEN_PREFIX="${SCRATCH_DIR}/${PREFIX}"
  PARFILE="${SCRATCH_DIR}/${PREFIX}_plink_to_eigenstrat.par"

  plink \
    --bfile "$PCA_PLINK_PREFIX" \
    --chr-set "$CHR_SET" \
    --recode \
    --out "$PED_PREFIX" \
    --threads "$CONVERT_THREADS"

  cat > "$PARFILE" <<EOF
genotypename:    ${PED_PREFIX}.ped
snpname:         ${PED_PREFIX}.map
indivname:       ${PED_PREFIX}.ped
outputformat:    EIGENSTRAT
genotypeoutname: ${EIGEN_PREFIX}.geno
snpoutname:      ${EIGEN_PREFIX}.snp
indivoutname:    ${EIGEN_PREFIX}.ind
familynames:     NO
EOF

  convertf -p "$PARFILE"

  mv -f "${EIGEN_PREFIX}.geno" "${EIGEN_DIR}/${PREFIX}.geno"
  mv -f "${EIGEN_PREFIX}.snp" "${EIGEN_DIR}/${PREFIX}.snp"
  mv -f "${EIGEN_PREFIX}.ind" "${EIGEN_DIR}/${PREFIX}.ind"
)

population_labels() (

  mkdir -p "$(dirname "$LABELLED_IND")"

  awk -F'\t' -v OFS=' ' '
    FNR == NR {
      gsub(/\r/, "", $1)
      gsub(/\r/, "", $2)
      LABEL_BY_ID[$1] = $2
      next
    }
    {
      gsub(/\r/, "", $0)
      split($0, FIELD, /[[:space:]]+/)
      SAMPLE_ID = FIELD[1]
      SEX = FIELD[2]
      LABEL = (SAMPLE_ID in LABEL_BY_ID) ? LABEL_BY_ID[SAMPLE_ID] : "unknown"
      if (LABEL == "") LABEL = "unknown"
      print SAMPLE_ID, SEX, LABEL
    }
  ' "$LABEL_TSV" "$INPUT_IND" > "$LABELLED_IND"
  mv "$LABELLED_IND" "$INPUT_IND"
)

case "${1:-all}" in
  all) vcf_to_plink; numeric_contigs; site_filters; ld_control; eigenstrat; population_labels ;;
  vcf_to_plink) vcf_to_plink ;;
  numeric_contigs) numeric_contigs ;;
  site_filters) site_filters ;;
  ld_control) ld_control ;;
  eigenstrat) eigenstrat ;;
  population_labels) population_labels ;;
  *) printf 'Usage: %s [all|vcf_to_plink|numeric_contigs|site_filters|ld_control|eigenstrat|population_labels]\n' "$0" >&2; exit 2 ;;
esac
