#!/usr/bin/env bash
set -euo pipefail

# Purpose: Run standard/projected PCA, ADMIXTURE, and genome-wide FST.
# Edit the settings below; run with all or one of the stage names.

EIGENSTRAT_PREFIX="<path/to/eigenstrat_prefix_without_extension>"
PLINK_PREFIX="<full/path/to/ld_filtered_plink_prefix_without_extension>"
POPLIST_FILE="<path/to/poplist.txt>"
OUTPUT_ROOT="<path/to/population_structure_output_dir>"
BASENAME="<output_prefix>"
DATASET_LABEL="<dataset_label>"
PROJECT_TAG="<projection_label>"
NUMCHROM="<species_numchrom>"
PCA_DIR="${OUTPUT_ROOT}/pca"
PROJECTED_DIR="${OUTPUT_ROOT}/projected_pca"
ADMIXTURE_DIR="${OUTPUT_ROOT}/admixture"
FST_DIR="${OUTPUT_ROOT}/fst"
THREADS=16
K_MIN=2
K_MAX=15

pca() (

  mkdir -p "$PCA_DIR"

  GENO_FILE="${EIGENSTRAT_PREFIX}.geno"
  SNP_FILE="${EIGENSTRAT_PREFIX}.snp"
  IND_FILE="${EIGENSTRAT_PREFIX}.ind"
  EVEC_FILE="${PCA_DIR}/${BASENAME}.pca.evec"
  EVAL_FILE="${PCA_DIR}/${BASENAME}.pca.eval"
  PARFILE="${PCA_DIR}/${BASENAME}.smartpca.par"
  LOG_FILE="${PCA_DIR}/${BASENAME}.smartpca.log"

  cat > "$PARFILE" <<EOF
genotypename:    ${GENO_FILE}
snpname:         ${SNP_FILE}
indivname:       ${IND_FILE}
evecoutname:     ${EVEC_FILE}
evaloutname:     ${EVAL_FILE}
altnormstyle:    NO
numoutevec:      10
numoutlieriter:  0
numoutlierevec:  2
outliersigmathresh: 6.0
numchrom:        ${NUMCHROM}
blgsize:         0.005
EOF

  smartpca -p "$PARFILE" > "$LOG_FILE"
)

projection() (

  mkdir -p "$PROJECTED_DIR"

  GENO_FILE="${EIGENSTRAT_PREFIX}.geno"
  SNP_FILE="${EIGENSTRAT_PREFIX}.snp"
  IND_FILE="${EIGENSTRAT_PREFIX}.ind"
  EVEC_FILE="${PROJECTED_DIR}/${BASENAME}.${PROJECT_TAG}.pca.evec"
  EVAL_FILE="${PROJECTED_DIR}/${BASENAME}.${PROJECT_TAG}.pca.eval"
  PARFILE="${PROJECTED_DIR}/${BASENAME}.${PROJECT_TAG}.smartpca.par"
  LOG_FILE="${PROJECTED_DIR}/${BASENAME}.${PROJECT_TAG}.smartpca.log"

  cat > "$PARFILE" <<EOF
genotypename:    ${GENO_FILE}
snpname:         ${SNP_FILE}
indivname:       ${IND_FILE}
evecoutname:     ${EVEC_FILE}
evaloutname:     ${EVAL_FILE}
altnormstyle:    NO
numoutevec:      10
numoutlieriter:  0
numoutlierevec:  2
outliersigmathresh: 6.0
qtmode:          0
poplistname:     ${POPLIST_FILE}
lsqproject:      YES
numchrom:        ${NUMCHROM}
blgsize:         0.005
EOF

  smartpca -p "$PARFILE" > "$LOG_FILE"
)

admixture() (

  mkdir -p "$ADMIXTURE_DIR"

  INPUT_BED="${PLINK_PREFIX}.bed"
  INPUT_BIM="${PLINK_PREFIX}.bim"
  INPUT_FAM="${PLINK_PREFIX}.fam"

  if [[ ! -s "$INPUT_BED" || ! -s "$INPUT_BIM" || ! -s "$INPUT_FAM" ]]; then
    exit 1
  fi

  for K in $(seq "$K_MIN" "$K_MAX"); do
    (
      cd "$ADMIXTURE_DIR"

      admixture \
        --cv \
        "$INPUT_BED" \
        "$K" \
        -j"$THREADS" \
        > "${DATASET_LABEL}_admixture_k${K}.log"
    )
  done
)

fst() (

  mkdir -p "$FST_DIR"

  GENO_FILE="${EIGENSTRAT_PREFIX}.geno"
  SNP_FILE="${EIGENSTRAT_PREFIX}.snp"
  IND_FILE="${EIGENSTRAT_PREFIX}.ind"
  PARFILE="${FST_DIR}/${BASENAME}.fst.par"
  LOG_FILE="${FST_DIR}/${BASENAME}.fst.log"

  cat > "$PARFILE" <<EOF
genotypename:    ${GENO_FILE}
snpname:         ${SNP_FILE}
indivname:       ${IND_FILE}
fstonly:         YES
numchrom:        ${NUMCHROM}
blgsize:         0.005
EOF

  smartpca -p "$PARFILE" > "$LOG_FILE"
)

case "${1:-all}" in
  all) pca; projection; admixture; fst ;;
  pca) pca ;;
  projection) projection ;;
  admixture) admixture ;;
  fst) fst ;;
  *) printf 'Usage: %s [all|pca|projection|admixture|fst]\n' "$0" >&2; exit 2 ;;
esac
