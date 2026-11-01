#!/usr/bin/env bash
set -euo pipefail

# Purpose: Prepare coordinates and estimate pairwise psi.
# Edit the settings below; run with all or one of the stage names.

PLINK_PREFIX="<path/to/focal_polarized_plink_prefix_without_extension>"
PLINK_BED="${PLINK_PREFIX}.bed"
COORDINATES_TSV="<path/to/sample_coordinates.tsv>"
POPULATION_TSV="<path/to/sample_population_labels.tsv>"
COORDS_TSV="<path/to/coords.tsv>"
OUTPUT_PSI_CSV="<path/to/psi_matrix.csv>"
PLOIDY=2

coordinates() (

  mkdir -p "$(dirname "$COORDS_TSV")"

  export PLINK_PREFIX COORDINATES_TSV POPULATION_TSV COORDS_TSV

  Rscript - <<'RSCRIPT'
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

fam <- read_table(
  paste0(Sys.getenv("PLINK_PREFIX"), ".fam"),
  col_names = c("fid", "id", "father", "mother", "sex", "phenotype"),
  show_col_types = FALSE
)

coords <- read_tsv(Sys.getenv("COORDINATES_TSV"), show_col_types = FALSE) |>
  mutate(id = as.character(id))

pops <- read_tsv(
  Sys.getenv("POPULATION_TSV"),
  col_names = c("id", "pop"),
  show_col_types = FALSE
) |>
  mutate(id = as.character(id), pop = as.character(pop))

coords |>
  inner_join(fam |> select(id), by = "id") |>
  inner_join(pops, by = "id") |>
  transmute(
    id,
    longitude = as.numeric(longitude),
    latitude = as.numeric(latitude),
    outgroup = 0L,
    region = pop,
    pop
  ) |>
  filter(!is.na(longitude), !is.na(latitude)) |>
  write_tsv(Sys.getenv("COORDS_TSV"))
RSCRIPT
)

psi() (

  [[ -s "$PLINK_BED" ]] || exit 1
  [[ -s "$COORDS_TSV" ]] || exit 1

  OUTPUT_DIR="$(dirname "$OUTPUT_PSI_CSV")"
  mkdir -p "$OUTPUT_DIR"

  export PLINK_BED COORDS_TSV OUTPUT_PSI_CSV PLOIDY

  Rscript - <<'RSCRIPT'
suppressPackageStartupMessages({
  library(rangeExpansion)
  library(readr)
  library(tibble)
})

plink_bed <- Sys.getenv("PLINK_BED")
coords_tsv <- Sys.getenv("COORDS_TSV")
output_psi_csv <- Sys.getenv("OUTPUT_PSI_CSV")
ploidy <- as.integer(Sys.getenv("PLOIDY"))

raw <- rangeExpansion::load.data(
  plink.file = plink_bed,
  coords.file = coords_tsv,
  ploidy = ploidy,
  sep = "\t"
)

pop_obj <- rangeExpansion::make.pop(raw, ploidy = ploidy)
psi <- rangeExpansion::get.all.psi(pop_obj)
pop_order <- unique(as.character(pop_obj$coords$pop))

if (is.null(rownames(psi)) || is.null(colnames(psi))) {
  rownames(psi) <- pop_order
  colnames(psi) <- pop_order
}

psi <- psi[pop_order, pop_order, drop = FALSE]
diag(psi) <- 0

readr::write_csv(
  tibble::rownames_to_column(as.data.frame(psi), var = "pop"),
  output_psi_csv
)
RSCRIPT
)

case "${1:-all}" in
  all) coordinates; psi ;;
  coordinates) coordinates ;;
  psi) psi ;;
  *) printf 'Usage: %s [all|coordinates|psi]\n' "$0" >&2; exit 2 ;;
esac
