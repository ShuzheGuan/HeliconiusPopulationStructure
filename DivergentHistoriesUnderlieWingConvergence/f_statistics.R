#!/usr/bin/env Rscript

# Precompute f2 blocks; downstream f-statistic tests are not included here.
suppressPackageStartupMessages(library(admixtools))

data_prefix <- "<path/to/eigenstrat_prefix_without_extension>"
pop_file <- "<path/to/population_list.txt>"
out_dir <- "<path/to/f2_blocks_output_dir>"
blgsize <- 5e5
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pops <- readLines(pop_file, warn = FALSE)
pops <- pops[nzchar(pops)]

extract_f2(
  data_prefix,
  out_dir,
  pops = pops,
  auto_only = FALSE,
  blgsize = blgsize
)
