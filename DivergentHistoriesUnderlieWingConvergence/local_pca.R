#!/usr/bin/env Rscript
# Embed distances between local PC summaries in two MDS dimensions.

suppressPackageStartupMessages({
  library(lostruct)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L || length(args) > 5L) {
  stop("Usage: Rscript local_pca.R DOSAGES.tsv OUT_DIR [N_PCS=2] [SNPS_PER_WINDOW=1000] [DISTANCE_PCS=2]")
}
defaults <- c("2", "1000", "2")
defaults[seq_len(length(args) - 2L)] <- args[-c(1, 2)]
input_file <- args[1]
out_dir    <- args[2]
k_pcs      <- as.integer(defaults[1])
win_size   <- as.integer(defaults[2])
npc_dist   <- as.integer(defaults[3])

prefix <- sub("\\.geno\\.matrix$", "", basename(input_file))
out_prefix <- file.path(out_dir, paste0(prefix, "_mds"))

stopifnot(all(is.finite(c(k_pcs, win_size, npc_dist))), k_pcs > 0L,
          win_size > 0L, npc_dist > 0L, npc_dist <= k_pcs)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (file.exists(paste0(out_prefix, ".tsv"))) stop("Output already exists")

x <- as.matrix(
  read.table(
    input_file,
    header = FALSE,
    sep = "\t",
    na.strings = "NA",
    check.names = FALSE
  )
)
mode(x) <- "numeric"

pcs <- eigen_windows(x, win = win_size, k = k_pcs)
pcd <- pc_dist(pcs, npc = npc_dist)
mds <- cmdscale(pcd, k = 2)

write.table(
  mds,
  file = paste0(out_prefix, ".tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

message(sprintf("Wrote %s.tsv (%d windows)", out_prefix, nrow(mds)))
