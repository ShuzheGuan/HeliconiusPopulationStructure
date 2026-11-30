#!/usr/bin/env Rscript
# Build unrooted population NJ trees with support from 100 delete-block trees.
# Use the full-SNP backbone by default or the recorded backbone if supplied.
suppressPackageStartupMessages(library(adegenet))
suppressPackageStartupMessages(library(ape))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L || length(args) > 3L) {
  stop("Usage: Rscript population_nj.R nj_tasks.tsv OUT_DIR [backbone_selection.tsv]")
}
out <- args[2]
if (dir.exists(out) && length(list.files(out, all.files = TRUE, no.. = TRUE))) {
  stop("Use an empty output directory")
}
data <- out
lowo <- file.path(out, "lowo_support")
dir.create(lowo, recursive = TRUE, showWarnings = FALSE)
tasks <- read.delim(args[1], check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(nrow(tasks) > 0L, !anyDuplicated(tasks$prefix))
K <- 100L
selection <- if (length(args) == 3L) read.delim(args[3], stringsAsFactors = FALSE) else NULL
write.table(data.frame(component = c("R", "adegenet", "ape"), version = c(as.character(getRversion()),
  as.character(packageVersion("adegenet")), as.character(packageVersion("ape")))), file.path(lowo,
  "software_versions.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write_tsv <- function(x, path) write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE,
  na = "NA")
# Canonicalize unrooted internal-edge splits by taking the side without the alphabetically
# first tip. Neither arbitrary Newick root nor tip order matters.
splits <- function(tree) {
  n <- length(tree$tip.label)
  alltips <- sort(tree$tip.label)
  anchor <- alltips[1]
  descend <- function(node) {
    if (node <= n)
      return(tree$tip.label[node])
    sort(unlist(lapply(tree$edge[tree$edge[, 1] == node, 2], descend), use.names = FALSE))
  }
  nodes <- tree$edge[tree$edge[, 2] > n, 2]
  rows <- lapply(nodes, function(node) {
    a <- descend(node)
    b <- setdiff(alltips, a)
    if (length(a) < 2 || length(b) < 2)
      return(NULL)
    if (anchor %in% a) {
      z <- a
      a <- b
      b <- z
    }
    data.frame(node = node, split_id = paste(sort(a), collapse = "|"), side_A = paste(sort(a),
      collapse = ","), side_B = paste(sort(b), collapse = ","))
  })
  ans <- do.call(rbind, rows)
  stopifnot(nrow(ans) == n - 3, !anyDuplicated(ans$split_id))
  ans
}
make_genpop <- function(tab, loc, allele.names, keep) {
  cols <- as.vector(rbind(2L * keep - 1L, 2L * keep))
  chosen <- loc[keep]
  gp <- new("genpop", tab = tab[, cols, drop = FALSE], loc.fac = factor(rep(chosen, each = 2),
    levels = chosen), loc.n.all = setNames(rep(2L, length(keep)), chosen), all.names = allele.names[keep],
    ploidy = 2L, type = "codom", other = list(), call = quote(population_allele_counts()))
  gp
}
summary <- list()
for (i in seq_len(nrow(tasks))) {
  task <- tasks[i, ]
  prefix <- task$prefix
  stem <- sub("_nj$", "", prefix)
  work <- file.path(lowo, stem)
  dir.create(work, showWarnings = FALSE)
  counts <- read.delim(task$allele_counts, check.names = FALSE, stringsAsFactors = FALSE)
  sizes <- read.delim(task$population_sizes, check.names = FALSE, stringsAsFactors = FALSE)
  groups <- sizes$population
  L <- nrow(counts)
  n <- length(groups)
  stopifnot(L == task$SNPs, n == task$populations, L >= K, !anyDuplicated(counts$site_id),
    all(diff(counts$POS) > 0))
  tab <- do.call(rbind, lapply(groups, function(g) as.vector(t(as.matrix(counts[, c(paste0(g,
    "_REF_count"), paste0(g, "_ALT_count"))])))))
  storage.mode(tab) <- "double"
  rownames(tab) <- groups
  loc <- sprintf("s%06d", seq_len(L))
  colnames(tab) <- as.vector(rbind(paste0(loc, ".REF"), paste0(loc, ".ALT")))
  allele.names <- setNames(lapply(seq_len(L), function(j) c(counts$REF[j], counts$ALT[j])),
    loc)
  expected <- 2 * sizes$individuals
  stopifnot(all(tab[, seq(1, 2 * L, 2)] + tab[, seq(2, 2 * L, 2)] == expected))
  gp <- make_genpop(tab, loc, allele.names, seq_len(L))
  stopifnot(validObject(gp))
  distance <- dist.genpop(gp, method = 2)
  dm <- as.matrix(distance)
  freq <- tab/rep(expected, times = ncol(tab))
  affinity <- tcrossprod(sqrt(freq))
  direct <- 1 - affinity/L
  diag(direct) <- 0
  direct <- sqrt(pmax(direct, 0))
  stopifnot(all(is.finite(dm)), max(abs(dm - direct)) < 1e-10)
  write_tsv(data.frame(population = rownames(dm), dm, check.names = FALSE), file.path(data,
    paste0(stem, ".nj.edwards_distance.tsv")))
  write_tsv(data.frame(population = rownames(dm), dm, check.names = FALSE), file.path(data,
    paste0(stem, ".full_snp.edwards_distance.tsv")))
  backbone <- nj(distance)
  stopifnot(!is.rooted(backbone), setequal(backbone$tip.label, groups))
  fullbackbone <- backbone
  fullsplits <- splits(backbone)
  presence <- matrix(FALSE, nrow(fullsplits), K)
  colnames(presence) <- sprintf("omit_block_%03d", seq_len(K))
  # Ascending SNP order, deterministic near-equal counts; no physical-length bins.
  block_sizes <- rep(L%/%K, K)
  if (L%%K > 0)
    block_sizes[seq_len(L%%K)] <- block_sizes[seq_len(L%%K)] + 1L
  block <- rep(seq_len(K), times = block_sizes)
  stopifnot(length(block) == L, max(block_sizes) - min(block_sizes) <= 1, all(block_sizes >
    0))
  windows <- do.call(rbind, lapply(seq_len(K), function(k) {
    ix <- which(block == k)
    data.frame(block = k, SNPs = length(ix), first_SNP_index = min(ix), last_SNP_index = max(ix),
      first_POS = counts$POS[min(ix)], last_POS = counts$POS[max(ix)], retained_SNPs = L -
        length(ix))
  }))
  write_tsv(windows, file.path(work, paste0(stem, ".blocks.tsv")))
  write_tsv(data.frame(site_id = counts$site_id, CHROM = counts$CHROM, POS = counts$POS, block = block),
    file.path(work, paste0(stem, ".snp_blocks.tsv")))
  reps <- vector("list", K)
  formula_error <- 0
  for (k in seq_len(K)) {
    omitted <- which(block == k)
    keep <- which(block != k)
    d <- dist.genpop(make_genpop(tab, loc, allele.names, keep), method = 2)
    # Independently check each delete-block distance using additive affinities.
    cols <- as.vector(rbind(2L * omitted - 1L, 2L * omitted))
    check <- 1 - (affinity - tcrossprod(sqrt(freq[, cols, drop = FALSE])))/length(keep)
    diag(check) <- 0
    check <- sqrt(pmax(check, 0))
    err <- max(abs(as.matrix(d) - check))
    stopifnot(err < 1e-10, all(is.finite(as.matrix(d))))
    formula_error <- max(formula_error, err)
    write_tsv(data.frame(population = groups, as.matrix(d), check.names = FALSE), file.path(work,
      sprintf("%s.lowo_%03d.edwards_distance.tsv", stem, k)))
    tr <- nj(d)
    stopifnot(!is.rooted(tr), setequal(tr$tip.label, groups))
    keys <- splits(tr)$split_id
    presence[, k] <- fullsplits$split_id %in% keys
    reps[[k]] <- tr
    write.tree(tr, file.path(work, sprintf("%s.lowo_%03d.tre", stem, k)), digits = 17)
  }
  class(reps) <- "multiPhylo"
  write.tree(reps, file.path(work, paste0(stem, ".lowo_replicates.tre")), digits = 17)
  write.tree(fullbackbone, file.path(work, paste0(stem, ".full_snp_backbone.tre")), digits = 17)
  selected_block <- 0L
  if (!is.null(selection)) {
    row <- selection[selection$prefix == stem, , drop = FALSE]
    stopifnot(nrow(row) == 1)
    stopifnot(row$omitted_block %in% 0:K)
    selected_block <- as.integer(row$omitted_block)
  }
  if (selected_block > 0L) {
    backbone <- reps[[selected_block]]
    fullsplits <- splits(backbone)
    stopifnot(file.copy(file.path(work, sprintf("%s.lowo_%03d.edwards_distance.tsv", stem,
      selected_block)), file.path(data, paste0(stem, ".nj.edwards_distance.tsv")), overwrite = TRUE))
    presence <- vapply(reps, function(tr) fullsplits$split_id %in% splits(tr)$split_id,
      logical(nrow(fullsplits)))
    # vapply returns a vector when a four-tip tree has only one internal split.
    dim(presence) <- c(nrow(fullsplits), K)
    colnames(presence) <- sprintf("omit_block_%03d", seq_len(K))
  }
  retained <- rowSums(presence)
  support <- 100 * retained/K
  backbone$node.label <- rep("", backbone$Nnode)
  backbone$node.label[fullsplits$node - n] <- format(support, trim = TRUE, scientific = FALSE)
  fullsplits$retained_replicates <- retained
  fullsplits$total_replicates <- K
  fullsplits$support_percent <- support
  write_tsv(fullsplits, file.path(work, paste0(stem, ".split_support.tsv")))
  write_tsv(data.frame(split_id = fullsplits$split_id, presence * 1L, check.names = FALSE),
    file.path(work, paste0(stem, ".split_presence.tsv")))
  target <- file.path(out, paste0(stem, ".nj.tre"))
  write.tree(backbone, target, digits = 17)
  saved <- read.tree(target)
  ss <- splits(saved)
  stopifnot(!is.rooted(saved), setequal(saved$tip.label, groups))
  stopifnot(all(as.numeric(saved$node.label[ss$node - n]) == support[match(ss$split_id, fullsplits$split_id)]))
  # Independent ape bipartition counting: unrooted split support, not rooted clades.
  ape_counts <- prop.clades(backbone, reps, rooted = FALSE)
  stopifnot(all(ape_counts[fullsplits$node - n] == retained))
  summary[[i]] <- data.frame(prefix = stem, backbone_omitted_block = selected_block, backbone_SNPs = L -
    if (selected_block > 0L)
      block_sizes[selected_block] else 0L, individuals = task$individuals, populations = n, SNPs = L, blocks = K, minimum_block_SNPs = min(block_sizes),
    maximum_block_SNPs = max(block_sizes), internal_splits = nrow(fullsplits), minimum_support = min(support),
    maximum_support = max(support), negative_backbone_branches = sum(backbone$edge.length <
      0), max_LOWO_formula_error = formula_error)
}
summary_path <- file.path(lowo, "lowo_summary.tsv")
updated_summary <- do.call(rbind, summary)
write_tsv(updated_summary, summary_path)
writeLines(capture.output(sessionInfo()), file.path(lowo, "R_sessionInfo.txt"))
message(sprintf("Wrote %s (%d NJ trees, %d support replicates per tree)", out, nrow(tasks), K))
