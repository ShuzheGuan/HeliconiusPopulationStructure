#!/usr/bin/env bash
set -euo pipefail

# Purpose: Calculate windowed pi/FST/dxy and Tajima's D.
# Edit the settings below; run with all or one of the stage names.

VCF="<path/to/highconfidence_invariant_and_biallelic_sites.vcf.gz>"
POPULATIONS_TSV="<path/to/sample_population_labels.tsv>"
OUTPUT_ROOT="<path/to/population_statistics_output_dir>"
OUTPUT_PREFIX="<output_prefix>"
PIXY_DIR="${OUTPUT_ROOT}/pixy"
TAJIMA_DIR="${OUTPUT_ROOT}/tajimas_d"
WINDOW_SIZE=50000
MIN_SITES=3
THREADS=32

pixy() (

  mkdir -p "$PIXY_DIR"

  [[ -s "$VCF" ]] || exit 1
  [[ -s "${VCF}.tbi" || -s "${VCF}.csi" ]] || exit 1
  [[ -s "$POPULATIONS_TSV" ]] || exit 1

  pixy \
    --vcf "$VCF" \
    --populations "$POPULATIONS_TSV" \
    --window_size "$WINDOW_SIZE" \
    --n_cores "$THREADS" \
    --stats pi fst dxy \
    --output_folder "$PIXY_DIR" \
    --output_prefix "$OUTPUT_PREFIX"
)

tajimas_d() (

  mkdir -p "$TAJIMA_DIR"
  export VCF POPULATIONS_TSV TAJIMA_DIR OUTPUT_PREFIX WINDOW_SIZE MIN_SITES

  python3 - <<'PY'
import gzip
import os
import re

import allel
import numpy as np
import pandas as pd

vcf = os.environ["VCF"]
pop_tsv = os.environ["POPULATIONS_TSV"]
out_dir = os.environ["TAJIMA_DIR"]
prefix = os.environ["OUTPUT_PREFIX"]
window_size = int(os.environ["WINDOW_SIZE"])
min_sites = int(os.environ["MIN_SITES"])

def clean(x):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(x)).strip("_")

def vcf_samples(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                return line.rstrip().split("\t")[9:]
    raise RuntimeError("VCF header not found")

pops = pd.read_csv(pop_tsv, sep="\t", header=None, names=["sample", "population"], dtype=str).dropna()
samples_in_vcf = set(vcf_samples(vcf))
rows_all = []

for pop, table in pops.groupby("population", sort=True):
    samples = [s for s in table["sample"] if s in samples_in_vcf]
    rows = []

    callset = allel.read_vcf(vcf, samples=samples, fields=["variants/CHROM", "variants/POS", "calldata/GT"])
    chroms = callset["variants/CHROM"]
    positions = callset["variants/POS"].astype(int)
    genotypes = allel.GenotypeArray(callset["calldata/GT"])

    for chrom in sorted(set(chroms)):
        idx = chroms == chrom
        pos = positions[idx]
        ac = genotypes.compress(idx, axis=0).count_alleles(max_allele=1)
        stop = int(pos.max())
        tajd, windows, counts = allel.windowed_tajima_d(pos, ac, size=window_size, start=1, stop=stop)
        tajd = np.asarray(tajd, dtype=float)
        tajd[np.asarray(counts) < min_sites] = np.nan
        rows.append(pd.DataFrame({
            "population": pop,
            "chrom": chrom,
            "window_start": windows[:, 0],
            "window_end": windows[:, 1],
            "variant_count": counts,
            "tajimasD": tajd,
        }))

    out = pd.concat(rows, ignore_index=True)
    out.to_csv(os.path.join(out_dir, f"{prefix}_{clean(pop)}_{window_size}bp_tajimas_d.tsv"), sep="\t", index=False)
    rows_all.append(out)

pd.concat(rows_all, ignore_index=True).to_csv(
    os.path.join(out_dir, f"{prefix}_{window_size}bp_tajimas_d_all_populations.tsv"),
    sep="\t",
    index=False,
)
PY
)

case "${1:-all}" in
  all) pixy; tajimas_d ;;
  pixy) pixy ;;
  tajimas_d) tajimas_d ;;
  *) printf 'Usage: %s [all|pixy|tajimas_d]\n' "$0" >&2; exit 2 ;;
esac
