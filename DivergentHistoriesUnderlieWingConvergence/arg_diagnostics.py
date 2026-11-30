#!/usr/bin/env python3
"""Measure whole-interval diversity-fit error for sampled SINGER ARGs."""

import argparse
import csv
import sys
from pathlib import Path

import numpy as np
import tskit
from cyvcf2 import VCF


def observed_diversity(path, samples, start, end, contig):
    vcf = VCF(str(path))
    if vcf.samples != samples:
        raise ValueError("Sample order does not match the phased input")
    n = 2 * len(samples)
    total = 0.0
    for record in vcf:
        gt = record.genotype.array()
        if (record.CHROM != contig or not start <= record.POS < end
                or gt.shape != (len(samples), 3)
                or not np.isin(gt[:, :2], (0, 1)).all() or not gt[:, 2].all()):
            raise ValueError(f"Unexpected record or genotype at {record.CHROM}:{record.POS}")
        copies = int(gt[:, :2].sum())
        total += 2 * copies * (n - copies) / (n * (n - 1))
    vcf.close()
    return total / (end - start)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trees", nargs="+", required=True, type=Path)
    parser.add_argument("--vcf", required=True, type=Path, help="Original phased SINGER input")
    parser.add_argument("--samples", required=True, type=Path, help="Sample IDs in original VCF order")
    parser.add_argument("--chromosome", required=True, type=int, help="Chromosome number for output")
    parser.add_argument("--mutation-rate", type=float, default=2.9e-9)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if not np.isfinite(args.mutation_rate) or args.mutation_rate <= 0:
        parser.error("Mutation rate must be finite and positive")
    if args.out.exists():
        raise FileExistsError(args.out)
    samples = args.samples.read_text().splitlines()
    if not samples or len(set(samples)) != len(samples):
        raise ValueError("Missing or repeated samples")
    rows = {}
    reference = None
    for path in args.trees:
        ts = tskit.load(path)
        metadata = ts.metadata
        interval = (metadata["genomic_start"], metadata["genomic_end"], metadata["contig"])
        if reference is None:
            reference = interval
            observed = observed_diversity(args.vcf, samples, *interval)
            if observed <= 0:
                raise ValueError("Observed diversity must be positive")
        if interval != reference or ts.sequence_length != interval[1] - interval[0]:
            raise ValueError(f"Genomic intervals differ: {path}")
        if ts.num_samples != 2 * len(samples) or ts.time_units != "generations" or ts.num_sites == 0:
            raise ValueError(f"Unexpected sample count, time units or site count: {path}")
        draw = metadata["arg_index"]
        if draw in rows:
            raise ValueError(f"Repeated ARG index {draw}")
        np.testing.assert_allclose(ts.diversity(mode="site"), observed, rtol=1e-8, atol=1e-12)
        predicted = args.mutation_rate * ts.diversity(mode="branch")
        rows[draw] = 100 * abs(predicted - observed) / observed
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["chr", "sample_id", "pi_mismatch_pct"])
        writer.writerows([args.chromosome, draw, rows[draw]] for draw in sorted(rows))
    print(f"Wrote {args.out} ({len(rows)} ARG draws)", file=sys.stderr)


if __name__ == "__main__":
    main()
