#!/usr/bin/env python3
"""Export population allele counts from the complete, phased biallelic SNP panel."""

import argparse
import csv
import sys
from pathlib import Path

import numpy as np
from cyvcf2 import VCF

from locus_alleles import genotypes, read_groups


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True, type=Path)
    parser.add_argument("--groups", required=True, type=Path, help="TSV with group and sample_id")
    parser.add_argument("--region", required=True, help="1-based inclusive contig:start-end")
    parser.add_argument("--prefix", required=True, help="Unique dataset name for the NJ output")
    parser.add_argument("--out-dir", required=True, type=Path)
    args = parser.parse_args()
    groups = read_groups(args.groups)
    samples = [sample for group in groups.values() for sample in group]
    sizes = np.array([len(group) for group in groups.values()])
    labels = np.repeat(np.arange(len(groups)), sizes)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    counts = (args.out_dir / f"{args.prefix}.allele_counts.tsv").resolve()
    populations = (args.out_dir / f"{args.prefix}.population_sizes.tsv").resolve()
    tasks = args.out_dir / f"{args.prefix}.nj_tasks.tsv"
    for output in (counts, populations, tasks):
        if output.exists():
            raise FileExistsError(output)

    vcf = VCF(str(args.vcf), samples=samples)
    if len(vcf.samples) != len(samples) or set(vcf.samples) != set(samples):
        raise ValueError("Sample IDs in the group table and selected VCF differ")
    lookup = {sample: i for i, sample in enumerate(vcf.samples)}
    order = [lookup[sample] for sample in samples]
    fields = [f"{group}_{allele}_count" for group in groups for allele in ("REF", "ALT")]
    chrom, coordinates = args.region.rsplit(":", 1)
    start, end = (int(value) for value in coordinates.split("-"))
    last, n_snps = 0, 0
    with counts.open("x", newline="") as handle:
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        out.writerow(["site_id", "CHROM", "POS", "REF", "ALT", *fields])
        for record in vcf(args.region):
            if not start <= record.POS <= end:
                continue
            alleles = [record.REF, *record.ALT]
            if record.CHROM != chrom or record.POS <= last or len(alleles) != 2:
                raise ValueError(f"Expected sorted unique biallelic records at {record.CHROM}:{record.POS}")
            if not all(allele in ("A", "C", "G", "T") for allele in alleles):
                raise ValueError(f"Expected an explicit SNP at {record.CHROM}:{record.POS}")
            calls = genotypes(record, order)
            if not np.isin(calls, (0, 1)).all():
                raise ValueError(f"Incomplete or non-diploid genotypes at {record.CHROM}:{record.POS}")
            alternate = np.bincount(labels, weights=calls.sum(axis=1), minlength=len(groups)).astype(int)
            values = np.column_stack((2 * sizes - alternate, alternate)).ravel()
            site = f"{record.CHROM}:{record.POS}:{alleles[0]}:{alleles[1]}"
            out.writerow([site, record.CHROM, record.POS, *alleles, *values])
            last = record.POS
            n_snps += 1
    vcf.close()
    if n_snps < 100:
        raise ValueError("At least 100 SNPs are required for the 100-block NJ analysis")
    with populations.open("x", newline="") as handle:
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        out.writerow(["population", "individuals"])
        out.writerows(zip(groups, sizes))
    with tasks.open("x", newline="") as handle:
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        out.writerow(["prefix", "individuals", "populations", "SNPs", "allele_counts", "population_sizes"])
        out.writerow([args.prefix, len(samples), len(groups), n_snps, counts, populations])
    print(f"Wrote {tasks} ({len(groups)} populations, {n_snps} SNPs)", file=sys.stderr)


if __name__ == "__main__":
    main()
