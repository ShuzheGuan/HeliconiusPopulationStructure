#!/usr/bin/env python3
"""Ascertain diagnostic SNP and indel alleles for the DR heatmaps."""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
from cyvcf2 import VCF


MELP_ANCHORS = ("melp_postman", "cydno_pachinus", "pardalinus")
ERATO_ANCHORS = ("erato_dennis_ray", "erato_postman")
REGIONS = {
    "melp": "Hmel218003o:768876-820397",
    "erato": "Herato1801:1352174-1425981",
}


def read_groups(path):
    groups = {}
    seen = set()
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            group, sample = row["group"], row["sample_id"]
            if not group or not sample or sample in seen:
                raise ValueError(f"Empty group/sample or duplicate sample: {row}")
            groups.setdefault(group, []).append(sample)
            seen.add(sample)
    if not groups:
        raise ValueError("The group table is empty")
    return groups


def explicit(allele):
    return bool(allele) and all(base in "ACGT" for base in allele)


def genotypes(record, order):
    calls = record.genotype.array()[order]
    if calls.shape != (len(order), 3):
        raise ValueError(f"Expected diploid calls at {record.CHROM}:{record.POS}")
    return calls[:, :2]


def region_records(vcf, region):
    contig, limits = region.rsplit(":", 1)
    start, end = map(int, limits.split("-"))
    if not 0 < start <= end:
        raise ValueError(f"Invalid inclusive region: {region}")
    return (record for record in vcf(region)
            if record.CHROM == contig and start <= record.POS <= end)


def json_field(value):
    return json.dumps(value, separators=(",", ":"))


def diagnostic(vcf, args, order, groups, members, writer):
    anchors = MELP_ANCHORS if args.panel == "melp" else ERATO_ANCHORS
    indices = [members[group] for group in anchors]
    minimums = [max(10, (len(group) + 1) // 2) for group in indices]
    roles = "ABC"
    sample_columns = [f"{group}__{sample}" for group in groups for sample in groups[group]]

    if args.panel == "melp":
        header = ["variant_type", "allele_id", "CHROM", "POS", "allele_sequence",
                  "allele_indices", "allele_length_bp", "site_alleles", "site_allele_lengths",
                  "reference_end", "diagnostic_groups", "all_individuals_called",
                  "all_individuals_missing_fraction"]
        for role in roles:
            header += [f"{role}_{stat}" for stat in (
                "allele_frequency", "called_individuals", "called_alleles", "missing_fraction",
                "other_groups_allele_frequency", "signed_AF_difference",
            )]
        header += [f"{a}_minus_{b}_AF" for a in roles for b in roles if a != b]
    else:
        header = ["variant_type", "site_id", "CHROM", "POS", "reference_end", "DR_enriched_allele",
                  "postman_allele", "site_alleles", "site_allele_lengths", "DR_allele_frequency",
                  "postman_allele_frequency", "DR_minus_postman_AF", "DR_called_individuals",
                  "postman_called_individuals", "all_individuals_called",
                  "all_individuals_missing_fraction"]
    writer.writerow(header + sample_columns)

    for record in region_records(vcf, args.region or REGIONS[args.panel]):
        if not explicit(record.REF):
            continue
        alleles = [record.REF, *record.ALT]
        allowed = np.array([explicit(allele) for allele in alleles])
        codes = {}
        for i, allele in enumerate(alleles):
            if allowed[i]:
                codes.setdefault(allele, []).append(i)
        if len(codes) < 2 or (args.panel == "erato" and len(codes) != 2):
            continue
        calls = genotypes(record, order)
        valid = (calls >= 0).all(axis=1) & allowed[np.maximum(calls, 0)].all(axis=1)
        called = [int(valid[ix].sum()) for ix in indices]
        if any(n < minimum for n, minimum in zip(called, minimums)):
            continue
        context = json_field(alleles)
        lengths = json_field([len(a) if explicit(a) else None for a in alleles])
        key = f"{record.CHROM}:{record.POS}:{context}"
        end = record.POS + len(record.REF) - 1
        all_called = int(valid.sum())
        missing = 1 - float(valid.mean())

        if args.panel == "erato":
            first, second = codes
            if len(first) == len(second) == 1:
                kind = "SNP"
            elif len(first) != len(second):
                kind = "INDEL"
            else:
                continue
            dosage = np.isin(calls, codes[first]).sum(axis=1)
            dr, postman = [dosage[ix][valid[ix]].sum() / (2 * n)
                           for ix, n in zip(indices, called)]
            if dr - postman > 0.9:
                pass
            elif postman - dr > 0.9:
                first, second = second, first
                dr, postman = 1 - dr, 1 - postman
                dosage = 2 - dosage
            else:
                continue
            row = [kind, key, record.CHROM, record.POS, end, first, second, context, lengths,
                   dr, postman, dr - postman, *called, all_called, missing]
            writer.writerow(row + [int(d) if ok else "NA" for d, ok in zip(dosage, valid)])
            continue

        n_bases = sum(len(a) == 1 for a in codes)
        ref_len = len(record.REF)
        has_indel = any(len(a) != ref_len for a in codes)
        sizes = [2 * n for n in called]
        for allele, allele_codes in codes.items():
            kinds = []
            if ref_len == len(allele) == 1 and n_bases >= 2:
                kinds.append("SNP")
            if len(allele) != ref_len or (allele == record.REF and has_indel):
                kinds.append("INDEL")
            if not kinds:
                continue
            dosage = np.isin(calls, allele_codes).sum(axis=1)
            counts = [int(dosage[ix][valid[ix]].sum()) for ix in indices]
            hits = []
            for i in range(3):
                if all(10 * (counts[i] * sizes[j] - counts[j] * sizes[i])
                       > 9 * sizes[i] * sizes[j] for j in range(3) if j != i):
                    hits.append(roles[i])
            if not hits:
                continue
            frequencies = [ac / n for ac, n in zip(counts, sizes)]
            row = [";".join(kinds), f"{key}:ALLELE={allele}", record.CHROM, record.POS,
                   allele, ",".join(map(str, allele_codes)), len(allele), context, lengths,
                   end, ";".join(hits), all_called, missing]
            for i, freq in enumerate(frequencies):
                pooled = (sum(counts) - counts[i]) / (sum(sizes) - sizes[i])
                row += [freq, called[i], sizes[i], 1 - called[i] / len(indices[i]),
                        pooled, freq - pooled]
            row += [frequencies[i] - frequencies[j] for i in range(3) for j in range(3) if i != j]
            writer.writerow(row + [int(d) if ok else "NA" for d, ok in zip(dosage, valid)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", choices=REGIONS, required=True)
    parser.add_argument("--vcf", required=True, type=Path)
    parser.add_argument("--groups", required=True, type=Path, help="TSV with group and sample_id")
    parser.add_argument("--region", help="1-based inclusive contig:start-end (default: panel DR interval)")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    groups = read_groups(args.groups)
    anchors = MELP_ANCHORS if args.panel == "melp" else ERATO_ANCHORS
    if missing := set(anchors) - groups.keys():
        parser.error(f"Missing anchor groups: {', '.join(sorted(missing))}")
    vcf = VCF(str(args.vcf))
    samples = [sample for group in groups.values() for sample in group]
    lookup = {sample: i for i, sample in enumerate(vcf.samples)}
    if missing := set(samples) - lookup.keys():
        raise ValueError(f"Samples missing from VCF: {', '.join(sorted(missing))}")
    order = np.array([lookup[sample] for sample in samples])
    offsets = np.r_[0, np.cumsum([len(group) for group in groups.values()])]
    members = {group: np.arange(offsets[i], offsets[i + 1]) for i, group in enumerate(groups)}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        diagnostic(vcf, args, order, groups, members, writer)
    vcf.close()
    print(f"Wrote {args.out} ({args.panel} panel, {len(samples)} samples)", file=sys.stderr)


if __name__ == "__main__":
    main()
