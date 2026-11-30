#!/usr/bin/env python3
"""Convert one SINGER draw into a tree sequence and retain its sample mapping."""

import argparse
import csv
import io
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import tskit


# Retain the original converter's ordering correction and reconstruct mutation
# parents. Report node-time adjustments in the tree-sequence metadata.
def read_tables(nodes, branches, muts):
    node_time = np.loadtxt(nodes)
    raw = pd.read_csv(branches, sep=r"\s+", header=None, dtype=np.float64).to_numpy()
    edge = raw[raw[:, 2] >= 0]
    del raw
    times = np.zeros(len(node_time))
    prev = -1
    for k, t in enumerate(node_time):
        if t != 0:
            times[k] = max(prev + 0.0001, t)
            prev = times[k]
    tables = tskit.TableCollection(sequence_length=np.max(edge[:, 1]))
    tables.nodes.set_columns(flags=(node_time == 0).astype(np.uint32), time=times)
    parent = edge[:, 2].astype(np.int32)
    child = edge[:, 3].astype(np.int32)
    assert np.all(node_time[parent] >= node_time[child]) and np.all(edge[:, 0] < edge[:, 1])
    tables.edges.set_columns(left=edge[:, 0], right=edge[:, 1], parent=parent, child=child)
    tables.sort()
    del edge
    data = np.loadtxt(muts, dtype=np.int64, ndmin=2)
    positions, site = np.unique(data[:, 0], return_inverse=True)
    order = np.lexsort((-times[data[:, 1]], site))
    tables.sites.set_columns(
        position=positions.astype(float),
        ancestral_state=np.full(len(positions), ord("0"), dtype=np.int8),
        ancestral_state_offset=np.arange(len(positions) + 1, dtype=np.uint64),
    )
    states = data[order, 3]
    if not np.isin(states, (0, 1)).all():
        raise ValueError("Expected binary SINGER mutation states")
    tables.mutations.set_columns(
        site=site[order].astype(np.int32),
        node=data[order, 1].astype(np.int32),
        derived_state=states.astype(np.int8) + ord("0"),
        derived_state_offset=np.arange(len(data) + 1, dtype=np.uint64),
        parent=np.full(len(data), tskit.NULL, dtype=np.int32),
    )
    tables.sort()
    tables.build_index()
    tables.compute_mutation_parents()
    tables.time_units = 'generations'
    return tables, times - node_time


def verify_vcf(seq, path, samples, contig, start):
    from cyvcf2 import VCF

    vcf = VCF(str(path))
    if vcf.samples != samples:
        raise ValueError("Sample order does not match the VCF")
    n = seq.num_samples
    diversity = 0.0
    checked = 0
    variant = tskit.Variant(seq, isolated_as_missing=False)
    positions = seq.sites_position
    for j, record in enumerate(vcf):
        position = record.POS - start
        if record.CHROM != contig or not 0 <= position < seq.sequence_length:
            raise ValueError(f"VCF record lies outside the SINGER interval: {record.CHROM}:{record.POS}")
        gt = record.genotype.array()
        if gt.shape != (len(samples), 3) or not np.isin(gt[:, :2], (0, 1)).all() or not gt[:, 2].all():
            raise ValueError(f"Expected complete phased diploid biallelic SNPs at {record.POS}")
        copies = int(gt[:, :2].sum())
        diversity += 2 * copies * (n - copies) / (n * (n - 1))
        if (checked and j % 1000) or copies in (0, n) or position == 0:
            continue
        site_id = int(np.searchsorted(positions, position))
        if site_id >= seq.num_sites or positions[site_id] != position:
            raise ValueError(f"Input SNP has no mutation record at local position {position}")
        variant.decode(site_id)
        observed = np.array([int(a) for a in variant.alleles])[variant.genotypes]
        expected = gt[:, :2].ravel()
        if not (np.array_equal(observed, expected) or np.array_equal(observed, 1 - expected)):
            raise ValueError(f"Phased genotype mismatch at local position {position}")
        checked += 1
    vcf.close()
    expected_diversity = diversity / seq.sequence_length
    np.testing.assert_allclose(seq.diversity(mode="site"), expected_diversity, rtol=1e-9, atol=1e-12)
    return checked


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("nodes", "branches", "muts", "samples", "sample-map", "out"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    parser.add_argument("--contig", required=True)
    parser.add_argument("--start", required=True, type=int, help="SINGER genomic position offset")
    parser.add_argument("--end", required=True, type=int, help="Exclusive local end plus genomic offset")
    parser.add_argument("--draw", required=True, type=int)
    parser.add_argument("--label", required=True)
    parser.add_argument("--input-vcf", type=Path, help="Verify original phased input and site diversity")
    args = parser.parse_args()
    if args.out.exists():
        raise FileExistsError(args.out)
    samples = args.samples.read_text().splitlines()
    if not samples or len(set(samples)) != len(samples) or any(not s.strip() for s in samples):
        raise ValueError("Empty or repeated ID in the SINGER sample list")
    tables, adjustment = read_tables(args.nodes, args.branches, args.muts)
    if tables.sequence_length != args.end - args.start:
        raise ValueError("Sequence length does not match --start and --end")
    tables.metadata_schema = tskit.MetadataSchema.permissive_json()
    tables.metadata = {
        "label": args.label, "arg_index": args.draw, "contig": args.contig,
        "genomic_start": args.start, "genomic_end": args.end,
        "node_times_adjusted": int(np.count_nonzero(adjustment)),
        "max_node_time_adjustment_generations": float(np.max(np.abs(adjustment))),
    }
    tables.provenances.add_row(record=json.dumps({
        "operation": "SINGER to tskit",
        "tskit_version": tskit.__version__,
        "nodes": str(args.nodes), "branches": str(args.branches), "mutations": str(args.muts),
    }))
    seq = tables.tree_sequence()
    if not np.array_equal(seq.samples(), np.arange(2 * len(samples))):
        raise ValueError("Sample nodes do not match the expected consecutive diploid pairs")
    summary = f"{seq.num_samples} haplotypes"
    if args.input_vcf:
        checked = verify_vcf(seq, args.input_vcf, samples, args.contig, args.start)
        summary += f", {checked} phased sites checked"

    mapping = io.StringIO()
    writer = csv.writer(mapping, delimiter="\t", lineterminator="\n")
    writer.writerow(["node_id", "individual_id", "haplotype", "label"])
    for i, name in enumerate(samples):
        for hap in (1, 2):
            writer.writerow([2 * i + hap - 1, name, hap, f"{name}_hap{hap}"])
    expected = mapping.getvalue()
    if args.sample_map.exists():
        if args.sample_map.read_text() != expected:
            raise ValueError("Sample map differs from another draw's map")
    else:
        args.sample_map.parent.mkdir(parents=True, exist_ok=True)
        with args.sample_map.open("x") as handle:
            handle.write(expected)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("xb") as handle:
        seq.dump(handle)
    print(f"Wrote {args.out} ({summary})", file=sys.stderr)


if __name__ == "__main__":
    main()
