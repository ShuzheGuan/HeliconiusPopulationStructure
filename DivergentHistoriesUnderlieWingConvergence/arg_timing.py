#!/usr/bin/env python3
"""Summarize TMRCA and within-group pairwise coalescence across SINGER draws."""

import argparse
import csv
import itertools
import sys
from pathlib import Path

import numpy as np
import tskit


def read_nodes(mapping, groups):
    samples = {}
    with mapping.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            samples.setdefault(row["individual_id"], []).append(int(row["node_id"]))
    mapped_nodes = list(itertools.chain.from_iterable(samples.values()))
    if len(set(mapped_nodes)) != len(mapped_nodes):
        raise ValueError("Every sample node must occur once in the sample map")
    members = {}
    with groups.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            sample = row["sample_id"]
            if len(samples.get(sample, [])) != 2:
                raise ValueError(f"Expected two mapped haplotypes for {sample}")
            group = row["group"]
            if not group:
                raise ValueError("Group names must be nonempty")
            members.setdefault(group, []).extend(samples[sample])
    if not members or any(len(nodes) != len(set(nodes)) for nodes in members.values()):
        raise ValueError("Empty group table or repeated sample within a group")
    return members


def intervals(seq, start, end, width):
    offset = int(seq.metadata["genomic_start"])
    if not 0 <= start - offset < end - offset <= seq.sequence_length:
        raise ValueError(f"Requested interval lies outside tree sequence: {start}-{end}")
    starts = np.arange(start - offset, end - offset, width, dtype=float)
    return starts, np.minimum(starts + width, end - offset)


def group_tmrca(seq, nodes, starts, ends):
    # Simplification preserves node times and merges adjacent identical trees.
    small = seq.simplify(samples=nodes, filter_sites=False, record_provenance=False)
    breaks = small.breakpoints(as_array=True)
    ages = []
    for tree in small.trees():
        if tree.num_roots != 1:
            raise ValueError(f"Multiple roots in interval {tree.interval}")
        ages.append(tree.time(tree.root))
    integral = np.r_[0.0, np.cumsum(np.diff(breaks) * np.asarray(ages))]
    return (np.interp(ends, breaks, integral) - np.interp(starts, breaks, integral)) / (ends - starts)


def statistics(seq, groups, starts, ends):
    # tskit expects edges spanning the complete tree sequence.
    edges = np.unique(np.r_[0.0, starts, ends[-1], seq.sequence_length])
    indexes = np.searchsorted(edges, starts)
    result = {}
    for group, nodes in groups.items():
        tmrca = group_tmrca(seq, nodes, starts, ends)
        pairwise = seq.diversity(sample_sets=nodes, windows=edges, mode="branch")[indexes] / 2
        if np.any(pairwise > tmrca + 1e-4):
            raise ValueError(f"Mean pairwise coalescence exceeds TMRCA for {group}")
        result["tmrca_generations", group] = tmrca
        result["mean_coalescence_generations", group] = pairwise
    return result


def summarize(draws):
    bounds = np.quantile(draws, [0.025, 0.975], axis=0)
    return np.stack((np.mean(draws, axis=0), *bounds), axis=-1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trees", nargs="+", required=True, type=Path, help="Explicit retained .trees files")
    parser.add_argument("--sample-map", required=True, type=Path)
    parser.add_argument("--groups", required=True, type=Path, help="TSV with group and sample_id; groups may overlap")
    parser.add_argument("--start", required=True, type=int, help="Genomic start, 0-based")
    parser.add_argument("--end", required=True, type=int, help="Genomic end, exclusive")
    parser.add_argument("--window", type=int, default=200)
    parser.add_argument("--out-prefix", required=True, type=Path)
    args = parser.parse_args()
    if args.window <= 0:
        parser.error("Window size must be positive")
    if len({path.resolve() for path in args.trees}) != len(args.trees):
        parser.error("Repeated tree-sequence files")
    groups = read_nodes(args.sample_map, args.groups)
    sample_nodes = set(itertools.chain.from_iterable(groups.values()))

    paths = [Path(f"{args.out_prefix}.{kind}.tsv") for kind in ("windows", "interval", "draws")]
    for path in paths:
        if path.exists():
            raise FileExistsError(path)
        path.parent.mkdir(parents=True, exist_ok=True)

    rows = {}
    draw_ids = {}
    reference = None
    for path in args.trees:
        seq = tskit.load(path)
        if seq.time_units != "generations":
            raise ValueError(f"Expected node ages in generations: {path}")
        metadata = seq.metadata
        identity = (metadata["contig"], metadata["genomic_start"], seq.sequence_length)
        if reference is None:
            reference = identity
            starts, ends = intervals(seq, args.start, args.end, args.window)
        elif reference != identity:
            raise ValueError(f"Inconsistent genomic coordinates: {path}")
        if metadata["arg_index"] in draw_ids:
            raise ValueError(f"Repeated ARG index {metadata['arg_index']}")
        draw_ids[metadata["arg_index"]] = path
        if not sample_nodes.issubset(seq.samples()):
            raise ValueError(f"Mapped group node absent from {path}")
        cells = statistics(seq, groups, starts, ends)
        if any(not np.isfinite(values).all() for values in cells.values()):
            raise ValueError(f"Undefined statistic in {path}")
        for key, values in cells.items():
            rows.setdefault(key, []).append(values)

    width = ends - starts
    contig, offset, _ = reference
    fields = ["statistic", "group", "contig", "start_0based", "end_exclusive", "n_args",
              "posterior_mean", "lower95", "upper95"]
    with paths[0].open("x", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        for (stat, group), draws in rows.items():
            for start, end, summary in zip(starts, ends, summarize(draws)):
                writer.writerow([stat, group, contig, int(start + offset), int(end + offset), len(draws), *summary])

    with paths[1].open("x", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        for (stat, group), draws in rows.items():
            per_draw = np.average(draws, weights=width, axis=1)
            writer.writerow([stat, group, contig, args.start, args.end, len(draws), *summarize(per_draw)])

    with paths[2].open("x", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["arg_index", "path"])
        writer.writerows(draw_ids.items())
    print(f"Wrote {args.out_prefix}.*.tsv ({len(draw_ids)} ARG draws, {len(starts)} windows)",
          file=sys.stderr)


if __name__ == "__main__":
    main()
