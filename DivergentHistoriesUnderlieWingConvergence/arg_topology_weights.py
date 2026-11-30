#!/usr/bin/env python3
"""Exact triplet topology weights, with equal weight per overlapping local tree."""

import argparse
import csv
import sys
from functools import lru_cache
from math import prod
from pathlib import Path

import numpy as np
import tskit
from numba import njit

from arg_timing import intervals, read_nodes

TRIPLES = np.array([(0, 1, 2), (0, 2, 1), (1, 2, 0)], dtype=np.int64)


# Update counts only along affected ancestral paths at each breakpoint.
@njit(cache=True)
def sweep(pos, typ, pp, cc, times, colors, triples, anchor, bounds):
    n = len(times)
    parent = np.full(n, -1)
    head = np.full(n, -1)
    nxt = np.full(n, -1)
    prev = np.full(n, -1)
    C = np.zeros((n, 3))
    T = np.zeros((n, 3))
    dirty = np.zeros(n, np.bool_)
    todo = np.empty(n, np.int64)
    for u in range(n):
        if colors[u] >= 0:
            C[u, colors[u]] = 1
    result = np.zeros((len(bounds) - 1, 5))
    j = 0
    last = bounds[0]
    w = 0
    while j < len(pos):
        x = pos[j]
        if x > last:
            root = anchor
            while parent[root] >= 0:
                root = parent[root]
            total = 1.0
            for k in range(3):
                total *= C[root, k]
            while bounds[w + 1] <= last:
                w += 1
            r = w
            while r < len(result) and bounds[r] < x:
                for k in range(3):
                    result[r, k] += T[root, k]
                result[r, 3] += total
                result[r, 4] += 1
                r += 1
        if x == bounds[-1]:
            break
        end = j
        while end < len(pos) and pos[end] == x:
            end += 1
        nt = 0
        for h in range(j, end):
            u = pp[h]
            while u >= 0 and (not dirty[u]):
                dirty[u] = True
                todo[nt] = u
                nt += 1
                u = parent[u]
        for h in range(j, end):
            p = pp[h]
            c = cc[h]
            if typ[h] == 0:
                a = prev[c]
                b = nxt[c]
                if a >= 0:
                    nxt[a] = b
                else:
                    head[p] = b
                if b >= 0:
                    prev[b] = a
                parent[c] = -1
                prev[c] = -1
                nxt[c] = -1
            else:
                b = head[p]
                head[p] = c
                prev[c] = -1
                nxt[c] = b
                parent[c] = p
                if b >= 0:
                    prev[b] = c
        for h in range(j, end):
            u = pp[h]
            while u >= 0:
                if not dirty[u]:
                    dirty[u] = True
                    todo[nt] = u
                    nt += 1
                u = parent[u]
        ix = np.argsort(times[todo[:nt]])
        for z in ix:
            u = todo[z]
            cv = np.zeros(3)
            tv = np.zeros(3)
            if colors[u] >= 0:
                cv[colors[u]] = 1
            child = head[u]
            while child >= 0:
                for k in range(3):
                    a, b, c = triples[k]
                    tv[k] += T[child, k] + cv[a] * cv[b] * C[child, c] + C[child, a] * C[child, b] * cv[c]
                for k in range(3):
                    cv[k] += C[child, k]
                child = nxt[child]
            C[u] = cv
            T[u] = tv
            dirty[u] = False
        last = x
        j = end
    return result


def count_by_window(seq, bounds, groups):
    left, right, parent, child = seq.edges_left, seq.edges_right, seq.edges_parent, seq.edges_child
    keep = (left < bounds[-1]) & (right > bounds[0])
    left = np.maximum(left[keep], bounds[0])
    right = np.minimum(right[keep], bounds[-1])
    nodes = np.unique(np.r_[parent[keep], child[keep], *groups])
    parent = np.tile(np.searchsorted(nodes, parent[keep]), 2)
    child = np.tile(np.searchsorted(nodes, child[keep]), 2)
    positions = np.r_[right, left]
    events = np.r_[np.zeros(len(left), dtype=np.int8), np.ones(len(left), dtype=np.int8)]
    order = np.lexsort((events, positions))
    colors = np.full(len(nodes), -1, dtype=np.int64)
    for i, group in enumerate(groups):
        colors[np.searchsorted(nodes, group)] = i
    return sweep(positions[order], events[order], parent[order], child[order],
                 seq.nodes_time[nodes], colors, TRIPLES, np.searchsorted(nodes, groups[0][0]), bounds)


@lru_cache(maxsize=None)
def classify(rank):
    tree = tskit.Tree.unrank(3, rank)
    matches = [i for i, (a, b, _) in enumerate(TRIPLES) if tree.mrca(a, b) != tree.root]
    if len(matches) != 1:
        raise ValueError("Expected a resolved triplet")
    return matches[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trees", nargs="+", required=True, type=Path, help="Explicit retained .trees files")
    parser.add_argument("--sample-map", required=True, type=Path)
    parser.add_argument("--groups", required=True, type=Path, help="TSV with group and sample_id")
    parser.add_argument("--triplet", nargs=3, required=True)
    parser.add_argument("--comparison-id", required=True)
    parser.add_argument("--pair-labels", nargs=3, metavar=("AB", "AC", "BC"),
                        help="Display labels for sister pairs in triplet order")
    parser.add_argument("--start", required=True, type=int, help="Genomic start, 0-based")
    parser.add_argument("--end", required=True, type=int, help="Genomic end, exclusive")
    parser.add_argument("--window", type=int, default=5000)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if args.window <= 0:
        parser.error("Window size must be positive")
    if args.pair_labels and len(set(args.pair_labels)) != 3:
        parser.error("Sister-pair labels must be distinct")
    members = read_nodes(args.sample_map, args.groups)
    groups = [members[name] for name in args.triplet]
    if len(set(sum(groups, []))) != sum(map(len, groups)):
        raise ValueError("Triplet groups must have disjoint samples")
    assignments = prod(map(len, groups))
    weights = []
    draw_ids = set()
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
            bounds = np.r_[starts, ends[-1]]
        elif reference != identity:
            raise ValueError(f"Inconsistent genomic coordinates: {path}")
        if metadata["arg_index"] in draw_ids:
            raise ValueError(f"Repeated ARG index {metadata['arg_index']}")
        draw_ids.add(metadata["arg_index"])
        if not set(sum(groups, [])).issubset(seq.samples()):
            raise ValueError(f"Mapped group node absent from {path}")

        result = count_by_window(seq, bounds, groups)
        breakpoints = seq.breakpoints(as_array=True)
        overlaps = (np.searchsorted(breakpoints, bounds[1:], side="left")
                    - np.searchsorted(breakpoints, bounds[:-1], side="right") + 1)
        np.testing.assert_array_equal(result[:, 4], overlaps)
        np.testing.assert_array_equal(result[:, 3], overlaps * assignments)
        np.testing.assert_array_equal(result[:, :3].sum(axis=1), result[:, 3])

        if not weights:
            for position in (bounds[0], (bounds[0] + bounds[-1]) / 2, np.nextafter(bounds[-1], bounds[0])):
                tree = seq.at(position)
                expected = np.zeros(3)
                for rank, n in tree.count_topologies(groups)[0, 1, 2].items():
                    expected[classify(rank)] += n
                np.testing.assert_array_equal(count_by_window(seq, np.array(tree.interval), groups)[0, :3], expected)
        weights.append(result[:, :3] / result[:, 3, None])

    means = np.mean(weights, axis=0)
    lo, hi = np.quantile(weights, (0.025, 0.975), axis=0)
    labels = args.pair_labels or [f"{args.triplet[a]} + {args.triplet[b]}" for a, b, _ in TRIPLES]
    offset = reference[1]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["comparison_id", "start_0based", "end_exclusive", "sister_pair",
                         "topology_weight", "lower95", "upper95", "n_args"])
        for window, (start, end) in enumerate(zip(bounds, bounds[1:])):
            for i, label in enumerate(labels):
                writer.writerow([args.comparison_id, int(start + offset), int(end + offset),
                                 label, means[window, i], lo[window, i], hi[window, i], len(weights)])
    print(f"Wrote {args.out} ({len(weights)} ARG draws, {len(bounds) - 1} windows)", file=sys.stderr)


if __name__ == "__main__":
    main()
