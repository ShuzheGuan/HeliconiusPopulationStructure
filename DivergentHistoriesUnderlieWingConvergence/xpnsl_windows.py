#!/usr/bin/env python3
"""Recompute the XP-nSL test from raw scores and archived control windows."""

import argparse
import csv
import math
import sys
from bisect import bisect_left, bisect_right
from collections import defaultdict
from pathlib import Path
from statistics import mean


def load_scores(path):
    grouped = defaultdict(list)
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            score = float(row["xpnsl"])
            if math.isfinite(score):
                grouped[row["chr"]].append((int(row["pos"]), score))
    return {contig: tuple(zip(*sorted(scores))) for contig, scores in grouped.items()}


def window_scores(tables, filename, contig, start, end):
    if filename not in tables:
        raise ValueError(f"Score file not available: {filename}")
    positions, scores = tables[filename][contig]
    result = scores[bisect_left(positions, start):bisect_right(positions, end)]
    if not result:
        raise ValueError(f"No finite scores in {filename} {contig}:{start}-{end}")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score-dir", required=True, type=Path)
    parser.add_argument("--controls", required=True, type=Path, help="Archived random-window TSV")
    parser.add_argument("--species", required=True, choices=("melp", "erato"))
    parser.add_argument("--focal-file", required=True, help="Basename of the focal selscan score file")
    parser.add_argument("--contig", required=True)
    parser.add_argument("--start", required=True, type=int)
    parser.add_argument("--end", required=True, type=int)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    tables = {path.name: load_scores(path) for path in args.score_dir.glob("*.xpnsl.out")}
    observed = mean(window_scores(tables, args.focal_file, args.contig, args.start, args.end))
    rows = []
    with args.controls.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["species"] != args.species or row.get("record_type", "random_window") != "random_window":
                continue
            start, end = int(row["window_start"]), int(row["window_end"])
            if end - start != args.end - args.start:
                raise ValueError("Control and focal windows differ in physical length")
            scores = window_scores(tables, row["source_file"], row["contig"], start, end)
            rows.append((row["source_file"], row["contig"], start, end, len(scores), mean(scores), row.get("seed", "")))
    if not rows:
        raise ValueError(f"No archived control windows for {args.species}")
    b = sum(row[5] >= observed for row in rows)
    p = (b + 1) / (len(rows) + 1)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x", newline="") as handle:
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        out.writerow(["species", "source_file", "contig", "window_start", "window_end",
                      "n_snps", "window_mean", "seed", "focal_mean", "controls_ge_focal", "n_controls", "p"])
        for row in rows:
            out.writerow([args.species, *row, observed, b, len(rows), p])
    print(f"Wrote {args.out} ({args.species}, {len(rows)} control windows, empirical P={p:.8g})",
          file=sys.stderr)


if __name__ == "__main__":
    main()
