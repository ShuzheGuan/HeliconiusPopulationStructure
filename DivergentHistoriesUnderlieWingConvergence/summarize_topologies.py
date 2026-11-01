#!/usr/bin/env python3
"""Summarize MAP trees and sample posterior topologies for visualization."""
import argparse
import csv
import random
import re
from pathlib import Path

DATASET_LABEL = "<dataset_label>"
MCMC_ROOTS = {
    "ncds": Path("<path/to/ncds_bigtree_output_root>"),
    "cds": Path("<path/to/cds_bigtree_output_root>"),
}
RUNS = [{"root": root, "species": DATASET_LABEL, "coding_type": coding}
        for coding, root in MCMC_ROOTS.items()]
MAP_OUTPUT_TSV = Path("<path/to/bigtree_map_tree_summary.tsv>")
POSTERIOR_OUTPUT_TSV = Path("<path/to/sampled_mcmc_topologies.tsv>")
BLOCK_RE = re.compile(r"_block(?P<block>[0-9]+)(?:\.bpp)?_chain(?P<chain>[0-9]+)\.txt$")
P_RE = re.compile(r"\[P\s*=\s*([0-9.eE+-]+)\]")
BLOCK_LISTS = [
    {"path": Path("<path/to/monophyly_blocks.tsv>"), "tree_type": "monophyly"},
    {"path": Path("<path/to/introgression_blocks.tsv>"), "tree_type": "introgression"},
]
N_CHAINS = 5
N_SAMPLES = 100000
RANDOM_SEED = 20260523


def parse_map_tree(path):
    found = False

    with path.open(errors="ignore") as handle:
        for line in handle:
            stripped = line.strip()
            if stripped.startswith("(D)"):
                found = True
                continue

            if not found or not stripped:
                continue

            match = P_RE.search(stripped)
            probability = match.group(1) if match else "NA"
            tree = P_RE.sub("", stripped).strip()
            return tree, probability

    return None


def infer_block_chain(path):
    match = BLOCK_RE.search(path.name)
    if match is None:
        return "NA", "NA"
    return match.group("block"), match.group("chain")


def summarize_map_trees():
    fieldnames = ["species", "coding_type", "contig", "block", "chain", "map_tree", "P"]
    rows = []

    for run in RUNS:
        for path in sorted(run["root"].rglob("*_chain*.txt")):
            if path.name.endswith(".mcmc.txt"):
                continue

            result = parse_map_tree(path)
            if result is None:
                continue

            block, chain = infer_block_chain(path)
            map_tree, probability = result
            rows.append(
                {
                    "species": run["species"],
                    "coding_type": run["coding_type"],
                    "contig": path.parent.name,
                    "block": block,
                    "chain": chain,
                    "map_tree": map_tree,
                    "P": probability,
                }
            )

    MAP_OUTPUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    with MAP_OUTPUT_TSV.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def read_exact_line(path, line_no):
    if not path.exists():
        return "NA"

    with path.open() as handle:
        for i, line in enumerate(handle, start=1):
            if i == line_no:
                return line.rstrip("\n")
    return "NA"


def read_block_list(path, tree_type, rng):
    rows = []

    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            coding_type = row["coding_type"]
            contig = row["contig"]
            block = row["block"]
            chain = rng.randint(1, N_CHAINS)
            sample_index = rng.randint(1, N_SAMPLES)

            mcmc_path = (
                MCMC_ROOTS[coding_type]
                / contig
                / f"{contig}_block{block}_chain{chain}.mcmc.txt"
            )

            if not mcmc_path.exists():
                mcmc_path = mcmc_path.with_name(f"{contig}_block{block}.bpp_chain{chain}.mcmc.txt")

            rows.append(
                {
                    "dataset": DATASET_LABEL,
                    "contig": contig,
                    "block": block,
                    "coding_type": coding_type,
                    "tree_type": tree_type,
                    "chain": chain,
                    "sample_index": sample_index,
                    "tree": read_exact_line(mcmc_path, sample_index),
                }
            )

    return rows


def sample_topologies():
    rng = random.Random(RANDOM_SEED)
    rows = []

    for block_list in BLOCK_LISTS:
        rows.extend(
            read_block_list(
                path=block_list["path"],
                tree_type=block_list["tree_type"],
                rng=rng,
            )
        )

    fieldnames = [
        "dataset",
        "contig",
        "block",
        "coding_type",
        "tree_type",
        "chain",
        "sample_index",
        "tree",
    ]

    POSTERIOR_OUTPUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    with POSTERIOR_OUTPUT_TSV.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", nargs="?", choices=["map", "sample", "all"], default="all")
    stage = parser.parse_args().stage
    if stage in {"map", "all"}:
        summarize_map_trees()
    if stage in {"sample", "all"}:
        sample_topologies()
