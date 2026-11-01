#!/usr/bin/env python3

# Purpose: parse final BPP MSC-I output files into one chain-level estimate table.
# Input: BPP output text files named like <model>_<dataset>_msci_chain<chain>.txt.
# Output: one wide TSV with one row per dataset and chain.
# Software: Python

from pathlib import Path
import csv
import re
import math
import statistics
from collections import defaultdict

RUN_ROOT = Path("<path/to/final_model_output_root>")
OUTPUT_TSV = Path("<path/to/final_model_estimates.tsv>")
SUMMARY_TSV = Path("<path/to/final_model_summary.tsv>")

DATASETS = ["sex_chr", "chr1", "random4k"]

FILE_RE = re.compile(r"_(?P<dataset>sex_chr|chr1|random4k)_msci_chain(?P<chain>[0-9]+)\.txt$")
HEADER_RE = re.compile(r"^\s*param\s+mean\s+median\s+", re.I)


def clean_param(raw):
    match = re.match(r"^(theta|tau):([0-9]+)$", raw)
    if match:
        prefix, idx = match.group(1), int(match.group(2))
        return f"{prefix}:{idx}:Node{idx}"

    match = re.match(r"^phi:([0-9]+)<-([0-9]+)$", raw)
    if match:
        target, source = int(match.group(1)), int(match.group(2))
        target_label = f"Node{target}"
        source_label = f"Node{source}"
        return f"phi:{target}<-{source}:{target_label}<-{source_label}"

    return raw


def parse_output(path):
    lines = path.read_text(errors="ignore").splitlines()[-500:]
    header_i = None

    for i in range(len(lines) - 1, -1, -1):
        if HEADER_RE.match(lines[i]):
            header_i = i
            break

    if header_i is None:
        return {}

    stats = lines[header_i].split()[1:]
    parsed = {}

    for line in lines[header_i + 1 :]:
        if not line.strip() and parsed:
            break
        parts = line.split()
        if len(parts) < 2:
            continue

        param = clean_param(parts[0])
        values = parts[1 : 1 + len(stats)]
        for stat, value in zip(stats, values):
            parsed[f"{param}_{stat}"] = value

    return parsed


def infer_metadata(path):
    match = FILE_RE.search(path.name)
    if match is None:
        return None
    return {
        "data_set": match.group("dataset"),
        "chain": match.group("chain"),
    }



def extract_estimates():
    rows = []
    fieldnames = ["data_set", "chain"]
    
    for path in sorted(RUN_ROOT.rglob("*.txt")):
        if path.name.endswith(".mcmc.txt"):
            continue
    
        metadata = infer_metadata(path)
        if metadata is None:
            continue
    
        row = dict(metadata)
        row.update(parse_output(path))
        rows.append(row)
    
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    
    OUTPUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT_TSV.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return rows


def summarize_estimates(rows):
    grouped = defaultdict(list)
    order = {"sex": 0, "chr1": 1, "random4k": 2}
    for row in rows:
        dataset = "sex" if row["data_set"] == "sex_chr" else row["data_set"]
        for column, text in row.items():
            match = re.match(r"(.+)_(median|2\.5%HPD|97\.5%HPD)$", column)
            if not match:
                continue
            param, stat = match.groups()
            stat = {"median": "median", "2.5%HPD": "hpd_low", "97.5%HPD": "hpd_high"}[stat]
            key = (param, dataset, stat)
            grouped[key]  # Keep all-missing parameter groups in the output.
            try:
                value = float(text)
                if not math.isnan(value):
                    grouped[key].append(value)
            except (TypeError, ValueError):
                pass
    SUMMARY_TSV.parent.mkdir(parents=True, exist_ok=True)
    with SUMMARY_TSV.open("w", newline="") as out:
        fields = ["param", "dataset", "median", "hpd_low", "hpd_high"]
        writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        keys = sorted({(p, d) for p, d, _ in grouped}, key=lambda key: (key[0], order.get(key[1], 99)))
        for param, dataset in keys:
            row = {"param": param, "dataset": dataset}
            for stat in fields[2:]:
                values = grouped[(param, dataset, stat)]
                row[stat] = statistics.median(values) if values else "NA"
            writer.writerow(row)


if __name__ == "__main__":
    summarize_estimates(extract_estimates())
