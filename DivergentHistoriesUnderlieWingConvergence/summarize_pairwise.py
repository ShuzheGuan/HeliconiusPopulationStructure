#!/usr/bin/env python3
"""Parse pairwise BPP outputs and summarize chain means across replicates.

This retains the original aggregation rules; it does not add convergence filters.
"""
import argparse
import csv
import math
import re
import statistics
from collections import defaultdict
from pathlib import Path

RUN_ROOT = Path("<path/to/pairwise_run_outputs>")
OUTPUT_DIR = Path("<path/to/pairwise_summary_output_dir>")
DATASET_LABEL = "<dataset_label>"
PAIR_METADATA_TSV = Path("<path/to/pair_metadata.tsv>")  # Required for MSC-I.
PARAMETERS = {
    "msci": {"theta:1": "theta1", "theta:2": "theta2", "theta:3": "theta3",
             "theta:4": "theta4", "theta:5": "theta5", "tau:3": "tau3",
             "tau:4": "tau4", "tau:5": "tau5", "phi:6<-5": "phi6to5", "phi:7<-4": "phi7to4"},
    "mscm": {"theta:1": "theta1", "theta:2": "theta2", "theta:3": "theta3",
             "tau:3": "tau3", "M:1->2": "M1to2", "M:2->1": "M2to1"},
}
HEADER_RE = re.compile(r"^\s*param\s+mean\s+median\s+", re.I)
PARAM_RE = {"msci": re.compile(r"^(theta:[1-5]|tau:[3-5]|phi:[67]<-[45])\s+(.+)$"),
            "mscm": re.compile(r"^(theta:[1-3]|tau:3|M:[12]->[12])\s+(.+)$")}
FILE_RE = {"msci": re.compile(r"(?P<pair>.+)_msci_rep(?P<rep>[0-9]+)_chain(?P<chain>[0-9]+)\.txt$"),
           "mscm": re.compile(r"(?P<pair>.+)_chain(?P<chain>[0-9]+)\.txt$")}
REP_RE = re.compile(r"rep(?:licate)?[_-]?([0-9]+)", re.I)


def clean_column(text, model):
    if model == "msci":
        return re.sub(r"[^a-z0-9.%]+", "", text.lower())
    return text.lower().translate(str.maketrans("", "", "()%._"))


def parse_output(path, model):
    lines = path.read_text(errors="ignore").splitlines()[-500:]
    header_i = next((i for i in range(len(lines) - 1, -1, -1) if HEADER_RE.match(lines[i])), None)
    if header_i is None:
        return {}
    header = [clean_column(x, model) for x in lines[header_i].split()[1:]]
    candidates = {
        "mean": (["mean"], 0), "median": (["median"], 1),
        "hpd2.5": (["2.5%HPD", "2.5HPD", "HPD2.5"] if model == "msci" else ["2.5%HPD", "HPD2.5", "2.5"], 7),
        "hpd97.5": (["97.5%HPD", "97.5HPD", "HPD97.5"] if model == "msci" else ["97.5%HPD", "HPD97.5", "97.5"], 8),
        "ESS": (["ESS*", "ESS", "Neff", "Eff*"] if model == "msci" else ["ESS"], 9),
    }
    indices = {}
    for stat, (labels, fallback) in candidates.items():
        indices[stat] = next((header.index(clean_column(label, model)) for label in labels
                              if clean_column(label, model) in header), fallback)
    parsed = {}
    for line in lines[header_i + 1:header_i + 121]:
        if model == "mscm" and ((not line.strip() and parsed) or line.lstrip().startswith("lnL")):
            break
        match = PARAM_RE[model].match(line.strip())
        if not match:
            if model == "msci" and parsed:
                break
            continue
        parameter, text = match.groups()
        if parameter not in PARAMETERS[model]:
            continue
        values = text.split()
        for stat, index in indices.items():
            # Preserve the MSC-I parser's existing missing-column handling.
            value = (values[index] if index < len(values) else "NA") if model == "msci" else values[index]
            parsed[f"{PARAMETERS[model][parameter]}_{stat}"] = value
    return parsed


def infer_metadata(path, model):
    match = FILE_RE[model].match(path.name)
    if match is None:
        return None
    pair = match.group("pair").removesuffix("_mscm") if model == "mscm" else match.group("pair")
    if "_vs_" not in pair:
        return None
    pop1, pop2 = pair.split("_vs_", 1)
    if model == "msci":
        rep = f"rep{match.group('rep')}"
    else:
        rep = "1"
        for part in path.parts:
            found = REP_RE.search(part)
            if found:
                rep = found.group(1)
    return dict(species=DATASET_LABEL, pop1=pop1, pop2=pop2, rep=rep, chain=match.group("chain"))


def write_table(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def number(text):
    try:
        value = float(text)
        return None if math.isnan(value) else value
    except (TypeError, ValueError):
        return None


def summarize(rows, model):
    chain_means = defaultdict(list)
    for row in rows:
        for param in PARAMETERS[model].values():
            key = (row["species"], row["pop1"], row["pop2"], param, row["rep"])
            values = chain_means[key]
            value = number(row[f"{param}_mean"])
            if value is not None:
                values.append(value)
    replicates = defaultdict(list)
    for key, values in chain_means.items():
        estimates = replicates[key[:-1]]
        if values:
            estimates.append(statistics.mean(values))
    output = {}
    for (species, pop1, pop2, param), values in replicates.items():
        row = output.setdefault((species, pop1, pop2), dict(species=species, pop1=pop1, pop2=pop2))
        row[f"{param}_point"] = statistics.median(values) if values else "NA"
        row[f"{param}_lower"] = min(values, default=math.inf)
        row[f"{param}_upper"] = max(values, default=-math.inf)
    pair_labels = defaultdict(list)
    if model == "msci":
        with PAIR_METADATA_TSV.open() as handle:
            for item in csv.DictReader(handle, delimiter="\t"):
                key = (item["species"], item["pop1"], item["pop2"])
                label = item["parapatry"]
                if label not in pair_labels[key]:
                    pair_labels[key].append(label)
    result = []
    for key, row in sorted(output.items()):
        if model == "msci":
            result.extend(dict(row, parapatry=label) for label in pair_labels.get(key, ["NA"]))
        else:
            result.append(row)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=["msci", "mscm"])
    model = parser.parse_args().model
    fields = ["species", "pop1", "pop2", "rep", "chain"]
    fields += [f"{p}_{s}" for p in PARAMETERS[model].values()
               for s in ["mean", "median", "hpd2.5", "hpd97.5", "ESS"]]
    pattern = "*_msci_rep*_chain*.txt" if model == "msci" else "*_chain*.txt"
    rows = []
    for path in sorted(RUN_ROOT.rglob(pattern)):
        metadata = infer_metadata(path, model)
        if metadata is None:
            continue
        row = dict.fromkeys(fields, "NA" if model == "msci" else "")
        row.update(metadata)
        row.update(parse_output(path, model))
        rows.append(row)
    write_table(OUTPUT_DIR / f"{model}_estimates.tsv", fields, rows)
    summary_fields = ["species", "pop1", "pop2"] + (["parapatry"] if model == "msci" else [])
    summary_fields += [f"{p}_{s}" for p in sorted(PARAMETERS[model].values()) for s in ["point", "lower", "upper"]]
    write_table(OUTPUT_DIR / f"{model}_summary.tsv", summary_fields, summarize(rows, model))


if __name__ == "__main__":
    main()
