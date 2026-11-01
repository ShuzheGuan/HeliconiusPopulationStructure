#!/usr/bin/env python3
"""Extract CDS/non-CDS loci, convert them to BPP sequences, and summarize them."""
import argparse
import csv
import subprocess
from collections import Counter, defaultdict
from pathlib import Path
from cyvcf2 import VCF

CDS_INPUT_VCF_DIR = Path("<path/to/per_contig_cds_vcf_dir>")
NCDS_INPUT_VCF_DIR = Path("<path/to/per_contig_ncds_vcf_dir>")
EXON_BED = Path("<path/to/exon_coordinates.bed>")
LOCUS_VCF_ROOT = Path("<path/to/locus_vcf_root_dir>")
OUTPUT_BPP_ROOT = Path("<path/to/bpp_locus_output_dir>")
POSITION_SPACING_BETWEEN_LOCI = 2000
POSITION_SPAN_PER_LOCUS_LIMIT = 1000
MIN_RECORDS_PER_LOCUS = 100
EXCLUDE_EXON_OVERLAPS = True
CONTIG_FIELD_IN_FILENAME = 2

IUPAC = {
    frozenset({"A"}): "A",
    frozenset({"C"}): "C",
    frozenset({"G"}): "G",
    frozenset({"T"}): "T",
    frozenset({"A", "G"}): "R",
    frozenset({"C", "T"}): "Y",
    frozenset({"G", "C"}): "S",
    frozenset({"A", "T"}): "W",
    frozenset({"G", "T"}): "K",
    frozenset({"A", "C"}): "M",
}


def contig_from_filename(path):
    parts = path.name.removesuffix(".vcf.gz").split("_")
    return parts[CONTIG_FIELD_IN_FILENAME - 1]


def load_exons(bed_path):
    exons = {}
    with bed_path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, start, end = line.split()[:3]
            exons.setdefault(chrom, []).append((int(start), int(end)))

    for chrom in exons:
        exons[chrom].sort()
    return exons


def compress_and_index(vcf_path):
    subprocess.run(["bgzip", "-f", str(vcf_path)], check=True)
    subprocess.run(["bcftools", "index", "-f", "-t", str(vcf_path) + ".gz"], check=True)


def write_cds_locus(records, header, out_dir, contig, locus_id, span):
    out_vcf = out_dir / f"{contig}_locus{locus_id}_{span}_{len(records)}.vcf"
    with out_vcf.open("w") as out:
        out.write(header)
        for record in records:
            out.write(str(record))
    compress_and_index(out_vcf)


def extract_cds(vcf_path, exon_map, output_root):
    contig = contig_from_filename(vcf_path)
    out_dir = output_root / contig
    out_dir.mkdir(parents=True, exist_ok=True)

    vcf = VCF(str(vcf_path))
    header = vcf.raw_header
    locus_id = 1
    last_end_kept = -10**18

    for start, end in exon_map.get(contig, []):
        if start < last_end_kept + POSITION_SPACING_BETWEEN_LOCI:
            continue

        records = [record for record in vcf(f"{contig}:{start + 1}-{end}")]
        if len(records) < MIN_RECORDS_PER_LOCUS:
            continue

        write_cds_locus(records, header, out_dir, contig, locus_id, end - start)
        last_end_kept = end
        locus_id += 1


def overlaps_exon(contig, start, end, exon_map):
    return any(start < exon_end and exon_start < end for exon_start, exon_end in exon_map.get(contig, []))


def write_ncds_locus(records, header, out_dir, contig, locus_id, exon_map):
    if len(records) < MIN_RECORDS_PER_LOCUS:
        return False

    start = records[0].POS - 1
    end = records[-1].POS
    if EXCLUDE_EXON_OVERLAPS and overlaps_exon(contig, start, end, exon_map):
        return True

    span = end - start
    out_vcf = out_dir / f"{contig}_locus{locus_id}_{span}_{len(records)}.vcf"
    with out_vcf.open("w") as out:
        out.write(header)
        for record in records:
            out.write(str(record))
    compress_and_index(out_vcf)
    return True


def extract_ncds(vcf_path, exon_map, output_root):
    contig = contig_from_filename(vcf_path)
    out_dir = output_root / contig
    out_dir.mkdir(parents=True, exist_ok=True)

    vcf = VCF(str(vcf_path))
    header = vcf.raw_header
    locus_id = 1
    locus = []
    locus_start = None
    last_locus_end = -10**18

    for record in vcf:
        pos = record.POS
        if locus_start is None:
            if pos >= last_locus_end + POSITION_SPACING_BETWEEN_LOCI:
                locus = [record]
                locus_start = pos
            continue

        if pos - locus_start + 1 <= POSITION_SPAN_PER_LOCUS_LIMIT:
            locus.append(record)
            continue

        if write_ncds_locus(locus, header, out_dir, contig, locus_id, exon_map):
            last_locus_end = locus[-1].POS
            locus_id += 1

        if pos >= last_locus_end + POSITION_SPACING_BETWEEN_LOCI:
            locus = [record]
            locus_start = pos
        else:
            locus = []
            locus_start = None

    if locus:
        write_ncds_locus(locus, header, out_dir, contig, locus_id, exon_map)


def allele_base(index, ref, alts):
    if index == 0:
        return ref
    if 1 <= index <= len(alts):
        return alts[index - 1]
    return None


def genotype_base(genotype, ref, alts):
    alleles = list(genotype)
    if alleles and isinstance(alleles[-1], bool):
        alleles = alleles[:-1]

    called = [int(a) for a in alleles[:2] if a is not None and a >= 0]
    if not called:
        return "N" * len(ref) if len(ref) > 1 and not alts else "N"

    bases = [allele_base(a, ref, alts) for a in called]
    bases = [b for b in bases if b is not None]
    if not bases:
        return "N"
    if len(set(bases)) == 1:
        return bases[0]
    if all(len(b) == 1 and b in "ACGT" for b in bases):
        return IUPAC.get(frozenset(bases), "N")
    return "N"


def informative_sites(seqs):
    if not seqs:
        return 0

    total = 0
    for column in zip(*seqs):
        counts = Counter(base for base in column if base in {"A", "C", "G", "T"})
        if len(counts) >= 2 and all(n >= 2 for n in counts.values()):
            total += 1
    return total


def convert_vcf(vcf_path, out_path):
    vcf = VCF(str(vcf_path))
    samples = vcf.samples
    seqs = defaultdict(list)

    for variant in vcf:
        alts = [a for a in (variant.ALT or []) if a and a != "."]
        for sample, genotype in zip(samples, variant.genotypes):
            seqs[sample].append(genotype_base(genotype, variant.REF, alts))

    if not samples or not seqs:
        return

    length = len("".join(seqs[samples[0]]))
    out_path.parent.mkdir(parents=True, exist_ok=True)

    with out_path.open("w") as out:
        out.write(f"{len(samples)} {length}\n")
        for sample in samples:
            out.write(f"^{sample}  {''.join(seqs[sample])}\n")

    sequences = ["".join(seqs[sample]).upper() for sample in samples]
    return [out_path.stem.replace(".bpp", ""), len(samples), length, informative_sites(sequences)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("locus_class", nargs="?", choices=["cds", "ncds", "both"], default="both")
    parser.add_argument("--convert-only", action="store_true")
    args = parser.parse_args()
    classes = ["cds", "ncds"] if args.locus_class == "both" else [args.locus_class]
    exons = {} if args.convert_only else load_exons(EXON_BED)
    for coding in classes:
        vcf_root = LOCUS_VCF_ROOT / coding
        bpp_root = OUTPUT_BPP_ROOT / coding
        if not args.convert_only:
            source, extract = (CDS_INPUT_VCF_DIR, extract_cds) if coding == "cds" else (NCDS_INPUT_VCF_DIR, extract_ncds)
            for path in sorted(source.glob(f"*_{coding}.vcf.gz")):
                extract(path, exons, vcf_root)
        bpp_root.mkdir(parents=True, exist_ok=True)
        with (bpp_root / "locus_summary.tsv").open("w", newline="") as out:
            writer = csv.writer(out, delimiter="\t")
            writer.writerow(["locus_id", "n_samples", "locus_length", "informative_sites"])
            for path in sorted(vcf_root.rglob("*.vcf.gz")):
                relative = path.relative_to(vcf_root)
                target = bpp_root / relative.with_suffix("").with_suffix(".bpp.txt")
                row = convert_vcf(path, target)
                if row is not None:
                    writer.writerow(row)


if __name__ == "__main__":
    main()
