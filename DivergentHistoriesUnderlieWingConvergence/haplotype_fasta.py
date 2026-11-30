#!/usr/bin/env python3
"""Convert a combined SNP and invariant VCF into two haplotypes per sample.

Invariant REF strings contribute their complete length. Missing allele calls
contribute equally long N strings. SNP phase is required for heterozygotes.
"""
import argparse
import gzip
import json
import sys
from pathlib import Path

import numpy as np
from cyvcf2 import VCF


def convert(source, output, report, site_map, expected_samples=None):
    destinations = [Path(path) for path in (output, report, site_map)]
    if len(set(path.resolve() for path in destinations)) != len(destinations):
        raise ValueError("Output, report, and site map must be distinct paths")
    for destination in destinations:
        if destination.exists():
            raise FileExistsError(destination)
        destination.parent.mkdir(parents=True, exist_ok=True)
    v = VCF(str(source))
    samples = list(v.samples)
    if expected_samples is not None and samples != list(expected_samples):
        raise ValueError('VCF sample IDs/order differ from the frozen sample list')
    if not samples or len(set(samples)) != len(samples):
        raise ValueError('Empty or duplicate VCF sample IDs')
    pieces = []
    stats = dict(individuals=len(samples), haplotypes=2 * len(samples),
                 SNP_records=0, invariant_records=0, multibase_invariant_records=0,
                 multibase_invariant_bases=0, max_invariant_REF_length=0,
                 missing_allele_bases=0, filters_applied=False)
    previous = None
    columns = 0
    with gzip.open(site_map, 'wt') as mapping:
        mapping.write('CHROM\tPOS\tREF\tALT\ttype\tcolumn_start\tcolumn_end\n')
        for r in v:
            key = (r.CHROM, r.POS)
            if previous is not None and (key[0] != previous[0] or key[1] <= previous[1]):
                raise ValueError(f'VCF must contain unique increasing positions on one contig: {key}')
            previous = key
            gt = r.genotype.array()
            if gt.shape != (len(samples), 3):
                raise ValueError(f'Expected diploid genotypes at {key}, got {gt.shape}')
            alleles = gt[:, :2].reshape(-1)
            missing = alleles < 0
            invariant = not r.ALT or r.ALT == ['.']
            if invariant:
                ref = r.REF.upper()
                if not ref or set(ref) - set('ACGTN') or (alleles[~missing] != 0).any():
                    raise ValueError(f'Invalid invariant record/genotype at {key}')
                width = len(ref)
                block = np.tile(np.frombuffer(ref.encode('ascii'), dtype=np.uint8), (2 * len(samples), 1))
                block[missing, :] = ord('N')
                stats['invariant_records'] += 1
                stats['max_invariant_REF_length'] = max(stats['max_invariant_REF_length'], width)
                if width > 1:
                    stats['multibase_invariant_records'] += 1
                    stats['multibase_invariant_bases'] += width
                kind = 'invariant'
            else:
                if len(r.REF) != 1 or len(r.ALT) != 1 or len(r.ALT[0]) != 1 or set(r.REF + r.ALT[0]) - set('ACGT'):
                    raise ValueError(f'Non-biallelic-SNP variant at {key}')
                if (alleles[~missing] > 1).any():
                    raise ValueError(f'Invalid SNP allele index at {key}')
                heterozygous = (gt[:, 0] >= 0) & (gt[:, 1] >= 0) & (gt[:, 0] != gt[:, 1])
                if (heterozygous & (gt[:, 2] == 0)).any():
                    raise ValueError(f'Unphased heterozygous SNP at {key}')
                block = np.full((2 * len(samples), 1), ord('N'), dtype=np.uint8)
                codes = np.frombuffer((r.REF + r.ALT[0]).encode('ascii'), dtype=np.uint8)
                block[~missing, 0] = codes[alleles[~missing]]
                width = 1
                stats['SNP_records'] += 1
                kind = 'SNP'
            stats['missing_allele_bases'] += int(missing.sum()) * width
            pieces.append(block)
            mapping.write(f'{r.CHROM}\t{r.POS}\t{r.REF}\t{",".join(r.ALT) if r.ALT else "."}\t{kind}\t{columns + 1}\t{columns + width}\n')
            columns += width
    v.close()
    if not pieces or not columns:
        raise ValueError('Empty alignment')
    alignment = np.concatenate(pieces, axis=1)
    assert alignment.shape == (2 * len(samples), columns)
    with Path(output).open('w') as fasta:
        for i, sample in enumerate(samples):
            for hap in [1, 2]:
                sequence = alignment[2 * i + hap - 1].tobytes().decode('ascii')
                assert len(sequence) == columns
                fasta.write(f'>{sample}_hap{hap}\n{sequence}\n')
    stats.update(alignment_columns=columns, VCF_records=len(pieces), samples=samples,
                 naming='<individual_id>_hap1 / <individual_id>_hap2',
                 source=str(Path(source).resolve()), output=str(Path(output).resolve()))
    Path(report).write_text(json.dumps(stats, indent=2) + '\n')
    return stats


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--vcf', required=True)
    p.add_argument('--fasta', required=True)
    p.add_argument('--report', required=True)
    p.add_argument('--site-map', required=True)
    p.add_argument('--samples')
    a = p.parse_args()
    expected = Path(a.samples).read_text().splitlines() if a.samples else None
    stats = convert(a.vcf, a.fasta, a.report, a.site_map, expected)
    print(f"Wrote {a.fasta} ({stats['haplotypes']} haplotypes, {stats['alignment_columns']} columns)",
          file=sys.stderr)
