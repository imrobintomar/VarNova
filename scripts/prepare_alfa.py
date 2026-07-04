#!/usr/bin/env python3
"""
Convert NCBI ALFA (Allele Frequency Aggregator) VCF to VarNova filter-db format.

ALFA aggregates allele frequencies across all dbGaP studies.  The VCF is large
(~2 GB per chromosome) but the total AF column is all that's usually needed.

Download per-chromosome files from:
  https://ftp.ncbi.nlm.nih.gov/snp/population_frequency/latest_release/

  Single file: ALFA_AllFrequency.vcf.gz  (all chromosomes, ~120 GB unpacked)
  Per-chr:     ALFA_chr1_AllFrequency.vcf.gz  ...

INPUT:  ALFA_AllFrequency.vcf.gz  or per-chromosome VCFs

OUTPUT: hg38_alfa.txt  (ANNOVAR-style filter-db, col 0 = AF_TOTAL)

Column schema:
  Chr  Start  End  Ref  Alt  AF_TOTAL  AN_TOTAL  AC_TOTAL

  col 0 = AF_TOTAL (overall allele frequency across all studies)

ALFA is auto-detected by varnova as a population frequency database (alongside
gnomAD/TOPMed/1000G) for germline filtering in somatic mode.

Usage:
  python3 prepare_alfa.py ALFA_AllFrequency.vcf.gz --out-dir humandb/
  python3 prepare_alfa.py ALFA_chr*.vcf.gz --out-dir humandb/ --merge
"""

import argparse
import gzip
import re
import sys
from pathlib import Path


REFSEQ_TO_CHROM = {
    'NC_000001.11': 'chr1',  'NC_000002.12': 'chr2',  'NC_000003.12': 'chr3',
    'NC_000004.12': 'chr4',  'NC_000005.10': 'chr5',  'NC_000006.12': 'chr6',
    'NC_000007.14': 'chr7',  'NC_000008.11': 'chr8',  'NC_000009.12': 'chr9',
    'NC_000010.11': 'chr10', 'NC_000011.10': 'chr11', 'NC_000012.12': 'chr12',
    'NC_000013.11': 'chr13', 'NC_000014.9':  'chr14', 'NC_000015.10': 'chr15',
    'NC_000016.10': 'chr16', 'NC_000017.11': 'chr17', 'NC_000018.12': 'chr18',
    'NC_000019.10': 'chr19', 'NC_000020.11': 'chr20', 'NC_000021.9':  'chr21',
    'NC_000022.11': 'chr22', 'NC_000023.11': 'chrX',  'NC_000024.10': 'chrY',
    'NC_012920.1':  'chrM',
}


def open_vcf(path):
    p = str(path)
    if p.endswith('.gz') or p.endswith('.bgz'):
        return gzip.open(p, 'rt', encoding='utf-8', errors='replace')
    return open(p, 'r', encoding='utf-8', errors='replace')


def get_info(info, key):
    m = re.search(rf'(?:^|;){re.escape(key)}=([^;]+)', info)
    return m.group(1) if m else None


def norm_chrom(chrom):
    if chrom in REFSEQ_TO_CHROM:
        return REFSEQ_TO_CHROM[chrom]
    if not chrom.startswith('chr'):
        return f'chr{chrom}'
    return chrom


def process_one(input_path, fout, skip_chroms=None):
    count = 0
    skip = 0
    skip_chroms = skip_chroms or set()

    with open_vcf(input_path) as fin:
        for raw in fin:
            if raw.startswith('#'):
                continue
            cols = raw.rstrip('\n').split('\t')
            if len(cols) < 8:
                skip += 1
                continue

            chrom_raw, pos, _id, ref, alt, _q, filt, info = \
                cols[0], cols[1], cols[2], cols[3], cols[4], cols[5], cols[6], cols[7]

            chrom = norm_chrom(chrom_raw)
            if chrom in skip_chroms:
                skip += 1
                continue

            # Skip multi-allelic (comma in ALT)
            if ',' in alt:
                skip += 1
                continue

            # Get ALFA AF
            af_total = get_info(info, 'ALFA:SAMN10492705:AF')  # total pop ID
            if af_total is None:
                # Fallback: look for any AF= or first population
                af_total = get_info(info, 'AF')
            if af_total is None:
                # Try parsing the INFO field for any frequency field
                for field in info.split(';'):
                    if ':AF=' in field or field.startswith('AF='):
                        parts = field.split('=')
                        if len(parts) == 2:
                            af_total = parts[1].split(',')[0]
                            break
            if af_total is None:
                skip += 1
                continue

            an = get_info(info, 'AN') or '.'
            ac = get_info(info, 'AC') or '.'

            # Only SNVs and simple indels
            end = pos

            fout.write(f'{chrom}\t{pos}\t{end}\t{ref}\t{alt}\t{af_total}\t{an}\t{ac}\n')
            count += 1

    return count, skip


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('inputs', nargs='+', help='ALFA VCF file(s) (.gz)')
    p.add_argument('--out-dir', default='humandb')
    p.add_argument('--skip-non-snv', action='store_true',
                   help='Only output SNVs (skip indels)')
    args = p.parse_args()

    out_path = Path(args.out_dir) / 'hg38_alfa.txt'
    Path(args.out_dir).mkdir(parents=True, exist_ok=True)
    print(f'Writing: {out_path}')

    total_count = 0
    total_skip = 0

    with open(out_path, 'w') as fout:
        fout.write('#Chr\tStart\tEnd\tRef\tAlt\tAF_TOTAL\tAN_TOTAL\tAC_TOTAL\n')
        for inp in args.inputs:
            print(f'Reading: {inp}')
            c, s = process_one(Path(inp), fout)
            total_count += c
            total_skip  += s
            print(f'  {c:,} written, {s:,} skipped')

    print(f'\nTotal: {total_count:,} variants written, {total_skip:,} skipped')
    print(f'\nLoad with:')
    print(f'  varnova table ... --filter-db {out_path}')
    print(f'\nNote: ALFA is auto-detected as a population frequency database')
    print(f'(filename contains "alfa") for germline filtering in somatic mode.')


if __name__ == '__main__':
    main()
