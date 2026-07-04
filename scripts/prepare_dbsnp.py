#!/usr/bin/env python3
"""
Convert dbSNP VCF to VarNova/ANNOVAR rsID filter-DB format.

INPUT:  GCF_000001405.40.gz  (NCBI dbSNP b156, GRCh38 VCF)
OUTPUT: hg38_dbsnp156.txt  +  hg38_dbsnp156.txt.idx

Download:
  wget https://ftp.ncbi.nlm.nih.gov/snp/latest_release/VCF/GCF_000001405.40.gz
  wget https://ftp.ncbi.nlm.nih.gov/snp/latest_release/VCF/GCF_000001405.40.gz.tbi

Note: The file uses RefSeq accession IDs (NC_000001.11) for chromosomes.
      This script maps them to 1-22, X, Y, MT automatically.

Usage:
  python3 prepare_dbsnp.py GCF_000001405.40.gz [--out-dir humandb/]
  python3 prepare_dbsnp.py GCF_000001405.40.gz --build b156 --out-dir humandb/
"""

import argparse
import gzip
import os
import sys
from pathlib import Path


# RefSeq accession → chromosome name mapping for GRCh38
REFSEQ_TO_CHROM = {
    'NC_000001.11': '1',  'NC_000002.12': '2',  'NC_000003.12': '3',
    'NC_000004.12': '4',  'NC_000005.10': '5',  'NC_000006.12': '6',
    'NC_000007.14': '7',  'NC_000008.11': '8',  'NC_000009.12': '9',
    'NC_000010.11': '10', 'NC_000011.10': '11', 'NC_000012.12': '12',
    'NC_000013.11': '13', 'NC_000014.9':  '14', 'NC_000015.10': '15',
    'NC_000016.10': '16', 'NC_000017.11': '17', 'NC_000018.10': '18',
    'NC_000019.10': '19', 'NC_000020.11': '20', 'NC_000021.9':  '21',
    'NC_000022.11': '22', 'NC_000023.11': 'X',  'NC_000024.10': 'Y',
    'NC_012920.1':  'M',
    # GRCh37 accessions for compatibility
    'NC_000001.10': '1',  'NC_000002.11': '2',  'NC_000003.11': '3',
    'NC_000004.11': '4',  'NC_000005.9':  '5',  'NC_000006.11': '6',
    'NC_000007.13': '7',  'NC_000008.10': '8',  'NC_000009.11': '9',
    'NC_000010.10': '10', 'NC_000011.9':  '11', 'NC_000012.11': '12',
    'NC_000013.10': '13', 'NC_000014.8':  '14', 'NC_000015.9':  '15',
    'NC_000016.9':  '16', 'NC_000017.10': '17', 'NC_000018.9':  '18',
    'NC_000019.9':  '19', 'NC_000020.10': '20', 'NC_000021.8':  '21',
    'NC_000022.10': '22', 'NC_000023.10': 'X',  'NC_000024.9':  'Y',
}


def open_vcf(path):
    p = str(path)
    if p.endswith('.gz') or p.endswith('.bgz'):
        return gzip.open(p, 'rt', encoding='utf-8', errors='replace')
    return open(p, 'r', encoding='utf-8', errors='replace')


def normalize_chrom(raw):
    """Map RefSeq accession or chr-prefixed name to bare chromosome number."""
    if raw in REFSEQ_TO_CHROM:
        return REFSEQ_TO_CHROM[raw]
    return raw.lstrip('chr')


def vcf_to_annovar_coords(chrom, pos, ref, alt):
    pos = int(pos)
    if len(ref) == 1 and len(alt) == 1:
        return chrom, pos, pos, ref, alt
    elif len(ref) == 1 and len(alt) > 1:
        return chrom, pos, pos, '-', alt[1:]
    elif len(ref) > 1 and len(alt) == 1:
        return chrom, pos + 1, pos + len(ref) - 1, ref[1:], '-'
    else:
        return chrom, pos, pos + len(ref) - 1, ref, alt


def process(input_path, out_dir, genome='hg38', build='156'):
    out_txt = Path(out_dir) / f'{genome}_dbsnp{build}.txt'
    out_idx = Path(out_dir) / f'{genome}_dbsnp{build}.txt.idx'
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f'Writing: {out_txt}')
    header = '#Chr\tStart\tEnd\tRef\tAlt\trsID'

    count = 0
    skip_no_rs = 0
    skip_chrom = 0

    with open(out_txt, 'w') as fout:
        fout.write(header + '\n')
        with open_vcf(input_path) as fin:
            for raw in fin:
                if raw.startswith('#'):
                    continue
                cols = raw.rstrip('\n').split('\t', 8)
                if len(cols) < 5:
                    continue
                raw_chrom, pos, rsid, ref, alt = cols[0], cols[1], cols[2], cols[3], cols[4]

                # Skip non-rs IDs (dbSNP also contains ss-IDs)
                if not rsid.startswith('rs'):
                    skip_no_rs += 1
                    continue

                chrom = normalize_chrom(raw_chrom)
                # Only canonical chromosomes
                if chrom not in {str(i) for i in range(1, 23)} | {'X', 'Y', 'M', 'MT'}:
                    skip_chrom += 1
                    continue

                # For multi-allelic sites, emit one row per alt allele
                for a in alt.split(','):
                    a_chrom, a_start, a_end, a_ref, a_alt = vcf_to_annovar_coords(chrom, pos, ref, a)
                    fout.write(f'{a_chrom}\t{a_start}\t{a_end}\t{a_ref}\t{a_alt}\t{rsid}\n')

                count += 1
                if count % 5_000_000 == 0:
                    print(f'  {count:,} rsIDs written...')

    print(f'Done: {count:,} rsIDs written')
    print(f'  Skipped: {skip_no_rs:,} non-rs IDs, {skip_chrom:,} non-standard chromosomes')
    print(f'\nBuilding index: {out_idx}')
    _build_idx(out_txt, out_idx)
    print(f'Index done. Load with:')
    print(f'  varnova table ... --filter-db {out_txt} --label rsID')


def _build_idx(txt_path, idx_path):
    offsets = {}
    with open(txt_path, 'rb') as f:
        pos = 0
        for line in f:
            if line.startswith(b'#'):
                pos += len(line)
                continue
            chrom = line.split(b'\t', 1)[0].decode('ascii', errors='replace')
            if chrom not in offsets:
                offsets[chrom] = pos
            pos += len(line)

    with open(idx_path, 'w') as f:
        for chrom, offset in sorted(offsets.items()):
            f.write(f'{chrom}\t{offset}\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', help='dbSNP VCF file (.gz)')
    parser.add_argument('--out-dir', default='humandb', help='Output directory (default: humandb/)')
    parser.add_argument('--genome', default='hg38', help='Genome build label (default: hg38)')
    parser.add_argument('--build', default='156', help='dbSNP build number (default: 156)')
    args = parser.parse_args()

    process(Path(args.input), Path(args.out_dir), genome=args.genome, build=args.build)


if __name__ == '__main__':
    main()
