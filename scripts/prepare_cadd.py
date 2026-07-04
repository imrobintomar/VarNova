#!/usr/bin/env python3
"""
Convert CADD precomputed score files to VarNova/ANNOVAR filter-DB format.

INPUT:  CADD v1.7 precomputed TSV (whole-genome or exome subset)
        whole_genome_SNVs.tsv.gz          (~88 GB compressed, all positions)
        gnomad.genomes.r3.0.indel.tsv.gz  (indels)

OUTPUT: hg38_cadd17.txt  +  hg38_cadd17.txt.idx

Download:
  https://cadd.gs.washington.edu/download
  # SNVs (whole genome, large file):
  wget https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz
  # Exome subset (smaller, ~1 GB):
  wget https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/gnomad.genomes.r4.0.indel.tsv.gz

CADD TSV format (tab-separated, no header):
  #Chrom  Pos  Ref  Alt  RawScore  PHRED
  1       925952  C  A  0.123  4.56

Usage:
  python3 prepare_cadd.py whole_genome_SNVs.tsv.gz [--out-dir humandb/]
  python3 prepare_cadd.py whole_genome_SNVs.tsv.gz gnomad.genomes.r4.0.indel.tsv.gz
"""

import argparse
import gzip
import sys
from pathlib import Path


def open_tsv(path):
    p = str(path)
    if p.endswith('.gz') or p.endswith('.bgz'):
        return gzip.open(p, 'rt', encoding='utf-8', errors='replace')
    return open(p, 'r', encoding='utf-8', errors='replace')


def vcf_to_annovar_coords(chrom, pos, ref, alt):
    """Convert CADD 1-based position to ANNOVAR coordinates."""
    chrom = chrom.lstrip('#').lstrip('chr')
    pos = int(pos)
    if len(ref) == 1 and len(alt) == 1:
        return chrom, pos, pos, ref, alt
    elif len(ref) == 1 and len(alt) > 1:
        return chrom, pos, pos, '-', alt[1:]
    elif len(ref) > 1 and len(alt) == 1:
        return chrom, pos + 1, pos + len(ref) - 1, ref[1:], '-'
    else:
        return chrom, pos, pos + len(ref) - 1, ref, alt


def process(input_paths, out_dir, genome='hg38', version='17'):
    out_txt = Path(out_dir) / f'{genome}_cadd{version}.txt'
    out_idx = Path(out_dir) / f'{genome}_cadd{version}.txt.idx'
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f'Writing: {out_txt}')
    # Col 6 = PHRED score (the widely-used score); raw score in col 7
    header = '#Chr\tStart\tEnd\tRef\tAlt\tCADD_phred\tCADD_raw'

    count = 0
    skip = 0

    with open(out_txt, 'w') as fout:
        fout.write(header + '\n')
        for tsv_path in input_paths:
            print(f'  reading: {tsv_path}')
            with open_tsv(tsv_path) as fin:
                for raw in fin:
                    # Skip comment/header lines
                    if raw.startswith('##') or raw.startswith('#Chrom\t'):
                        continue
                    cols = raw.rstrip('\n').split('\t')
                    if len(cols) < 6:
                        skip += 1
                        continue
                    chrom, pos, ref, alt, raw_score, phred = cols[0], cols[1], cols[2], cols[3], cols[4], cols[5]

                    # Strip leading '#' from first chromosome column (CADD file quirk)
                    chrom = chrom.lstrip('#')
                    if not phred or phred == '.':
                        skip += 1
                        continue

                    a_chrom, a_start, a_end, a_ref, a_alt = vcf_to_annovar_coords(chrom, pos, ref, alt)
                    fout.write(f'{a_chrom}\t{a_start}\t{a_end}\t{a_ref}\t{a_alt}\t{phred}\t{raw_score}\n')
                    count += 1
                    if count % 10_000_000 == 0:
                        print(f'  {count:,} variants written...')

    print(f'Done: {count:,} variants written, {skip:,} skipped')
    print(f'\nBuilding index: {out_idx}')
    _build_idx(out_txt, out_idx)
    print(f'Index done. Load with:')
    print(f'  varnova table ... --filter-db {out_txt} --db-columns CADD_phred')
    print(f'  Or to get both scores:')
    print(f'  varnova table ... --filter-db {out_txt} --db-columns CADD_phred,CADD_raw')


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
    parser.add_argument('inputs', nargs='+', help='CADD TSV file(s) (.gz)')
    parser.add_argument('--out-dir', default='humandb', help='Output directory (default: humandb/)')
    parser.add_argument('--genome', default='hg38', help='Genome build label (default: hg38)')
    parser.add_argument('--version', default='17', help='CADD version (default: 17 for v1.7)')
    args = parser.parse_args()

    process([Path(p) for p in args.inputs], Path(args.out_dir),
            genome=args.genome, version=args.version)


if __name__ == '__main__':
    main()
