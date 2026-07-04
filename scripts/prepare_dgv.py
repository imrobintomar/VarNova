#!/usr/bin/env python3
"""
Convert DGV (Database of Genomic Variants) to VarNova SV database TSV format.

INPUT:  GRCh38_hg38_variants_2020-02-25.txt  (DGV GRCh38 release)

OUTPUT: hg38_dgv.txt  +  hg38_dgv.txt.idx

Column schema (VarNova SvDb format):
  #Chr  Start  End  SvType  AF  ID  studies

Download:
  wget http://dgv.tcag.ca/dgv/docs/GRCh38_hg38_variants_2020-02-25.txt
  # or the latest release from:
  http://dgv.tcag.ca/dgv/app/downloads

DGV variant types mapped to VarNova SvType:
  deletion, loss          → DEL
  duplication, gain,
  insertion, tandem duplication → DUP
  inversion               → INV
  complex, OTHER          → CPX
  mobile element          → INS

Usage:
  python3 prepare_dgv.py GRCh38_hg38_variants_2020-02-25.txt --out-dir humandb/
"""

import argparse
import sys
from pathlib import Path

# DGV variant type → VarNova SvType
TYPE_MAP = {
    'deletion':            'DEL',
    'loss':                'DEL',
    'duplication':         'DUP',
    'gain':                'DUP',
    'insertion':           'DUP',
    'tandem duplication':  'DUP',
    'inversion':           'INV',
    'complex':             'CPX',
    'sequence alteration': 'CPX',
    'mobile element insertion': 'INS',
    'novel sequence insertion':  'INS',
    'other':               'CPX',
}


def map_type(raw):
    return TYPE_MAP.get(raw.lower().strip(), 'CPX')


def process(input_path, out_dir, genome='hg38'):
    out_txt = Path(out_dir) / f'{genome}_dgv.txt'
    out_idx = Path(out_dir) / f'{genome}_dgv.txt.idx'
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f'Reading: {input_path}')
    print(f'Writing: {out_txt}')

    count = 0
    skip = 0

    with open(input_path, 'r', encoding='utf-8', errors='replace') as fin, \
         open(out_txt, 'w') as fout:

        fout.write('#Chr\tStart\tEnd\tSvType\tAF\tID\tstudies\n')

        header = fin.readline().rstrip('\n').split('\t')
        # Locate columns by name
        idx = {h.lower(): i for i, h in enumerate(header)}

        def col(name, default=''):
            return lambda row: row[idx[name]] if name in idx and idx[name] < len(row) else default

        get_id    = col('variantaccession')
        get_chr   = col('chr')
        get_start = col('start')
        get_end   = col('end')
        get_type  = col('variantsubtype')
        get_freq  = col('frequency')
        get_stud  = col('studies')

        for raw in fin:
            row = raw.rstrip('\n').split('\t')
            chrom = get_chr(row).lstrip('chr')
            if not chrom:
                skip += 1
                continue
            try:
                start = int(get_start(row))
                end   = int(get_end(row))
            except ValueError:
                skip += 1
                continue

            sv_type = map_type(get_type(row))
            freq    = get_freq(row) or '.'
            # DGV reports frequency as a fraction 0-1 or percentage — normalise
            if freq not in ('.', ''):
                try:
                    f = float(freq)
                    if f > 1.0:
                        f /= 100.0  # convert percentage
                    freq = f'{f:.6f}'
                except ValueError:
                    freq = '.'

            vid    = get_id(row) or '.'
            stud   = get_stud(row) or '.'
            fout.write(f'{chrom}\t{start}\t{end}\t{sv_type}\t{freq}\t{vid}\t{stud}\n')
            count += 1
            if count % 100_000 == 0:
                print(f'  {count:,} records written...')

    print(f'Done: {count:,} written, {skip:,} skipped')
    _build_idx(out_txt, out_idx)
    print(f'Index: {out_idx}')
    print(f'\nLoad with:')
    print(f'  varnova table ... --split-output --dgv-db {out_txt}')


def _build_idx(txt, idx):
    offsets = {}
    with open(txt, 'rb') as f:
        pos = 0
        for line in f:
            if line.startswith(b'#'):
                pos += len(line)
                continue
            chrom = line.split(b'\t', 1)[0].decode('ascii', errors='replace')
            if chrom not in offsets:
                offsets[chrom] = pos
            pos += len(line)
    with open(idx, 'w') as f:
        for chrom, offset in sorted(offsets.items()):
            f.write(f'{chrom}\t{offset}\n')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('input', help='DGV TXT file')
    p.add_argument('--out-dir', default='humandb')
    p.add_argument('--genome', default='hg38')
    args = p.parse_args()
    process(Path(args.input), Path(args.out_dir), args.genome)


if __name__ == '__main__':
    main()
