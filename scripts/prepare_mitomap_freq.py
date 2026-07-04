#!/usr/bin/env python3
"""
Convert MITOMAP Marker Finder XLSX to VarNova MtDb format.

INPUT:  marker_finder.xlsx  (MITOMAP Marker Finder export)
        Columns: Index, Locus, Position, rCRS nt, Variant nt,
                 Overall Variant Count, Overall Variant Frequency,
                 Frequency in Lineage L, Frequency in Lineage M,
                 Frequency in Lineage N, Allele, Ancestral Variant (RSRS50)

        Report covers 65,260 sequences: L=11%, M=21%, N=68%

OUTPUT: mitomap_freq.txt  (VarNova MtDb TSV)

Column schema (cols 0-4 used by annotate_mt via MtDb.get()):
  #Pos  Ref  Alt  AF  AF_L  AF_M  AF_N  Count  RSRS50

  col 0 = AF       overall allele frequency (fraction, not %)
  col 1 = AF_L     frequency in haplogroup L ("African")
  col 2 = AF_M     frequency in haplogroup M ("Asian")
  col 3 = AF_N     frequency in haplogroup N ("Eurasian")
  col 4 = Count    raw observed count in the 65k-sequence set
  col 5 = RSRS50   whether this is an ancestral RSRS variant (Yes/No)

Usage:
  python3 prepare_mitomap_freq.py marker_finder.xlsx --out-dir humandb/
"""

import argparse
import sys
from pathlib import Path

try:
    import openpyxl
except ImportError:
    sys.exit('ERROR: openpyxl required — pip install openpyxl')


def pct_to_frac(s):
    """Convert '0.02%' → '0.0002', '0.00%' → '0.0'."""
    if s is None:
        return '.'
    s = str(s).strip().rstrip('%')
    try:
        return str(float(s) / 100.0)
    except ValueError:
        return '.'


def find_header_row(ws):
    """Return 1-based row index of the data header."""
    for i, row in enumerate(ws.iter_rows(values_only=True), start=1):
        if row and str(row[0]).strip() == 'Index':
            return i
    return None


def process(input_path, out_dir, skip_indels=False):
    wb = openpyxl.load_workbook(input_path, read_only=True, data_only=True)
    ws = wb.active

    header_row = find_header_row(ws)
    if header_row is None:
        sys.exit('ERROR: could not locate header row (looking for "Index" in col A)')

    out_path = Path(out_dir) / 'mitomap_freq.txt'
    Path(out_dir).mkdir(parents=True, exist_ok=True)

    print(f'Reading: {input_path}')
    print(f'Header at row: {header_row}')
    print(f'Writing: {out_path}')

    count = 0
    skip = 0
    snv_skip = 0

    with open(out_path, 'w') as fout:
        fout.write('#Pos\tRef\tAlt\tAF\tAF_L\tAF_M\tAF_N\tCount\tRSRS50\n')

        for i, row in enumerate(ws.iter_rows(values_only=True), start=1):
            if i <= header_row:
                continue
            if not row or row[0] is None:
                continue

            # Columns: Index(0) Locus(1) Position(2) rCRS_nt(3) Variant_nt(4)
            #          Count(5) AF_pct(6) AF_L_pct(7) AF_M_pct(8) AF_N_pct(9)
            #          Allele(10) RSRS50(11)
            pos_raw    = row[2]
            ref        = str(row[3]).strip().upper() if row[3] is not None else '.'
            alt        = str(row[4]).strip().upper() if row[4] is not None else '.'
            count_raw  = row[5]
            af_pct     = row[6]
            af_l_pct   = row[7]
            af_m_pct   = row[8]
            af_n_pct   = row[9]
            rsrs50     = str(row[11]).strip() if row[11] is not None else '.'

            if pos_raw is None:
                skip += 1
                continue

            try:
                pos = int(pos_raw)
            except (ValueError, TypeError):
                skip += 1
                continue

            if skip_indels and (len(ref) != 1 or len(alt) != 1):
                snv_skip += 1
                continue

            af   = pct_to_frac(af_pct)
            af_l = pct_to_frac(af_l_pct)
            af_m = pct_to_frac(af_m_pct)
            af_n = pct_to_frac(af_n_pct)
            cnt  = str(int(count_raw)) if count_raw is not None else '.'

            fout.write(f'{pos}\t{ref}\t{alt}\t{af}\t{af_l}\t{af_m}\t{af_n}\t{cnt}\t{rsrs50}\n')
            count += 1

    print(f'Done: {count:,} variants written, {skip:,} skipped, {snv_skip:,} indels excluded')
    print(f'\nLoad with:')
    print(f'  varnova table ... --split-output --mitomap-freq-db {out_path}')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('input', help='marker_finder.xlsx')
    p.add_argument('--out-dir', default='humandb')
    p.add_argument('--snv-only', action='store_true',
                   help='Exclude indels (keep only single-nt substitutions)')
    args = p.parse_args()
    process(Path(args.input), args.out_dir, skip_indels=args.snv_only)


if __name__ == '__main__':
    main()
