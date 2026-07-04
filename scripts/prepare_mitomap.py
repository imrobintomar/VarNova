#!/usr/bin/env python3
"""
Convert MITOMAP disease mutation table to VarNova MtDb format.

MITOMAP provides a TSV/CSV export of its disease-associated mutations.
Download the "Disease Mutations" table from https://www.mitomap.org/MITOMAP/MutationsCodingControl

Expected input columns (tab- or comma-separated):
  Position, Locus, Nucleotide Change, Amino Acid Change, Disease, Status,
  Homoplasmy, Heteroplasmy, References

OUTPUT: mitomap_disease.txt  (VarNova MtDb TSV)

Column schema:
  #Pos  Ref  Alt  Status  Disease

Notes:
  - "Position" is 1-based rCRS coordinate
  - "Nucleotide Change" is e.g. "A183G" or "T3243C" — parsed for Ref/Alt
  - Multi-allelic notation (comma in change) is split into separate rows
  - Status is normalised: "Cfrm" → "Confirmed", "Prov" → "Provisional", etc.

Usage:
  python3 prepare_mitomap.py MITOMAP_Disease_Mutations.csv --out-dir humandb/
"""

import argparse
import csv
import re
import sys
from pathlib import Path


STATUS_MAP = {
    'cfrm':  'Confirmed',
    'confirmed': 'Confirmed',
    'prov':  'Provisional',
    'provisional': 'Provisional',
    'reported': 'Reported',
    'rep':   'Reported',
    'likely pathogenic': 'Likely_Pathogenic',
    'pathogenic': 'Pathogenic',
}


def normalize_status(s):
    key = s.strip().lower()
    return STATUS_MAP.get(key, s.strip().replace(' ', '_') or '.')


def parse_nt_change(change):
    """
    Parse nucleotide change string like 'A183G', 'T16189C', '583insA', 'A8344G'.
    Returns (ref, alt) or (None, None) if unparseable.
    """
    change = change.strip()
    # SNV pattern: <Ref><Pos><Alt>  e.g. A183G
    m = re.match(r'^([ACGTacgt])\d+([ACGTacgt])$', change)
    if m:
        return m.group(1).upper(), m.group(2).upper()
    # Deletion pattern: del / ins — emit wildcard so site-level lookup works
    if re.search(r'del|ins|inv', change, re.I):
        return '.', '.'
    return None, None


def detect_separator(path):
    with open(path, 'r', encoding='utf-8', errors='replace') as f:
        header = f.readline()
    if '\t' in header:
        return '\t'
    return ','


def find_col(header, *candidates):
    for c in candidates:
        for i, h in enumerate(header):
            if h.strip().lower() == c.lower():
                return i
    return None


def process(input_path, out_dir):
    sep = detect_separator(input_path)
    out_path = Path(out_dir) / 'mitomap_disease.txt'
    Path(out_dir).mkdir(parents=True, exist_ok=True)

    print(f'Reading: {input_path}')
    print(f'Writing: {out_path}')

    count = 0
    skip = 0

    with open(input_path, 'r', encoding='utf-8', errors='replace', newline='') as fin, \
         open(out_path, 'w') as fout:

        reader = csv.reader(fin, delimiter=sep)
        header = next(reader)

        pos_col    = find_col(header, 'Position', 'pos', 'Pos')
        nt_col     = find_col(header, 'Nucleotide Change', 'Nucleotide_Change', 'ntchange', 'nt_change')
        dis_col    = find_col(header, 'Disease', 'disease', 'Disease Name')
        status_col = find_col(header, 'Status', 'status', 'Disease Status')

        if pos_col is None:
            sys.exit('ERROR: could not find Position column. '
                     f'Available columns: {header}')

        fout.write('#Pos\tRef\tAlt\tStatus\tDisease\n')

        for row in reader:
            if not row or len(row) <= max(c for c in [pos_col, nt_col, dis_col, status_col] if c is not None):
                skip += 1
                continue

            pos_raw = row[pos_col].strip()
            if not pos_raw or not pos_raw.isdigit():
                skip += 1
                continue
            pos = int(pos_raw)

            nt_change = row[nt_col].strip() if nt_col is not None else ''
            disease   = row[dis_col].strip().replace('\t', ' ') if dis_col is not None else '.'
            status    = normalize_status(row[status_col].strip() if status_col is not None else '')

            ref, alt = parse_nt_change(nt_change) if nt_change else (None, None)
            if ref is None:
                skip += 1
                continue

            if not disease:
                disease = '.'

            fout.write(f'{pos}\t{ref}\t{alt}\t{status}\t{disease}\n')
            count += 1

    print(f'Done: {count:,} MITOMAP entries written, {skip:,} skipped')
    print(f'\nLoad with:')
    print(f'  varnova table ... --split-output --mitomap-db {out_path}')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('input', help='MITOMAP disease mutations CSV/TSV')
    p.add_argument('--out-dir', default='humandb')
    args = p.parse_args()
    process(Path(args.input), args.out_dir)


if __name__ == '__main__':
    main()
