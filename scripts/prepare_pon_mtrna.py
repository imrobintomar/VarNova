#!/usr/bin/env python3
"""
Convert PON-mt-tRNA pathogenicity predictions to VarNova MtDb format.

PON-mt-tRNA (Pathogenicity predictor Of Non-synonymous mitochondrial tRNA mutations)
scores variants in mitochondrial tRNA genes.

Download the "all_mutations" file from http://structure.bmc.lu.se/PON-mt-tRNA/

Expected input format (tab-separated, has a header line):
  Position  Ref  Alt  Score  Prediction  tRNA_gene  ...

or the older flat file format:
  <pos>  <ref>  <alt>  <score>  <class>

OUTPUT: pon_mtrna.txt  (VarNova MtDb TSV)

Column schema:
  #Pos  Ref  Alt  Score  Prediction

Predictions are normalised to:
  "Pathogenic" / "Likely_Pathogenic" / "Possibly_Pathogenic" /
  "Neutral" / "Possibly_Neutral"

Usage:
  python3 prepare_pon_mtrna.py pon_mtrna_all_mutations.txt --out-dir humandb/
"""

import argparse
import csv
import re
import sys
from pathlib import Path


PRED_MAP = {
    'pathogenic':           'Pathogenic',
    'disease':              'Pathogenic',
    'likely pathogenic':    'Likely_Pathogenic',
    'likely_pathogenic':    'Likely_Pathogenic',
    'possibly pathogenic':  'Possibly_Pathogenic',
    'possibly_pathogenic':  'Possibly_Pathogenic',
    'neutral':              'Neutral',
    'benign':               'Neutral',
    'likely neutral':       'Likely_Neutral',
    'likely_neutral':       'Likely_Neutral',
    'possibly neutral':     'Possibly_Neutral',
    'possibly_neutral':     'Possibly_Neutral',
    'polymorphism':         'Neutral',
}


def normalize_pred(s):
    key = s.strip().lower()
    return PRED_MAP.get(key, s.strip().replace(' ', '_') or '.')


def find_col(header, *candidates):
    for c in candidates:
        for i, h in enumerate(header):
            if h.strip().lower() == c.lower():
                return i
    return None


def looks_like_int(s):
    try:
        int(s)
        return True
    except ValueError:
        return False


def process(input_path, out_dir):
    out_path = Path(out_dir) / 'pon_mtrna.txt'
    Path(out_dir).mkdir(parents=True, exist_ok=True)

    print(f'Reading: {input_path}')
    print(f'Writing: {out_path}')

    count = 0
    skip = 0

    with open(input_path, 'r', encoding='utf-8', errors='replace', newline='') as fin, \
         open(out_path, 'w') as fout:

        fout.write('#Pos\tRef\tAlt\tScore\tPrediction\n')

        # Read all non-comment lines
        raw_lines = [l for l in fin if not l.startswith('##')]

        if not raw_lines:
            sys.exit('ERROR: input file appears empty')

        # Check if first non-comment line is a header or data
        first = raw_lines[0].strip().split('\t')
        has_header = not looks_like_int(first[0])

        reader = csv.reader(raw_lines, delimiter='\t')
        header = None

        if has_header:
            header = next(reader)
            pos_col  = find_col(header, 'position', 'pos', 'Position', 'Pos', 'mt_pos')
            ref_col  = find_col(header, 'ref', 'Ref', 'reference', 'ref_allele', 'Reference')
            alt_col  = find_col(header, 'alt', 'Alt', 'alternate', 'alt_allele', 'Alternate', 'variant')
            score_col= find_col(header, 'score', 'Score', 'pon_score', 'PON_score', 'pathogenicity_score')
            pred_col = find_col(header, 'prediction', 'Prediction', 'class', 'Class', 'classification',
                                'pathogenicity', 'Pathogenicity', 'category')
        else:
            # Assume positional: col 0=pos, 1=ref, 2=alt, 3=score, 4=pred
            pos_col, ref_col, alt_col, score_col, pred_col = 0, 1, 2, 3, 4

        if pos_col is None:
            sys.exit(f'ERROR: could not find position column. Available: {header}')

        for row in reader:
            if not row:
                continue

            pos_raw = row[pos_col].strip() if pos_col < len(row) else ''
            if not pos_raw or not pos_raw.isdigit():
                skip += 1
                continue

            ref = row[ref_col].strip().upper() if ref_col is not None and ref_col < len(row) else '.'
            alt = row[alt_col].strip().upper() if alt_col is not None and alt_col < len(row) else '.'
            score = row[score_col].strip() if score_col is not None and score_col < len(row) else '.'
            pred_raw = row[pred_col].strip() if pred_col is not None and pred_col < len(row) else ''
            pred = normalize_pred(pred_raw) if pred_raw else '.'

            # If no prediction column, derive from score
            if pred == '.' and score not in ('.', ''):
                try:
                    v = float(score)
                    if v >= 0.7:
                        pred = 'Pathogenic'
                    elif v >= 0.5:
                        pred = 'Possibly_Pathogenic'
                    elif v >= 0.3:
                        pred = 'Possibly_Neutral'
                    else:
                        pred = 'Neutral'
                except ValueError:
                    pass

            if not ref:
                ref = '.'
            if not alt:
                alt = '.'
            if not score:
                score = '.'

            fout.write(f'{pos_raw}\t{ref}\t{alt}\t{score}\t{pred}\n')
            count += 1

    print(f'Done: {count:,} PON-mt-tRNA entries written, {skip:,} skipped')
    print(f'\nLoad with:')
    print(f'  varnova table ... --split-output --pon-mtrna-db {out_path}')
    print(f'\nNote: PON-mt-tRNA scores are only used for tRNA loci (varnova-anno gates on tRNA position).')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('input', help='PON-mt-tRNA all_mutations TSV')
    p.add_argument('--out-dir', default='humandb')
    args = p.parse_args()
    process(Path(args.input), args.out_dir)


if __name__ == '__main__':
    main()
