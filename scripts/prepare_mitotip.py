#!/usr/bin/env python3
"""
Convert MitoTip tRNA pathogenicity scores to VarNova MtDb format.

MitoTip scores all tRNA variants in the MT genome. The public scoring file
is available at https://www.mitomap.org/cgi-bin/mitotip.cgi (bulk download)
or via the supplementary data of Sonney et al. 2017 (PLOS Genetics).

Expected input format (tab-separated):
  Position  Ref  Alt  MitoTip_Score  Quartile  Prediction  ...

Common column names (auto-detected):
  "position"/"pos", "ref"/"reference", "alt"/"alternate", "score"/"mitotip_score",
  "quartile", "prediction"/"pathogenicity"

OUTPUT: mitotip_scores.txt  (VarNova MtDb TSV)

Column schema:
  #Pos  Ref  Alt  Score  Prediction

Predictions are normalized:
  "likely pathogenic" / Q4 (top quartile) → "Likely_Pathogenic"
  "possibly pathogenic"                   → "Possibly_Pathogenic"
  "neutral" / "benign"                    → "Neutral"
  "possibly benign"                       → "Possibly_Benign"

Usage:
  python3 prepare_mitotip.py mitotip_predictions.txt --out-dir humandb/
"""

import argparse
import csv
import sys
from pathlib import Path


PRED_MAP = {
    'likely pathogenic': 'Likely_Pathogenic',
    'likely_pathogenic': 'Likely_Pathogenic',
    'possibly pathogenic': 'Possibly_Pathogenic',
    'possibly_pathogenic': 'Possibly_Pathogenic',
    'pathogenic': 'Likely_Pathogenic',
    'possibly benign': 'Possibly_Benign',
    'possibly_benign': 'Possibly_Benign',
    'neutral': 'Neutral',
    'benign': 'Neutral',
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


def process(input_path, out_dir):
    out_path = Path(out_dir) / 'mitotip_scores.txt'
    Path(out_dir).mkdir(parents=True, exist_ok=True)

    print(f'Reading: {input_path}')
    print(f'Writing: {out_path}')

    count = 0
    skip = 0

    with open(input_path, 'r', encoding='utf-8', errors='replace', newline='') as fin, \
         open(out_path, 'w') as fout:

        # Skip comment lines before header
        lines = []
        for line in fin:
            if not line.startswith('#'):
                lines.append(line)
                break
        for line in fin:
            lines.append(line)

        import io
        reader = csv.reader(io.StringIO(''.join(lines)), delimiter='\t')
        header = next(reader)

        pos_col  = find_col(header, 'position', 'pos', 'Position', 'Pos', 'mt_position')
        ref_col  = find_col(header, 'ref', 'reference', 'Ref', 'Reference', 'ref_allele')
        alt_col  = find_col(header, 'alt', 'alternate', 'Alt', 'Alternate', 'alt_allele', 'variant')
        score_col= find_col(header, 'score', 'mitotip_score', 'MitoTip_Score', 'mitotip', 'Score')
        pred_col = find_col(header, 'prediction', 'pathogenicity', 'Prediction', 'Pathogenicity',
                            'classification', 'quartile_prediction')

        if pos_col is None:
            sys.exit(f'ERROR: could not find position column. Available: {header}')
        if score_col is None:
            sys.exit(f'ERROR: could not find score column. Available: {header}')

        fout.write('#Pos\tRef\tAlt\tScore\tPrediction\n')

        for row in reader:
            if not row:
                continue

            pos_raw = row[pos_col].strip() if pos_col < len(row) else ''
            if not pos_raw or not pos_raw.isdigit():
                skip += 1
                continue

            ref = row[ref_col].strip().upper() if ref_col is not None and ref_col < len(row) else '.'
            alt = row[alt_col].strip().upper() if alt_col is not None and alt_col < len(row) else '.'
            score = row[score_col].strip() if score_col < len(row) else '.'

            if pred_col is not None and pred_col < len(row):
                pred = normalize_pred(row[pred_col])
            elif score not in ('.', ''):
                # Derive prediction from score if no prediction column
                try:
                    v = float(score)
                    if v >= 16.25:
                        pred = 'Likely_Pathogenic'
                    elif v >= 12.66:
                        pred = 'Possibly_Pathogenic'
                    elif v >= 8.44:
                        pred = 'Possibly_Benign'
                    else:
                        pred = 'Neutral'
                except ValueError:
                    pred = '.'
            else:
                pred = '.'

            if not ref:
                ref = '.'
            if not alt:
                alt = '.'
            if not score:
                score = '.'

            fout.write(f'{pos_raw}\t{ref}\t{alt}\t{score}\t{pred}\n')
            count += 1

    print(f'Done: {count:,} MitoTip entries written, {skip:,} skipped')
    print(f'\nLoad with:')
    print(f'  varnova table ... --split-output --mitotip-db {out_path}')
    print(f'\nNote: MitoTip scores are only used for tRNA loci (varnova-anno gates on tRNA position).')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('input', help='MitoTip predictions TSV')
    p.add_argument('--out-dir', default='humandb')
    args = p.parse_args()
    process(Path(args.input), args.out_dir)


if __name__ == '__main__':
    main()
