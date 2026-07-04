#!/usr/bin/env python3
"""
Convert EVE (Evolutionary model of Variant Effect) scores to VarNova filter-db format.

EVE provides missense pathogenicity scores for ~36M human protein variants.
Source: https://evemodel.org/download/protein

EVE provides per-gene CSV files. This script processes all gene files in a
directory and merges them into a single ANNOVAR-format filter-db.

The mapping from protein variant to genome position requires a variant-to-genome
coordinate file. Two input modes are supported:

MODE 1 (recommended): Pre-mapped VCF or TSV file
  Some public resources (e.g. EVE-db at OpenCravat) provide EVE scores already
  mapped to hg38 genome coordinates.
  Format: Chr  Pos  Ref  Alt  EVE_score  EVE_class  protein_variant

MODE 2: Per-gene CSVs with coordinate mapping file
  Requires: (1) EVE gene CSV directory, (2) a coordinates TSV mapping
  protein_variant → Chr:Pos:Ref:Alt

OUTPUT: hg38_eve.txt  (ANNOVAR-style filter-db)

Column schema:
  Chr  Start  End  Ref  Alt  EVE_score  EVE_class  protein_variant

  col 0 = EVE_score (0–1; higher = more pathogenic)
  col 1 = EVE_class (0=uncertain, 1=benign, 2=pathogenic)
  col 2 = protein_variant (e.g. BRCA1_p.Arg1699Trp)

Usage:
  # From pre-mapped TSV/VCF:
  python3 prepare_eve.py eve_hg38_mapped.tsv.gz --mode mapped --out-dir humandb/

  # From EVE gene CSVs (requires coordinate mapping):
  python3 prepare_eve.py eve_gene_csvs/ --mode genes \\
    --coord-map hg38_eve_coords.tsv --out-dir humandb/
"""

import argparse
import csv
import gzip
import os
import sys
from pathlib import Path


def open_file(path):
    p = str(path)
    if p.endswith('.gz'):
        return gzip.open(p, 'rt', encoding='utf-8', errors='replace')
    return open(p, 'r', encoding='utf-8', errors='replace')


def norm_chrom(chrom):
    if not chrom.startswith('chr'):
        return f'chr{chrom}'
    return chrom


def process_mapped(input_path, out_path):
    """Process a pre-mapped TSV/VCF where genomic coords are already available."""
    count = 0
    skip = 0

    with open_file(input_path) as fin, open(out_path, 'w') as fout:
        fout.write('#Chr\tStart\tEnd\tRef\tAlt\tEVE_score\tEVE_class\tprotein_variant\n')

        ci_chrom, ci_pos, ci_ref, ci_alt, ci_score, ci_cls, ci_pvar = 0, 1, 2, 3, 4, 5, 6

        for raw in fin:
            line = raw.rstrip('\n')
            if not line or line.startswith('##'):
                continue

            if line.startswith('#'):
                cols = line.lstrip('#').split('\t')
                for i, c in enumerate(cols):
                    c = c.lower()
                    if c in ('chr', 'chrom', '#chrom'):  ci_chrom = i
                    elif c in ('pos', 'start', 'position'): ci_pos = i
                    elif c in ('ref', 'reference'):      ci_ref = i
                    elif c in ('alt', 'alternate'):      ci_alt = i
                    elif 'eve_score' in c or ('score' in c and 'eve' in c): ci_score = i
                    elif 'eve_class' in c or ('class' in c and 'eve' in c): ci_cls = i
                    elif 'protein' in c or 'variant' in c or 'hgvs' in c:  ci_pvar = i
                continue

            cols = line.split('\t')
            if len(cols) <= max(ci_chrom, ci_pos, ci_ref, ci_alt, ci_score):
                skip += 1
                continue

            chrom = norm_chrom(cols[ci_chrom])
            pos   = cols[ci_pos]
            ref   = cols[ci_ref]
            alt   = cols[ci_alt]
            score = cols[ci_score].strip()
            cls   = cols[ci_cls].strip() if ci_cls < len(cols) else '.'
            pvar  = cols[ci_pvar].strip() if ci_pvar < len(cols) else '.'

            if not score or score == '.':
                skip += 1
                continue

            fout.write(f'{chrom}\t{pos}\t{pos}\t{ref}\t{alt}\t{score}\t{cls}\t{pvar}\n')
            count += 1

    return count, skip


def process_genes(gene_dir, coord_map_path, out_path):
    """
    Process per-gene EVE CSVs using a coordinate mapping file.

    coord_map format (TSV, no header required):
      protein_variant  Chr  Pos  Ref  Alt
    """
    print(f'Loading coordinate map from: {coord_map_path}')
    coords = {}
    with open_file(coord_map_path) as f:
        for line in f:
            line = line.rstrip('\n')
            if not line or line.startswith('#'):
                continue
            parts = line.split('\t')
            if len(parts) >= 5:
                pvar = parts[0].strip()
                coords[pvar] = (parts[1], parts[2], parts[3], parts[4])
    print(f'  {len(coords):,} coordinate mappings loaded')

    gene_csvs = sorted(Path(gene_dir).glob('*.csv')) + sorted(Path(gene_dir).glob('*.csv.gz'))
    if not gene_csvs:
        sys.exit(f'ERROR: no .csv files found in {gene_dir}')

    count = 0
    skip = 0

    with open(out_path, 'w') as fout:
        fout.write('#Chr\tStart\tEnd\tRef\tAlt\tEVE_score\tEVE_class\tprotein_variant\n')

        for csv_path in gene_csvs:
            with open_file(csv_path) as fin:
                reader = csv.DictReader(fin)
                for row in reader:
                    pvar = row.get('protein_variant') or row.get('mutation') or ''
                    score_raw = row.get('EVE_scores_ASM') or row.get('score') or ''
                    cls_raw = row.get('EVE_classes_75_pct_retained_ASM') or row.get('class') or '.'
                    pvar = pvar.strip()
                    score = score_raw.strip()
                    cls = cls_raw.strip()

                    if not pvar or not score:
                        skip += 1
                        continue

                    coord = coords.get(pvar)
                    if coord is None:
                        skip += 1
                        continue

                    chrom, pos, ref, alt = coord
                    chrom = norm_chrom(chrom)
                    fout.write(f'{chrom}\t{pos}\t{pos}\t{ref}\t{alt}\t{score}\t{cls}\t{pvar}\n')
                    count += 1

    return count, skip


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('input', help='Pre-mapped TSV/VCF file or directory of per-gene CSVs')
    p.add_argument('--mode', choices=['mapped', 'genes'], default='mapped',
                   help='Input mode (default: mapped)')
    p.add_argument('--coord-map', help='Coordinate mapping file (required for --mode genes)')
    p.add_argument('--out-dir', default='humandb')
    args = p.parse_args()

    out_path = Path(args.out_dir) / 'hg38_eve.txt'
    Path(args.out_dir).mkdir(parents=True, exist_ok=True)
    print(f'Writing: {out_path}')

    if args.mode == 'genes':
        if not args.coord_map:
            sys.exit('ERROR: --coord-map is required for --mode genes')
        count, skip = process_genes(args.input, args.coord_map, out_path)
    else:
        count, skip = process_mapped(Path(args.input), out_path)

    print(f'Done: {count:,} variants written, {skip:,} skipped')
    print(f'\nLoad with:')
    print(f'  varnova table ... --filter-db {out_path}')
    print(f'\nNote: EVE scores are added to the ACMG PP3/BP4 fallback vote automatically')
    print(f'(auto-detected by "eve" in the filename).')


if __name__ == '__main__':
    main()
