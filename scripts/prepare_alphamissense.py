#!/usr/bin/env python3
"""
Convert AlphaMissense standalone VCF/TSV to VarNova filter-db format.

AlphaMissense scores all possible human missense SNVs (~71M entries).
Source: https://zenodo.org/records/8208688

INPUT (either):
  AlphaMissense_hg38.tsv.gz        — pre-computed TSV
  AlphaMissense_hg38.vcf.gz        — VCF format

OUTPUT: hg38_alphamissense.txt  (ANNOVAR-style filter-db)

Column schema:
  Chr  Start  End  Ref  Alt  Score  Class

  col 0 (score) = am_pathogenicity (0–1)
  col 1 (extra) = am_class (likely_pathogenic / likely_benign / ambiguous)

The score column name is "AlphaMissense_score" — this name is auto-detected
by varnova's dbNSFP offset logic as well, so loading as a standalone db works
the same as when the score comes from dbNSFP.

Usage:
  python3 prepare_alphamissense.py AlphaMissense_hg38.tsv.gz --out-dir humandb/
"""

import argparse
import gzip
import sys
from pathlib import Path


CHROM_MAP = {
    f'NC_{str(i).zfill(6)}.{v}': f'chr{c}'
    for i, c, v in [
        (1, 1, 11), (2, 2, 12), (3, 3, 12), (4, 4, 12), (5, 5, 10),
        (6, 6, 12), (7, 7, 14), (8, 8, 11), (9, 9, 12), (10, 10, 11),
        (11, 11, 10), (12, 12, 12), (13, 13, 11), (14, 14, 9), (15, 15, 10),
        (16, 16, 10), (17, 17, 11), (18, 18, 12), (19, 19, 10), (20, 20, 11),
        (21, 21, 9), (22, 22, 11), (23, 'X', 11), (24, 'Y', 10), (12920, 'M', 1),
    ]
}


def open_file(path):
    p = str(path)
    if p.endswith('.gz'):
        return gzip.open(p, 'rt', encoding='utf-8', errors='replace')
    return open(p, 'r', encoding='utf-8', errors='replace')


def detect_format(first_line):
    """Return 'tsv' or 'vcf'."""
    if first_line.startswith('##fileformat=VCF') or first_line.startswith('##'):
        return 'vcf'
    return 'tsv'


def norm_chrom(chrom):
    """Normalize chromosome: NC_000001.11 → chr1, 1 → chr1, chr1 → chr1."""
    if chrom in CHROM_MAP:
        return CHROM_MAP[chrom]
    if not chrom.startswith('chr'):
        return f'chr{chrom}'
    return chrom


def process(input_path, out_dir):
    out_path = Path(out_dir) / f'hg38_alphamissense.txt'
    Path(out_dir).mkdir(parents=True, exist_ok=True)

    print(f'Reading: {input_path}')
    print(f'Writing: {out_path}')

    count = 0
    skip = 0

    with open_file(input_path) as fin, open(out_path, 'w') as fout:
        fout.write('#Chr\tStart\tEnd\tRef\tAlt\tAlphaMissense_score\tam_class\n')

        first_data = None
        fmt = None

        for raw in fin:
            line = raw.rstrip('\n')

            # Detect format from first non-empty line
            if fmt is None:
                fmt = detect_format(line)

            if fmt == 'vcf':
                if line.startswith('#'):
                    continue
                cols = line.split('\t')
                if len(cols) < 8:
                    skip += 1
                    continue
                chrom = norm_chrom(cols[0])
                pos = cols[1]
                ref = cols[3]
                alt = cols[4]
                info = cols[7]

                # Parse INFO for AM score and class
                score = '.'
                cls = '.'
                for field in info.split(';'):
                    if field.startswith('am_pathogenicity='):
                        score = field.split('=', 1)[1]
                    elif field.startswith('am_class='):
                        cls = field.split('=', 1)[1]

                if score == '.':
                    skip += 1
                    continue

                start = pos
                end = pos
                fout.write(f'{chrom}\t{start}\t{end}\t{ref}\t{alt}\t{score}\t{cls}\n')
                count += 1

            else:
                # TSV format: #CHROM POS REF ALT genome am_pathogenicity am_class
                if line.startswith('#'):
                    # Parse header
                    cols = line.lstrip('#').split('\t')
                    try:
                        ci_chrom = cols.index('CHROM') if 'CHROM' in cols else 0
                        ci_pos   = cols.index('POS')   if 'POS'   in cols else 1
                        ci_ref   = cols.index('REF')   if 'REF'   in cols else 2
                        ci_alt   = cols.index('ALT')   if 'ALT'   in cols else 3
                        ci_score = next(i for i, c in enumerate(cols) if 'pathogenicity' in c.lower())
                        ci_cls   = next(i for i, c in enumerate(cols) if 'class' in c.lower())
                    except StopIteration:
                        ci_chrom, ci_pos, ci_ref, ci_alt, ci_score, ci_cls = 0, 1, 2, 3, 5, 6
                    continue

                cols = line.split('\t')
                if len(cols) < 6:
                    skip += 1
                    continue

                chrom = norm_chrom(cols[ci_chrom])
                pos   = cols[ci_pos]
                ref   = cols[ci_ref]
                alt   = cols[ci_alt]
                score = cols[ci_score].strip()
                cls   = cols[ci_cls].strip() if ci_cls < len(cols) else '.'

                if not score or score == '.':
                    skip += 1
                    continue

                fout.write(f'{chrom}\t{pos}\t{pos}\t{ref}\t{alt}\t{score}\t{cls}\n')
                count += 1

    print(f'Done: {count:,} variants written, {skip:,} skipped')
    print(f'\nLoad with:')
    print(f'  varnova table ... --filter-db {out_path} --db-columns AlphaMissense_score,am_class')
    print(f'\nOr load alongside other score DBs:')
    print(f'  --filter-db {out_path}  (score auto-detected as AlphaMissense_score for ACMG)')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('input', help='AlphaMissense_hg38.tsv.gz or .vcf.gz')
    p.add_argument('--out-dir', default='humandb')
    args = p.parse_args()
    process(Path(args.input), args.out_dir)


if __name__ == '__main__':
    main()
