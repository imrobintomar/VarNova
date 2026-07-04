#!/usr/bin/env python3
"""
Convert SpliceAI precomputed VCF to VarNova/ANNOVAR filter-DB format.

INPUT:  spliceai_scores.masked.snv.hg38.vcf.gz  (Illumina / gnomAD release)
OUTPUT: hg38_spliceai13_snv.txt  +  hg38_spliceai13_snv.txt.idx

Download source (choose one):
  https://basespace.illumina.com/s/otSPW8hnhaZR (SpliceAI v1.3.1, free registration)
  https://storage.googleapis.com/gcp-public-data--gnomad/papers/2019-spliceai/
      spliceai_scores.masked.snv.hg38.vcf.gz  (SNV ~2 GB)
      spliceai_scores.masked.indel.hg38.vcf.gz (indel ~300 MB)

Usage:
  python3 prepare_spliceai.py spliceai_scores.masked.snv.hg38.vcf.gz [--out-dir humandb/]
  python3 prepare_spliceai.py spliceai_scores.masked.snv.hg38.vcf.gz \
                              spliceai_scores.masked.indel.hg38.vcf.gz
"""

import argparse
import gzip
import os
import sys
from pathlib import Path


def open_vcf(path):
    p = str(path)
    if p.endswith('.gz') or p.endswith('.bgz'):
        return gzip.open(p, 'rt', encoding='utf-8', errors='replace')
    return open(p, 'r', encoding='utf-8', errors='replace')


def parse_spliceai_info(info_field):
    """Extract SpliceAI scores from VCF INFO column.

    SpliceAI format: SpliceAI=ALLELE|GENE|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL
    Multiple alt-allele predictions are semicolon-separated.
    Returns: (max_delta, DS_AG, DS_AL, DS_DG, DS_DL, DP_AG, DP_AL, DP_DG, DP_DL, gene)
    """
    for field in info_field.split(';'):
        if not field.startswith('SpliceAI='):
            continue
        # Take the first annotation (for multi-allelic sites, take highest max_delta)
        best = None
        best_max = -1.0
        for entry in field[9:].split(','):
            parts = entry.split('|')
            if len(parts) < 10:
                continue
            try:
                ds_ag, ds_al, ds_dg, ds_dl = float(parts[2]), float(parts[3]), float(parts[4]), float(parts[5])
            except ValueError:
                continue
            max_d = max(ds_ag, ds_al, ds_dg, ds_dl)
            if max_d > best_max:
                best_max = max_d
                best = (
                    f'{max_d:.4f}',
                    f'{ds_ag:.4f}', f'{ds_al:.4f}', f'{ds_dg:.4f}', f'{ds_dl:.4f}',
                    parts[6], parts[7], parts[8], parts[9],
                    parts[1],  # gene
                )
        return best
    return None


def vcf_to_annovar_coords(chrom, pos, ref, alt):
    """Convert VCF (1-based) to ANNOVAR coordinates.

    SNV:        start = end = POS
    Insertion:  ref="-", start = POS, end = POS
    Deletion:   alt="-", start = POS+1, end = POS+len(ref)-1
    """
    chrom = chrom.lstrip('chr')
    pos = int(pos)
    if len(ref) == 1 and len(alt) == 1:
        # SNV
        return chrom, pos, pos, ref, alt
    elif len(ref) == 1 and len(alt) > 1:
        # Insertion: keep VCF anchor base in ANNOVAR style
        return chrom, pos, pos, '-', alt[1:]
    elif len(ref) > 1 and len(alt) == 1:
        # Deletion
        return chrom, pos + 1, pos + len(ref) - 1, ref[1:], '-'
    else:
        # Block substitution
        return chrom, pos, pos + len(ref) - 1, ref, alt


def process_vcfs(input_paths, out_dir, genome='hg38', stem='spliceai13'):
    out_txt = Path(out_dir) / f'{genome}_{stem}.txt'
    out_idx = Path(out_dir) / f'{genome}_{stem}.txt.idx'
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f'Writing: {out_txt}')

    # Header line (VarNova reads col 6 as score, cols 7+ as extras)
    header = '#Chr\tStart\tEnd\tRef\tAlt\tSpliceAI_MaxDelta\tDS_AG\tDS_AL\tDS_DG\tDS_DL\tDP_AG\tDP_AL\tDP_DG\tDP_DL\tGene'

    count = 0
    skip = 0
    idx_entries = []

    with open(out_txt, 'w') as fout:
        fout.write(header + '\n')
        for vcf_path in input_paths:
            print(f'  reading: {vcf_path}')
            with open_vcf(vcf_path) as fin:
                for raw in fin:
                    if raw.startswith('#'):
                        continue
                    cols = raw.rstrip('\n').split('\t')
                    if len(cols) < 8:
                        continue
                    chrom, pos, _id, ref, alt = cols[0], cols[1], cols[2], cols[3], cols[4]
                    info = cols[7]
                    parsed = parse_spliceai_info(info)
                    if parsed is None:
                        skip += 1
                        continue
                    max_delta, ds_ag, ds_al, ds_dg, ds_dl, dp_ag, dp_al, dp_dg, dp_dl, gene = parsed
                    a_chrom, a_start, a_end, a_ref, a_alt = vcf_to_annovar_coords(chrom, pos, ref, alt)
                    line = f'{a_chrom}\t{a_start}\t{a_end}\t{a_ref}\t{a_alt}\t{max_delta}\t{ds_ag}\t{ds_al}\t{ds_dg}\t{ds_dl}\t{dp_ag}\t{dp_al}\t{dp_dg}\t{dp_dl}\t{gene}\n'
                    fout.write(line)
                    count += 1
                    if count % 1_000_000 == 0:
                        print(f'  {count:,} variants written...')

    print(f'Done: {count:,} variants written, {skip:,} skipped (no SpliceAI score)')
    print(f'\nBuilding index: {out_idx}')
    _build_idx(out_txt, out_idx)
    print(f'Index done. Load with:')
    print(f'  varnova table ... --filter-db {out_txt} --db-columns SpliceAI_MaxDelta,DS_AG,DS_AL,DS_DG,DS_DL,Gene')


def _build_idx(txt_path, idx_path):
    """Build ANNOVAR-compatible .idx: chromosome → byte offset of first line."""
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
    parser.add_argument('inputs', nargs='+', help='SpliceAI VCF file(s)')
    parser.add_argument('--out-dir', default='humandb', help='Output directory (default: humandb/)')
    parser.add_argument('--genome', default='hg38', help='Genome build label (default: hg38)')
    parser.add_argument('--stem', default='spliceai13', help='File stem (default: spliceai13)')
    args = parser.parse_args()

    process_vcfs(
        [Path(p) for p in args.inputs],
        Path(args.out_dir),
        genome=args.genome,
        stem=args.stem,
    )


if __name__ == '__main__':
    main()
