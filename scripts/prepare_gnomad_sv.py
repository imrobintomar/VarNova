#!/usr/bin/env python3
"""
Convert gnomAD-SV VCF to VarNova SV database TSV format.

Supports gnomAD-SV v2.1 (GRCh37 / lifted-over GRCh38) and v4.1 (GRCh38).

INPUT:  gnomad.v4.1.sv.sites.vcf.bgz  (or per-chromosome files)
        gnomad_sv.sites.2.1.vcf.gz    (v2.1)

OUTPUT: hg38_gnomad_sv41.txt  +  hg38_gnomad_sv41.txt.idx

Column schema (VarNova SvDb format):
  #Chr  Start  End  SvType  AF  ID  AF_popmax

Downloads:
  # v4.1 (per-chromosome, combine all):
  for chr in {1..22} X Y; do
    wget https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/genome_sv/gnomad.v4.1.sv.chr${chr}.sites.vcf.bgz
  done
  # OR single merged file (if available):
  wget https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/genome_sv/gnomad.v4.1.sv.sites.vcf.bgz

Usage:
  # Single file
  python3 prepare_gnomad_sv.py gnomad.v4.1.sv.sites.vcf.bgz --out-dir humandb/
  # Multiple chromosome files
  python3 prepare_gnomad_sv.py gnomad.v4.1.sv.chr*.sites.vcf.bgz --out-dir humandb/
"""

import argparse
import gzip
import re
import sys
from pathlib import Path


def open_vcf(path):
    p = str(path)
    if p.endswith('.gz') or p.endswith('.bgz'):
        return gzip.open(p, 'rt', encoding='utf-8', errors='replace')
    return open(p, 'r', encoding='utf-8', errors='replace')


def parse_info(info, key):
    """Extract a single value from the VCF INFO field."""
    m = re.search(rf'(?:^|;){re.escape(key)}=([^;]+)', info)
    return m.group(1) if m else '.'


def vcf_record_to_sv(chrom, pos, vcf_id, info):
    """
    Convert a gnomAD-SV VCF record to (chrom, start, end, sv_type, af, id, af_popmax).
    Returns None if the record should be skipped.
    """
    chrom = chrom.lstrip('chr')
    pos = int(pos)

    sv_type = parse_info(info, 'SVTYPE')
    if sv_type in ('.', ''):
        return None

    # END coordinate
    end_str = parse_info(info, 'END')
    if end_str == '.':
        # For INS/BND, END ≈ POS; fall back to SVLEN if available
        svlen = parse_info(info, 'SVLEN')
        try:
            end = pos + abs(int(svlen.split(',')[0])) if svlen != '.' else pos
        except ValueError:
            end = pos
    else:
        try:
            end = int(end_str)
        except ValueError:
            end = pos

    # Allele frequency — prefer AF, fall back to AF_ALL, then compute from AC/AN
    af = parse_info(info, 'AF')
    if af in ('.', ''):
        af = parse_info(info, 'AF_ALL')
    if af in ('.', ''):
        ac = parse_info(info, 'AC')
        an = parse_info(info, 'AN')
        try:
            af = f'{int(ac) / int(an):.6f}' if int(an) > 0 else '.'
        except (ValueError, ZeroDivisionError):
            af = '.'

    # Population-max AF
    af_popmax = parse_info(info, 'AF_popmax')
    if af_popmax in ('.', ''):
        af_popmax = parse_info(info, 'POPMAX_AF')

    # Use VCF ID if present and starts with "gnomAD"; otherwise use a positional ID
    sv_id = vcf_id if vcf_id not in ('.', '') else f'gnomAD_{sv_type}_{chrom}_{pos}'

    return chrom, pos, end, sv_type, af, sv_id, af_popmax


def process(input_paths, out_dir, genome='hg38', version='41'):
    out_txt = Path(out_dir) / f'{genome}_gnomad_sv{version}.txt'
    out_idx = Path(out_dir) / f'{genome}_gnomad_sv{version}.txt.idx'
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f'Writing: {out_txt}')
    count = 0
    skip = 0

    with open(out_txt, 'w') as fout:
        fout.write('#Chr\tStart\tEnd\tSvType\tAF\tID\tAF_popmax\n')
        for vcf_path in input_paths:
            print(f'  reading: {vcf_path}')
            with open_vcf(vcf_path) as fin:
                for raw in fin:
                    if raw.startswith('#'):
                        continue
                    cols = raw.rstrip('\n').split('\t')
                    if len(cols) < 8:
                        continue
                    chrom, pos, vcf_id, _ref, _alt, _qual, _filt, info = \
                        cols[0], cols[1], cols[2], cols[3], cols[4], cols[5], cols[6], cols[7]

                    rec = vcf_record_to_sv(chrom, pos, vcf_id, info)
                    if rec is None:
                        skip += 1
                        continue
                    fout.write('\t'.join(str(v) for v in rec) + '\n')
                    count += 1
                    if count % 100_000 == 0:
                        print(f'  {count:,} SVs written...')

    print(f'Done: {count:,} SVs written, {skip:,} skipped')
    _build_idx(out_txt, out_idx)
    print(f'Index: {out_idx}')
    print(f'\nLoad with:')
    print(f'  varnova table ... --split-output --gnomad-sv-db {out_txt}')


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
    p.add_argument('inputs', nargs='+', help='gnomAD-SV VCF file(s)')
    p.add_argument('--out-dir', default='humandb')
    p.add_argument('--genome', default='hg38')
    p.add_argument('--version', default='41', help='e.g. 41 for v4.1, 21 for v2.1')
    args = p.parse_args()
    process([Path(x) for x in args.inputs], Path(args.out_dir), args.genome, args.version)


if __name__ == '__main__':
    main()
