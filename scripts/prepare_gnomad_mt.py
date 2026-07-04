#!/usr/bin/env python3
"""
Convert gnomAD mitochondrial VCF to VarNova MtDb format.

INPUT:  gnomad.genomes.v3.1.sites.chrM.vcf.bgz  (gnomAD v3.1 MT sites)

OUTPUT: gnomad_mt_v31.txt  (VarNova MtDb TSV)

Column schema:
  #Pos  Ref  Alt  AF  max_HL  AF_hom  AF_het  AN  AC_hom  AC_het

Key INFO fields extracted:
  AF        = AF_hom + AF_het (combined allele frequency; computed, not a native VCF field)
  max_hl    = max heteroplasmy level observed
  AF_hom    = AF among homoplasmic carriers
  AF_het    = AF among heteroplasmic carriers
  AN        = allele number (coverage denominator)
  AC_hom    = homoplasmic allele count
  AC_het    = heteroplasmic allele count

Note on gnomAD-MT v3.1 INFO fields:
  The VCF does NOT have a plain AF= field.  Combined AF is computed as AF_hom + AF_het.
  Sites with no homoplasmic or heteroplasmic carriers (AF_hom=AF_het=0) are excluded.

Download:
  wget https://storage.googleapis.com/gcp-public-data--gnomad/release/3.1/vcf/genomes/gnomad.genomes.v3.1.sites.chrM.vcf.bgz

Usage:
  python3 prepare_gnomad_mt.py gnomad.genomes.v3.1.sites.chrM.vcf.bgz --out-dir humandb/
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


def get_info(info, key):
    m = re.search(rf'(?:^|;){re.escape(key)}=([^;]+)', info)
    return m.group(1) if m else '.'


def process(input_path, out_dir, genome='hg38', version='31'):
    out_path = Path(out_dir) / f'gnomad_mt_v{version}.txt'
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f'Reading: {input_path}')
    print(f'Writing: {out_path}')

    count = 0
    skip = 0

    with open_vcf(input_path) as fin, open(out_path, 'w') as fout:
        fout.write('#Pos\tRef\tAlt\tAF\tmax_HL\tAF_hom\tAF_het\tAN\tAC_hom\tAC_het\n')
        for raw in fin:
            if raw.startswith('#'):
                continue
            cols = raw.rstrip('\n').split('\t')
            if len(cols) < 8:
                continue
            chrom, pos, _id, ref, alt, _qual, filt, info = \
                cols[0], cols[1], cols[2], cols[3], cols[4], cols[5], cols[6], cols[7]

            # Skip filtered sites
            if filt not in ('.', 'PASS', ''):
                skip += 1
                continue

            # Only SNVs for MT
            if len(ref) != 1 or len(alt) != 1:
                skip += 1
                continue

            max_hl  = get_info(info, 'max_hl')
            af_hom  = get_info(info, 'AF_hom')
            af_het  = get_info(info, 'AF_het')
            an      = get_info(info, 'AN')
            ac_hom  = get_info(info, 'AC_hom')
            ac_het  = get_info(info, 'AC_het')

            # gnomAD-MT has no plain AF= field; compute combined AF from AF_hom + AF_het
            try:
                hom_f = float(af_hom) if af_hom != '.' else 0.0
                het_f = float(af_het) if af_het != '.' else 0.0
                combined = hom_f + het_f
            except ValueError:
                skip += 1
                continue

            # Skip variants with no observed carriers
            if combined == 0.0:
                skip += 1
                continue

            af = f'{combined:.6g}'

            fout.write(f'{pos}\t{ref}\t{alt}\t{af}\t{max_hl}\t{af_hom}\t{af_het}\t{an}\t{ac_hom}\t{ac_het}\n')
            count += 1

    print(f'Done: {count:,} MT variants written, {skip:,} skipped')
    print(f'\nLoad with:')
    print(f'  varnova table ... --split-output --gnomad-mt-db {out_path}')
    print(f'\nNote: --db-columns for MtDb lookup uses AF (col 0) and max_HL (col 1) by default.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('input', help='gnomAD-MT VCF (.bgz)')
    p.add_argument('--out-dir', default='humandb')
    p.add_argument('--genome', default='hg38')
    p.add_argument('--version', default='31', help='gnomAD version (default: 31 for v3.1)')
    args = p.parse_args()
    process(Path(args.input), Path(args.out_dir), args.genome, args.version)


if __name__ == '__main__':
    main()
