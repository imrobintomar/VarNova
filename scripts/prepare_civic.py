#!/usr/bin/env python3
"""
Convert CIViC variant evidence to VarNova filter-db format.

CIViC (Clinical Interpretation of Variants in Cancer) provides curated
evidence for somatic variant clinical significance.

Download:
  wget https://civicdb.org/downloads/nightly/nightly-ClinicalEvidenceSummaries.tsv

OUTPUT: hg38_civic.txt  (ANNOVAR-style filter-db)

Column schema:
  Chr  Start  End  Ref  Alt  evidence_level  evidence_type  clinical_significance  drugs  disease

  col 0 = evidence_level (integer: 1=A, 2=B, 3=C, 4=D, 5=E; 1 is strongest)
           → auto-detected by varnova for VICC Tier I/II upgrade
  col 1 = evidence_type (Predictive / Diagnostic / Prognostic / Predisposing / Oncogenic)
  col 2 = clinical_significance (Sensitivity/Response, Resistance, Pathogenic, etc.)
  col 3 = drugs (semicolon-separated, "." if none)
  col 4 = disease

Evidence level mapping (A strongest → E weakest):
  A → 1  (validated, published clinical evidence)
  B → 2  (clinical evidence from case reports / small cohorts)
  C → 3  (inferential evidence from case studies)
  D → 4  (preclinical evidence)
  E → 5  (editorial, expert opinion)

When multiple evidence entries exist for the same variant, the best
(lowest level number) is kept.

Usage:
  python3 prepare_civic.py nightly-ClinicalEvidenceSummaries.tsv --out-dir humandb/
"""

import argparse
import csv
import sys
from pathlib import Path


LEVEL_MAP = {'A': 1, 'B': 2, 'C': 3, 'D': 4, 'E': 5}

CHROM_SET = {str(i) for i in range(1, 23)} | {'X', 'Y', 'MT', 'M'}


def norm_chrom(chrom):
    if not chrom.startswith('chr'):
        return f'chr{chrom}'
    return chrom


def find_col(header, *candidates):
    for c in candidates:
        for i, h in enumerate(header):
            if h.strip().lower() == c.lower():
                return i
    return None


def process(input_path, out_dir, genome='GRCh38'):
    out_path = Path(out_dir) / 'hg38_civic.txt'
    Path(out_dir).mkdir(parents=True, exist_ok=True)

    print(f'Reading: {input_path}')
    print(f'Writing: {out_path}')

    # Collect best (lowest level) evidence per unique (chr, pos, ref, alt) key
    best: dict = {}

    count = 0
    skip = 0

    with open(input_path, 'r', encoding='utf-8', errors='replace', newline='') as fin:
        reader = csv.reader(fin, delimiter='\t')
        header = next(reader)

        chrom_col  = find_col(header, 'chromosome', 'chr', 'chrom')
        start_col  = find_col(header, 'start', 'position', 'pos')
        stop_col   = find_col(header, 'stop', 'end')
        ref_col    = find_col(header, 'reference_bases', 'ref', 'reference')
        alt_col    = find_col(header, 'variant_bases', 'alt', 'alternate')
        level_col  = find_col(header, 'evidence_level', 'level')
        type_col   = find_col(header, 'evidence_type', 'type')
        sig_col    = find_col(header, 'clinical_significance', 'significance')
        drug_col   = find_col(header, 'drugs', 'drug_names', 'drugs_name')
        disease_col= find_col(header, 'disease', 'disease_name')
        build_col  = find_col(header, 'reference_build', 'genome_build', 'build')

        if chrom_col is None or start_col is None:
            sys.exit(f'ERROR: cannot find chromosome/position columns. Available: {header[:10]}')

        for row in reader:
            if not row:
                continue

            # Filter by genome build
            if build_col is not None and build_col < len(row):
                build = row[build_col].strip()
                if build and build not in (genome, 'GRCh38', 'hg38', '38', 'GRCH38'):
                    skip += 1
                    continue

            chrom_raw = row[chrom_col].strip() if chrom_col < len(row) else ''
            pos_raw   = row[start_col].strip() if start_col < len(row) else ''
            ref       = row[ref_col].strip().upper() if ref_col is not None and ref_col < len(row) else '.'
            alt       = row[alt_col].strip().upper() if alt_col is not None and alt_col < len(row) else '.'

            if not chrom_raw or not pos_raw or not pos_raw.isdigit():
                skip += 1
                continue
            if ref in ('.', 'N', '') or alt in ('.', 'N', ''):
                skip += 1
                continue

            # Normalize chromosome
            chrom_bare = chrom_raw.replace('chr', '')
            if chrom_bare not in CHROM_SET:
                skip += 1
                continue
            chrom = norm_chrom(chrom_bare)

            # Evidence level
            level_raw = row[level_col].strip().upper() if level_col is not None and level_col < len(row) else ''
            level = LEVEL_MAP.get(level_raw, 5)

            etype = row[type_col].strip()   if type_col  is not None and type_col  < len(row) else '.'
            sig   = row[sig_col].strip()    if sig_col   is not None and sig_col   < len(row) else '.'
            drug  = row[drug_col].strip()   if drug_col  is not None and drug_col  < len(row) else '.'
            dis   = row[disease_col].strip() if disease_col is not None and disease_col < len(row) else '.'

            # Sanitize tab characters in free-text fields
            drug = drug.replace('\t', ';')
            dis  = dis.replace('\t', ' ')
            sig  = sig.replace('\t', ' ')

            end = row[stop_col].strip() if stop_col is not None and stop_col < len(row) else pos_raw

            key = (chrom, pos_raw, ref, alt)
            existing = best.get(key)
            if existing is None or level < existing[0]:
                best[key] = (level, etype, sig, drug, dis, end)

            count += 1

    # Write deduplicated output, sorted by chromosome and position
    def sort_key(k):
        chrom, pos, _, _ = k
        c = chrom.replace('chr', '')
        order = int(c) if c.isdigit() else 100
        return (order, int(pos))

    written = 0
    with open(out_path, 'w') as fout:
        fout.write('#Chr\tStart\tEnd\tRef\tAlt\tevidence_level\tevidence_type\tclinical_significance\tdrugs\tdisease\n')
        for key in sorted(best.keys(), key=sort_key):
            chrom, pos, ref, alt = key
            level, etype, sig, drug, dis, end = best[key]
            fout.write(f'{chrom}\t{pos}\t{end}\t{ref}\t{alt}\t{level}\t{etype}\t{sig}\t{drug}\t{dis}\n')
            written += 1

    print(f'Done: {count:,} evidence entries read → {written:,} unique variants written, {skip:,} skipped')
    print(f'\nLoad with:')
    print(f'  varnova table ... --filter-db {out_path}')
    print(f'\nNote: col 0 (evidence_level) is auto-detected by varnova for VICC tier I/II upgrade')
    print(f'(auto-detected by "civic" in the filename).')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('input', help='CIViC ClinicalEvidenceSummaries.tsv')
    p.add_argument('--out-dir', default='humandb')
    p.add_argument('--genome', default='GRCh38', help='Genome build filter (default: GRCh38)')
    args = p.parse_args()
    process(Path(args.input), args.out_dir, args.genome)


if __name__ == '__main__':
    main()
