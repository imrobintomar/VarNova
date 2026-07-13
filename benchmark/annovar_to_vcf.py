#!/usr/bin/env python3
"""
Convert ANNOVAR filter-DB .txt files to bgzip + tabix VCF for SnpSift / VEP --custom.

Streams records to a temp file, sorts via GNU sort (no in-memory accumulation),
then bgzip-compresses and tabix-indexes for random-access use.

Usage
-----
  python annovar_to_vcf.py gnomad  <hg38_gnomad411_exome.txt>  <out_dir>
  python annovar_to_vcf.py clinvar <hg38_clinvar_20260606.txt> <out_dir>
  python annovar_to_vcf.py dbnsfp  <hg38_dbnsfp47a.txt>        <out_dir>

Notes
-----
- gnomAD/dbNSFP use ANNOVAR's "-" notation for indels (no reference FASTA
  available). Indels are skipped; SNVs and MNVs convert exactly.
- ClinVar ANNOVAR txt carries the full VCF INFO string in column 10, so all
  variant types (including indels) convert correctly without a reference.
- GNU sort handles any chromosome naming including alt/patch contigs.
"""

import sys
import os
import gzip
import subprocess
import shutil
import tempfile
from pathlib import Path


# ── helpers ──────────────────────────────────────────────────────────────────

def open_file(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "rt")


def check_tools():
    for tool in ("bgzip", "tabix", "sort"):
        if not shutil.which(tool):
            sys.exit(f"ERROR: '{tool}' not found in PATH. Install htslib + coreutils.")


def finalise_vcf(tmp_unsorted, header_lines, out_gz):
    """Sort tmp file, bgzip, tabix. Removes tmp_unsorted when done."""
    tmp_sorted = tmp_unsorted + ".sorted"
    try:
        # Sort: chromosome order (version sort handles chr1/chr10 correctly),
        # then by POS numerically. GNU sort -V handles chr1 < chr2 < chr10.
        print(f"  sorting {os.path.getsize(tmp_unsorted)//1_000_000} MB temp file ...",
              flush=True)
        subprocess.run(
            ["sort", "-k1,1V", "-k2,2n", "-S", "4G", "--parallel=8",
             "-o", tmp_sorted, tmp_unsorted],
            check=True,
        )
        os.remove(tmp_unsorted)

        # Prepend VCF header + bgzip compress
        print(f"  bgzip compressing → {out_gz} ...", flush=True)
        with open(tmp_sorted, 'rb') as body, subprocess.Popen(
            ["bgzip", "-c"],
            stdin=subprocess.PIPE,
            stdout=open(out_gz, "wb"),
        ) as bgz:
            for h in header_lines:
                bgz.stdin.write((h + "\n").encode())
            bgz.stdin.write(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            shutil.copyfileobj(body, bgz.stdin)
        if bgz.returncode and bgz.returncode != 0:
            raise RuntimeError(f"bgzip failed: {bgz.returncode}")

        os.remove(tmp_sorted)

        # tabix index
        print("  tabix indexing ...", flush=True)
        subprocess.run(["tabix", "-p", "vcf", out_gz], check=True)
        print(f"  written: {out_gz}  ({os.path.getsize(out_gz)//1_000_000} MB)")

    except Exception:
        for f in [tmp_unsorted, tmp_sorted, out_gz, out_gz + ".tbi"]:
            if os.path.exists(f):
                os.remove(f)
        raise


# ── gnomAD converter ─────────────────────────────────────────────────────────

def convert_gnomad(src, out_dir):
    """
    hg38_gnomad411_exome.txt → gnomad411_exome.vcf.gz
    INFO: AF=<gnomad411_exome_AF>  AF_grpmax=<col10>
    Skips ANNOVAR indels (Ref=='-' or Alt=='-') — needs reference FASTA.
    Streams line-by-line (file is ~18 GB; no in-memory accumulation).
    """
    out_gz = str(Path(out_dir) / "gnomad411_exome.vcf.gz")
    headers = [
        "##fileformat=VCFv4.2",
        "##source=hg38_gnomad411_exome.txt (ANNOVAR→VCF)",
        '##INFO=<ID=AF,Number=A,Type=Float,Description="gnomAD v4.1.1 exome allele frequency">',
        '##INFO=<ID=AF_grpmax,Number=A,Type=Float,Description="gnomAD v4.1.1 exome max group AF">',
    ]

    tmp = out_gz + ".tmp.unsorted"
    skipped_indel = 0
    skipped_missing = 0
    written = 0

    with open_file(src) as fh, open(tmp, "w") as out:
        fh.readline()  # header
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            chrom, start, ref, alt, af = parts[0], parts[1], parts[3], parts[4], parts[5]

            if ref == "-" or alt == "-":
                skipped_indel += 1
                continue
            if af in (".", "", "NA"):
                skipped_missing += 1
                continue

            info = f"AF={af}"
            if len(parts) > 9 and parts[9] not in (".", "", "NA"):
                info += f";AF_grpmax={parts[9]}"

            out.write(f"{chrom}\t{start}\t.\t{ref}\t{alt}\t.\t.\t{info}\n")
            written += 1

    print(f"  gnomAD: {written:,} SNV/MNV records written, "
          f"{skipped_indel:,} indels skipped (need ref FASTA), "
          f"{skipped_missing:,} missing AF skipped")
    finalise_vcf(tmp, headers, out_gz)


# ── ClinVar converter ─────────────────────────────────────────────────────────

def convert_clinvar(src, out_dir):
    """
    hg38_clinvar_20260606.txt → clinvar_20260606.vcf.gz
    Column 10 (0-based 9) already holds the raw VCF INFO string.
    All variant types convert correctly — no indel skipping.
    """
    out_gz = str(Path(out_dir) / "clinvar_20260606.vcf.gz")
    headers = [
        "##fileformat=VCFv4.2",
        "##source=hg38_clinvar_20260606.txt (ANNOVAR→VCF)",
        '##INFO=<ID=ALLELEID,Number=1,Type=Integer,Description="ClinVar Allele ID">',
        '##INFO=<ID=CLNSIG,Number=.,Type=String,Description="Clinical significance">',
        '##INFO=<ID=CLNDN,Number=.,Type=String,Description="Disease name">',
        '##INFO=<ID=CLNREVSTAT,Number=.,Type=String,Description="Review status">',
        '##INFO=<ID=CLNHGVS,Number=.,Type=String,Description="HGVS expression">',
    ]

    tmp = out_gz + ".tmp.unsorted"
    written = 0
    skipped = 0

    with open_file(src) as fh, open(tmp, "w") as out:
        fh.readline()  # header
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            chrom, start, ref, alt = parts[0], parts[1], parts[3], parts[4]
            if not ref or not alt:
                skipped += 1
                continue
            info = parts[9].strip() if len(parts) > 9 and parts[9].strip() else "."
            out.write(f"{chrom}\t{start}\t.\t{ref}\t{alt}\t.\t.\t{info}\n")
            written += 1

    print(f"  ClinVar: {written:,} records written, {skipped} skipped")
    finalise_vcf(tmp, headers, out_gz)


# ── dbNSFP converter ──────────────────────────────────────────────────────────

def convert_dbnsfp(src, out_dir):
    """
    hg38_dbnsfp47a.txt → dbnsfp47a.vcf.gz
    Extracts SIFT_score (col 6), Polyphen2_HDIV_score (col 12),
    REVEL_score (col 49), CADD_phred (col 97) [1-based col numbers].
    Skips indels (Ref=='-' or Alt=='-'). Streams line-by-line (~82 GB).
    """
    COL_SIFT  = 5   # 0-based
    COL_PP2   = 11
    COL_REVEL = 48
    COL_CADD  = 96
    MAX_COL   = max(COL_SIFT, COL_PP2, COL_REVEL, COL_CADD)

    out_gz = str(Path(out_dir) / "dbnsfp47a.vcf.gz")
    headers = [
        "##fileformat=VCFv4.2",
        "##source=hg38_dbnsfp47a.txt (ANNOVAR→VCF)",
        '##INFO=<ID=SIFT_score,Number=.,Type=Float,Description="SIFT score">',
        '##INFO=<ID=PP2_HDIV,Number=.,Type=Float,Description="PolyPhen2 HDIV score">',
        '##INFO=<ID=REVEL,Number=.,Type=Float,Description="REVEL score">',
        '##INFO=<ID=CADD_phred,Number=.,Type=Float,Description="CADD Phred score">',
    ]

    tmp = out_gz + ".tmp.unsorted"
    skipped_indel = 0
    skipped_missing = 0
    written = 0

    def val(parts, col):
        v = parts[col].strip() if len(parts) > col else ""
        return None if v in (".", "", "NA") else v

    with open_file(src) as fh, open(tmp, "w") as out:
        fh.readline()  # header
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= MAX_COL:
                continue
            chrom, start, ref, alt = parts[0], parts[1], parts[3], parts[4]
            if not chrom.startswith("chr"):
                chrom = "chr" + chrom

            if ref == "-" or alt == "-":
                skipped_indel += 1
                continue

            sift  = val(parts, COL_SIFT)
            pp2   = val(parts, COL_PP2)
            revel = val(parts, COL_REVEL)
            cadd  = val(parts, COL_CADD)

            if not any([sift, pp2, revel, cadd]):
                skipped_missing += 1
                continue

            info_parts = []
            if sift:  info_parts.append(f"SIFT_score={sift}")
            if pp2:   info_parts.append(f"PP2_HDIV={pp2}")
            if revel: info_parts.append(f"REVEL={revel}")
            if cadd:  info_parts.append(f"CADD_phred={cadd}")

            out.write(f"{chrom}\t{start}\t.\t{ref}\t{alt}\t.\t.\t{';'.join(info_parts)}\n")
            written += 1

            if written % 5_000_000 == 0:
                print(f"  ... {written:,} records streamed", flush=True)

    print(f"  dbNSFP: {written:,} records written, "
          f"{skipped_indel:,} indels skipped, "
          f"{skipped_missing:,} all-missing skipped")
    finalise_vcf(tmp, headers, out_gz)


# ── entry point ───────────────────────────────────────────────────────────────

MODES = {"gnomad": convert_gnomad, "clinvar": convert_clinvar, "dbnsfp": convert_dbnsfp}

if __name__ == "__main__":
    if len(sys.argv) != 4 or sys.argv[1] not in MODES:
        print(__doc__)
        sys.exit(1)

    mode, src, out_dir = sys.argv[1], sys.argv[2], sys.argv[3]
    check_tools()
    os.makedirs(out_dir, exist_ok=True)

    print(f"Converting [{mode}]  {src}  →  {out_dir}/")
    MODES[mode](src, out_dir)
    print("Done.")
