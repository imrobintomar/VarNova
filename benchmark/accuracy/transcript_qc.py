#!/usr/bin/env python3
"""
Section 5 — Transcript QC validation.

Reports CDS-integrity statistics across every coding transcript in a refGene
database + its mRNA FASTA: how many have a valid ORF (ATG start, in-frame
length, single stop codon exactly at the end) vs. how many are malformed in
some way. This is the same validation VarNova's cds_is_valid() (Rust,
varnova-anno/src/exonic.rs) performs at runtime to decide whether to trust a
transcript's reading frame or defer to "unknown" — this script reports it in
aggregate for the manuscript, and additionally flags premature/internal stop
codons, which the runtime check doesn't currently look for.

Only primary-assembly contigs (chr1-22, X, Y, M) are counted — alt
haplotype/fix/random contigs are excluded, matching refgene.rs's loader.

Usage:
    python3 transcript_qc.py \
        --refgene humandb/hg38_refGene.txt \
        --mrna humandb/hg38_refGeneMrna.fa \
        --out-dir accuracy/
"""
import argparse
from collections import Counter

STOP_CODONS = {"TAA", "TAG", "TGA"}


def is_primary_chrom(chrom):
    c = chrom[3:] if chrom.startswith("chr") else chrom
    if c in ("X", "Y", "M", "MT"):
        return True
    return c.isdigit() and 1 <= int(c) <= 22


def load_refgene(path):
    """Returns dict: bare transcript name -> (strand, exon_starts, exon_ends, cds_start, cds_end, gene)."""
    transcripts = {}
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 16:
                name, chrom, strand = fields[1], fields[2], fields[3]
                cds_start_raw, cds_end = int(fields[6]), int(fields[7])
                exon_starts = [int(x) for x in fields[9].split(",") if x]
                exon_ends = [int(x) for x in fields[10].split(",") if x]
                gene = fields[12]
            elif len(fields) >= 11:
                name, chrom, strand = fields[0], fields[1], fields[2]
                cds_start_raw, cds_end = int(fields[5]), int(fields[6])
                exon_starts = [int(x) for x in fields[8].split(",") if x]
                exon_ends = [int(x) for x in fields[9].split(",") if x]
                gene = fields[0]
            else:
                continue
            if not is_primary_chrom(chrom):
                continue
            cds_start = cds_start_raw + 1  # 0-based -> 1-based, matches refgene.rs
            exon_starts = [s + 1 for s in exon_starts]  # 0-based -> 1-based
            if cds_start == cds_end + 1:
                continue  # non-coding transcript
            transcripts[name] = (strand, list(zip(exon_starts, exon_ends)), cds_start, cds_end, gene)
    return transcripts


def load_mrna(path):
    """Returns dict: bare transcript name -> sequence (primary-contig entries only, first one wins)."""
    sequences = {}
    cur_name, cur_seq, cur_primary = None, [], True
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if cur_name and cur_seq and (cur_primary or cur_name not in sequences):
                    sequences[cur_name] = "".join(cur_seq).upper()
                cur_name = line[1:].split()[0]
                at_idx = line.find(" at chr")
                cur_primary = True
                if at_idx != -1:
                    rest = line[at_idx + 4:]
                    colon = rest.find(":")
                    if colon != -1:
                        cur_primary = is_primary_chrom(rest[:colon])
                cur_seq = []
            else:
                cur_seq.append(line)
        if cur_name and cur_seq and (cur_primary or cur_name not in sequences):
            sequences[cur_name] = "".join(cur_seq).upper()
    return sequences


def genomic_to_mrna_plus(pos, exons):
    offset = 0
    for s, e in exons:
        if s <= pos <= e:
            return offset + (pos - s) + 1
        offset += e - s + 1
    return None


def genomic_to_mrna_minus(pos, exons):
    offset = 0
    for s, e in reversed(exons):
        if s <= pos <= e:
            return offset + (e - pos) + 1
        offset += e - s + 1
    return None


def classify_cds(strand, exons, cds_start, cds_end, mrna):
    if strand == "+":
        cds_s = genomic_to_mrna_plus(cds_start, exons)
        cds_e = genomic_to_mrna_plus(cds_end, exons)
    else:
        cds_s = genomic_to_mrna_minus(cds_end, exons)
        cds_e = genomic_to_mrna_minus(cds_start, exons)
    if cds_s is None or cds_e is None or cds_s > cds_e or cds_e > len(mrna):
        return "coord_error"
    cds = mrna[cds_s - 1:cds_e]
    if len(cds) < 6:
        return "too_short"
    if len(cds) % 3 != 0:
        return "invalid_length"
    codons = [cds[i:i + 3] for i in range(0, len(cds), 3)]
    has_start = codons[0] == "ATG"
    has_stop = codons[-1] in STOP_CODONS
    internal_stop = any(c in STOP_CODONS for c in codons[:-1])
    if internal_stop:
        return "internal_stop"
    if not has_start and not has_stop:
        return "missing_start_and_stop"
    if not has_start:
        return "missing_start"
    if not has_stop:
        return "missing_stop"
    return "valid"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--refgene", required=True)
    ap.add_argument("--mrna", required=True)
    ap.add_argument("--out-dir", default=".")
    args = ap.parse_args()

    transcripts = load_refgene(args.refgene)
    mrna_db = load_mrna(args.mrna)

    counts = Counter()
    examples = {}
    no_mrna = 0

    for name, (strand, exons, cds_start, cds_end, gene) in transcripts.items():
        mrna = mrna_db.get(name)
        if mrna is None:
            no_mrna += 1
            continue
        status = classify_cds(strand, exons, cds_start, cds_end, mrna)
        counts[status] += 1
        if status != "valid" and len(examples.setdefault(status, [])) < 10:
            examples[status].append(f"{name} ({gene})")

    total = sum(counts.values())
    report = []
    report.append("=" * 60)
    report.append("Section 5 — Transcript QC Validation (CDS integrity)")
    report.append("=" * 60)
    report.append(f"Coding transcripts on primary contigs: {total} (+ {no_mrna} with no mRNA FASTA entry)")
    report.append("")
    report.append(f"{'Status':<22}{'Count':>10}{'%':>10}")
    report.append("-" * 42)
    for status in ["valid", "missing_stop", "missing_start", "missing_start_and_stop",
                   "internal_stop", "invalid_length", "too_short", "coord_error"]:
        c = counts.get(status, 0)
        pct = 100.0 * c / total if total else 0.0
        report.append(f"{status:<22}{c:>10}{pct:>9.2f}%")
    report.append("")
    for status, exs in examples.items():
        report.append(f"-- {status} examples --")
        report.extend(f"  {e}" for e in exs)
        report.append("")

    text = "\n".join(report)
    print(text)
    with open(f"{args.out_dir}/transcript_qc_report.txt", "w") as f:
        f.write(text + "\n")


if __name__ == "__main__":
    main()
