#!/usr/bin/env python3
"""
VarNova accuracy validation — concordance against ANNOVAR and VEP.

ANNOVAR comparison: direct positional join. VarNova's `varnova gene` output
and ANNOVAR's `table_annovar.pl` multianno output are both driven from the
same VCF in the same order with the same multi-allelic expansion rules, so
row N in one corresponds to row N in the other. No coordinate join needed.

VEP comparison: VEP does not expand multi-allelic records into separate rows
and reports consequences in Ensembl vocabulary inside the CSQ INFO field, so
this is a Chrom:Pos:Ref:Alt keyed join plus a consequence-term translation
table, and only the single most-severe CSQ block per variant is compared.

Usage:
    python3 compute_accuracy.py \
        --varnova results/varnova_gene.tsv \
        --annovar results/annovar_full.hg38_multianno.txt \
        --vep results/vep_full.vcf \
        --out-dir accuracy/

Exits non-zero if ANNOVAR concordance on Func.refGene/ExonicFunc.refGene
falls below the configured threshold (default 99%, per validation.txt).
"""
import argparse
import csv
import gzip
import sys
from collections import Counter, defaultdict

CONCORDANCE_THRESHOLD = 99.0

# Ensembl VEP consequence terms -> ANNOVAR ExonicFunc.refGene vocabulary.
# Only the terms relevant to coding-exon classification are mapped; anything
# else (UTR, intronic, regulatory, etc.) is compared at the Func.refGene
# (broad category) level instead, since VEP's broad-category vocabulary
# differs from ANNOVAR's by design and isn't a 1:1 mapping.
VEP_TO_EXONIC_FUNC = {
    "synonymous_variant": "synonymous SNV",
    "missense_variant": "nonsynonymous SNV",
    "stop_gained": "stopgain",
    "stop_lost": "stoploss",
    "start_lost": "startloss",
    "frameshift_variant": None,  # ambiguous ins/del without further parsing
    "inframe_insertion": "nonframeshift insertion",
    "inframe_deletion": "nonframeshift deletion",
}

VEP_SEVERITY_ORDER = [
    "stop_gained", "frameshift_variant", "stop_lost", "start_lost",
    "missense_variant", "inframe_insertion", "inframe_deletion",
    "splice_donor_variant", "splice_acceptor_variant",
    "synonymous_variant", "5_prime_UTR_variant", "3_prime_UTR_variant",
    "intron_variant", "upstream_gene_variant", "downstream_gene_variant",
    "intergenic_variant",
]


def open_maybe_gz(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")


def normalize_chrom(c):
    c = c[3:] if c.lower().startswith("chr") else c
    return "M" if c.upper() == "MT" else c


def load_tsv(path):
    """Load a Chr/Start/End/Ref/Alt + annotation TSV into a list of dicts."""
    rows = []
    with open_maybe_gz(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if "Chr" in row and row["Chr"]:
                row["Chr"] = normalize_chrom(row["Chr"])
            rows.append(row)
    return rows


def precision_recall_f1(y_true, y_pred, labels):
    """Macro-averaged precision/recall/F1 over the given label set."""
    tp = Counter()
    fp = Counter()
    fn = Counter()
    for t, p in zip(y_true, y_pred):
        if t == p:
            tp[t] += 1
        else:
            fp[p] += 1
            fn[t] += 1

    precisions, recalls, f1s = [], [], []
    for label in labels:
        tpc, fpc, fnc = tp[label], fp[label], fn[label]
        prec = tpc / (tpc + fpc) if (tpc + fpc) else 0.0
        rec = tpc / (tpc + fnc) if (tpc + fnc) else 0.0
        f1 = 2 * prec * rec / (prec + rec) if (prec + rec) else 0.0
        precisions.append(prec)
        recalls.append(rec)
        f1s.append(f1)
    n = len(labels) or 1
    return sum(precisions) / n, sum(recalls) / n, sum(f1s) / n


def compare_annovar(varnova_rows, annovar_rows, report):
    report.append("=" * 70)
    report.append("VarNova vs ANNOVAR — direct row-aligned comparison")
    report.append("=" * 70)

    n = min(len(varnova_rows), len(annovar_rows))
    if len(varnova_rows) != len(annovar_rows):
        report.append(
            f"WARNING: row count mismatch — VarNova={len(varnova_rows)} "
            f"ANNOVAR={len(annovar_rows)}. Comparing first {n} rows only; "
            f"this likely means the two runs used different inputs/expansion."
        )

    mismatches = defaultdict(list)
    columns = ["Func.refGene", "Gene.refGene", "ExonicFunc.refGene"]
    matches = {c: 0 for c in columns}

    exonic_true, exonic_pred = [], []

    for i in range(n):
        v, a = varnova_rows[i], annovar_rows[i]
        # sanity: confirm the rows actually describe the same variant
        same_locus = (
            v.get("Chr") == a.get("Chr")
            and v.get("Start") == a.get("Start")
            and v.get("Ref") == a.get("Ref")
            and v.get("Alt") == a.get("Alt")
        )
        if not same_locus:
            mismatches["LOCUS_MISALIGNED"].append(i)
            continue

        for c in columns:
            vv, av = v.get(c, "."), a.get(c, ".")
            if vv == av:
                matches[c] += 1
            elif len(mismatches[c]) < 50:
                mismatches[c].append(
                    f"  row {i}: {v.get('Chr')}:{v.get('Start')} "
                    f"{v.get('Ref')}>{v.get('Alt')}  varnova='{vv}' annovar='{av}'"
                )

        exonic_true.append(a.get("ExonicFunc.refGene", "."))
        exonic_pred.append(v.get("ExonicFunc.refGene", "."))

    report.append(f"Rows compared: {n}")
    if mismatches["LOCUS_MISALIGNED"]:
        report.append(
            f"LOCUS_MISALIGNED rows (skipped from column comparison): "
            f"{len(mismatches['LOCUS_MISALIGNED'])}"
        )

    headline_pct = {}
    for c in columns:
        pct = 100.0 * matches[c] / n if n else 0.0
        headline_pct[c] = pct
        report.append(f"{c}: {pct:.3f}% concordant ({matches[c]}/{n})")

    exonic_labels = sorted(set(exonic_true) | set(exonic_pred))
    prec, rec, f1 = precision_recall_f1(exonic_true, exonic_pred, exonic_labels)
    report.append(
        f"ExonicFunc.refGene — macro precision={prec:.4f} "
        f"recall={rec:.4f} f1={f1:.4f} (ANNOVAR = ground truth)"
    )

    report.append("")
    report.append("Sample disagreements (up to 50 per column):")
    for c in columns:
        if mismatches[c]:
            report.append(f"-- {c} --")
            report.extend(mismatches[c])

    return headline_pct


def parse_vep_csq_header(vcf_path):
    with open_maybe_gz(vcf_path) as f:
        for line in f:
            if line.startswith("##INFO=<ID=CSQ"):
                fmt = line.split("Format:")[-1].strip().rstrip('">')
                return fmt.split("|")
            if not line.startswith("#"):
                break
    return []


def most_severe_csq(csq_field, fields):
    """Pick the single most clinically severe CSQ block for a multi-transcript variant."""
    best = None
    best_rank = len(VEP_SEVERITY_ORDER)
    for block in csq_field.split(","):
        vals = block.split("|")
        rec = dict(zip(fields, vals))
        cons_terms = rec.get("Consequence", "").split("&")
        for term in cons_terms:
            if term in VEP_SEVERITY_ORDER:
                rank = VEP_SEVERITY_ORDER.index(term)
                if rank < best_rank:
                    best_rank = rank
                    best = rec
    return best


def compare_vep(varnova_rows, vep_path, report):
    report.append("")
    report.append("=" * 70)
    report.append("VarNova vs VEP — keyed comparison (most-severe consequence)")
    report.append("=" * 70)

    fields = parse_vep_csq_header(vep_path)
    if not fields:
        report.append("SKIPPED: could not parse CSQ format header from VEP VCF")
        return

    vep_by_key = {}
    with open_maybe_gz(vep_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 8:
                continue
            chrom, pos, _id, ref, alt = cols[0], cols[1], cols[2], cols[3], cols[4]
            chrom = normalize_chrom(chrom)
            info = cols[7]
            csq_field = None
            for kv in info.split(";"):
                if kv.startswith("CSQ="):
                    csq_field = kv[4:]
                    break
            if csq_field is None:
                continue
            rec = most_severe_csq(csq_field, fields)
            if rec is None:
                continue
            for alt_allele in alt.split(","):
                vep_by_key[(chrom, pos, ref, alt_allele)] = rec

    exonic_true, exonic_pred = [], []
    n_matched, n_unmapped, n_no_key = 0, 0, 0

    for v in varnova_rows:
        chrom = v.get("Chr", "")
        key = (chrom, v.get("Start"), v.get("Ref"), v.get("Alt"))
        rec = vep_by_key.get(key)
        if rec is None:
            n_no_key += 1
            continue
        cons_terms = rec.get("Consequence", "").split("&")
        mapped = None
        for term in cons_terms:
            if term in VEP_TO_EXONIC_FUNC:
                mapped = VEP_TO_EXONIC_FUNC[term]
                break
        if mapped is None:
            n_unmapped += 1
            continue
        n_matched += 1
        exonic_true.append(mapped)
        exonic_pred.append(v.get("ExonicFunc.refGene", "."))

    report.append(f"VarNova rows: {len(varnova_rows)}")
    report.append(f"  matched by Chr:Pos:Ref:Alt + mappable consequence: {n_matched}")
    report.append(f"  no VEP record at this exact locus (expected — VEP doesn't "
                   f"expand multi-allelics the same way): {n_no_key}")
    report.append(f"  VEP consequence term not in our coding-exon mapping table "
                   f"(expected for non-exonic/non-coding classes): {n_unmapped}")

    if n_matched:
        agree = sum(1 for t, p in zip(exonic_true, exonic_pred) if t == p)
        pct = 100.0 * agree / n_matched
        report.append(f"ExonicFunc concordance on matched coding variants: "
                       f"{pct:.3f}% ({agree}/{n_matched})")
        labels = sorted(set(exonic_true) | set(exonic_pred))
        prec, rec, f1 = precision_recall_f1(exonic_true, exonic_pred, labels)
        report.append(f"  macro precision={prec:.4f} recall={rec:.4f} f1={f1:.4f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--varnova", required=True)
    ap.add_argument("--annovar", required=True)
    ap.add_argument("--vep")
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--threshold", type=float, default=CONCORDANCE_THRESHOLD)
    args = ap.parse_args()

    report = []
    varnova_rows = load_tsv(args.varnova)
    annovar_rows = load_tsv(args.annovar)

    headline_pct = compare_annovar(varnova_rows, annovar_rows, report)

    if args.vep:
        compare_vep(varnova_rows, args.vep, report)

    text = "\n".join(report)
    print(text)

    out_path = f"{args.out_dir}/concordance_report.txt"
    with open(out_path, "w") as f:
        f.write(text + "\n")

    gate_cols = ["Func.refGene", "ExonicFunc.refGene"]
    failing = [c for c in gate_cols if headline_pct.get(c, 0.0) < args.threshold]
    if failing:
        print(f"\nFAIL: concordance below {args.threshold}% for: {', '.join(failing)}",
              file=sys.stderr)
        sys.exit(1)
    print(f"\nPASS: all gated columns >= {args.threshold}% concordance with ANNOVAR")


if __name__ == "__main__":
    main()
