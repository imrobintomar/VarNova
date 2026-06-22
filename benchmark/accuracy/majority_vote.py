#!/usr/bin/env python3
"""
3-tool majority-vote disagreement triage: VarNova vs ANNOVAR vs VEP.

Rationale: a 2-tool concordance check (VarNova vs ANNOVAR) can't tell you
whether a disagreement is a VarNova bug or an ANNOVAR quirk/database
artifact. Bringing in a third, independently-implemented tool (VEP) lets us
ask: when two tools agree and one doesn't, the outlier is probably wrong.
This doesn't prove correctness, but it's strong triage signal for a
manuscript's "is VarNova correct?" question — and concretely separates
"VarNova bug" from "ANNOVAR/VEP quirk" instead of treating all 2-tool
ANNOVAR-only disagreements as if they were VarNova's fault.

Joins all three on Chr:Pos:Ref:Alt (VEP doesn't expand multi-allelics the
same way VarNova/ANNOVAR do, so only the subset with an exact VEP record at
that exact locus is eligible for 3-way voting — this is reported explicitly).

Usage:
    python3 majority_vote.py \
        --varnova results/varnova_gene.tsv \
        --annovar results/annovar_full.hg38_multianno.txt \
        --vep results/vep_full.vcf \
        --out-dir accuracy/
"""
import argparse
import csv
import gzip
from collections import Counter, defaultdict

# Ensembl VEP consequence terms -> ANNOVAR ExonicFunc.refGene vocabulary,
# for the coding-exon subset. (Same mapping as compute_accuracy.py.)
VEP_TO_EXONIC_FUNC = {
    "synonymous_variant": "synonymous SNV",
    "missense_variant": "nonsynonymous SNV",
    "stop_gained": "stopgain",
    "stop_lost": "stoploss",
    "start_lost": "startloss",
    "inframe_insertion": "nonframeshift insertion",
    "inframe_deletion": "nonframeshift deletion",
}

# Ensembl VEP consequence terms -> ANNOVAR Func.refGene broad category.
VEP_TO_FUNC_CATEGORY = {
    "synonymous_variant": "exonic", "missense_variant": "exonic",
    "stop_gained": "exonic", "stop_lost": "exonic", "start_lost": "exonic",
    "frameshift_variant": "exonic", "inframe_insertion": "exonic",
    "inframe_deletion": "exonic", "protein_altering_variant": "exonic",
    "splice_donor_variant": "splicing", "splice_acceptor_variant": "splicing",
    "splice_region_variant": "splicing",
    "5_prime_UTR_variant": "UTR5", "3_prime_UTR_variant": "UTR3",
    "intron_variant": "intronic",
    "non_coding_transcript_exon_variant": "ncRNA_exonic",
    "non_coding_transcript_variant": "ncRNA_exonic",
    "upstream_gene_variant": "upstream", "downstream_gene_variant": "downstream",
    "intergenic_variant": "intergenic", "TF_binding_site_variant": "intergenic",
    "regulatory_region_variant": "intergenic",
}

VEP_SEVERITY_ORDER = [
    "stop_gained", "frameshift_variant", "stop_lost", "start_lost",
    "missense_variant", "inframe_insertion", "inframe_deletion",
    "protein_altering_variant",
    "splice_donor_variant", "splice_acceptor_variant", "splice_region_variant",
    "synonymous_variant", "non_coding_transcript_exon_variant",
    "5_prime_UTR_variant", "3_prime_UTR_variant", "intron_variant",
    "non_coding_transcript_variant",
    "upstream_gene_variant", "downstream_gene_variant",
    "TF_binding_site_variant", "regulatory_region_variant",
    "intergenic_variant",
]


def open_maybe_gz(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")


def normalize_chrom(c):
    c = c[3:] if c.lower().startswith("chr") else c
    return "M" if c.upper() == "MT" else c


def load_tsv(path):
    rows = []
    with open_maybe_gz(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if "Chr" in row and row["Chr"]:
                row["Chr"] = normalize_chrom(row["Chr"])
            rows.append(row)
    return rows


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
    best, best_rank = None, len(VEP_SEVERITY_ORDER)
    for block in csq_field.split(","):
        rec = dict(zip(fields, block.split("|")))
        for term in rec.get("Consequence", "").split("&"):
            if term in VEP_SEVERITY_ORDER:
                rank = VEP_SEVERITY_ORDER.index(term)
                if rank < best_rank:
                    best_rank, best = rank, rec
    return best


def load_vep_by_key(vep_path):
    fields = parse_vep_csq_header(vep_path)
    by_key = {}
    with open_maybe_gz(vep_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 8:
                continue
            chrom = normalize_chrom(cols[0])
            pos, ref, alt_field, info = cols[1], cols[3], cols[4], cols[7]
            csq_field = next((kv[4:] for kv in info.split(";") if kv.startswith("CSQ=")), None)
            if csq_field is None:
                continue
            rec = most_severe_csq(csq_field, fields)
            if rec is None:
                continue
            for alt in alt_field.split(","):
                by_key[(chrom, pos, ref, alt)] = rec
    return by_key


def vep_func_and_exonic(rec):
    terms = rec.get("Consequence", "").split("&")
    func = next((VEP_TO_FUNC_CATEGORY[t] for t in terms if t in VEP_TO_FUNC_CATEGORY), None)
    exonic = next((VEP_TO_EXONIC_FUNC[t] for t in terms if t in VEP_TO_EXONIC_FUNC), ".")
    return func, exonic


def vote(a, b, c):
    """Return (majority_value_or_None, outlier_tool_or_None) for 3 votes."""
    counts = Counter([a, b, c])
    if len(counts) == 1:
        return a, None  # unanimous
    most_common, n = counts.most_common(1)[0]
    if n == 2:
        tools = ["varnova", "annovar", "vep"]
        vals = [a, b, c]
        outlier = [t for t, v in zip(tools, vals) if v != most_common][0]
        return most_common, outlier
    return None, "all_disagree"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--varnova", required=True)
    ap.add_argument("--annovar", required=True)
    ap.add_argument("--vep", required=True)
    ap.add_argument("--out-dir", default=".")
    args = ap.parse_args()

    varnova_rows = load_tsv(args.varnova)
    annovar_rows = load_tsv(args.annovar)
    vep_by_key = load_vep_by_key(args.vep)

    n = min(len(varnova_rows), len(annovar_rows))
    report = []
    outlier_counts = Counter()
    outlier_examples = defaultdict(list)
    eligible = 0

    for i in range(n):
        v, a = varnova_rows[i], annovar_rows[i]
        key = (v.get("Chr"), v.get("Start"), v.get("Ref"), v.get("Alt"))
        vep_rec = vep_by_key.get(key)
        if vep_rec is None:
            continue
        eligible += 1

        v_exonic, a_exonic = v.get("ExonicFunc.refGene", "."), a.get("ExonicFunc.refGene", ".")
        _, vep_exonic = vep_func_and_exonic(vep_rec)
        if vep_exonic == ".":
            continue  # VEP's term isn't in our coding-exon mapping table — not informative here

        majority, outlier = vote(v_exonic, a_exonic, vep_exonic)
        if outlier is None:
            outlier_counts["unanimous"] += 1
        elif outlier == "all_disagree":
            outlier_counts["all_disagree"] += 1
            if len(outlier_examples["all_disagree"]) < 20:
                outlier_examples["all_disagree"].append(
                    f"  {v.get('Chr')}:{v.get('Start')} {v.get('Ref')}>{v.get('Alt')} "
                    f"varnova='{v_exonic}' annovar='{a_exonic}' vep='{vep_exonic}'"
                )
        else:
            outlier_counts[outlier] += 1
            if len(outlier_examples[outlier]) < 20:
                outlier_examples[outlier].append(
                    f"  {v.get('Chr')}:{v.get('Start')} {v.get('Ref')}>{v.get('Alt')} "
                    f"gene={v.get('Gene.refGene')} varnova='{v_exonic}' annovar='{a_exonic}' vep='{vep_exonic}' "
                    f"(majority='{majority}')"
                )

    report.append("=" * 70)
    report.append("3-tool majority vote: VarNova vs ANNOVAR vs VEP (ExonicFunc)")
    report.append("=" * 70)
    report.append(f"Variants with an eligible 3-way vote: {eligible}")
    report.append("")
    for label, count in outlier_counts.most_common():
        pct = 100.0 * count / eligible if eligible else 0.0
        report.append(f"{label}: {count} ({pct:.2f}%)")
    report.append("")
    report.append("Interpretation:")
    report.append("  'varnova' outlier  = the other two tools agree and VarNova doesn't —")
    report.append("                       these are the ones most likely to be real VarNova bugs.")
    report.append("  'annovar' outlier  = VarNova and VEP agree, ANNOVAR doesn't — likely an")
    report.append("                       ANNOVAR-side quirk/database artifact, not a VarNova bug.")
    report.append("  'vep' outlier      = VarNova and ANNOVAR agree, VEP doesn't — likely a")
    report.append("                       VEP term-mapping/algorithm difference, not a VarNova bug.")
    report.append("  'all_disagree'     = genuinely ambiguous; needs manual review.")
    report.append("")

    for label in ["varnova", "annovar", "vep", "all_disagree"]:
        if outlier_examples[label]:
            report.append(f"-- Examples where '{label}' is the outlier --")
            report.extend(outlier_examples[label])
            report.append("")

    text = "\n".join(report)
    print(text)
    with open(f"{args.out_dir}/majority_vote_report.txt", "w") as f:
        f.write(text + "\n")


if __name__ == "__main__":
    main()
