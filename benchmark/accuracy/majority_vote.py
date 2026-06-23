#!/usr/bin/env python3
"""
Multi-tool (3- or 4-way) majority-vote disagreement triage:
VarNova vs ANNOVAR vs VEP vs SnpEff (SnpEff optional).

Rationale: a 2-tool concordance check (VarNova vs ANNOVAR) can't tell you
whether a disagreement is a VarNova bug or an ANNOVAR quirk/database
artifact. Bringing in independently-implemented tools (VEP, SnpEff) lets us
ask: when most tools agree and one doesn't, the outlier is probably wrong.
This doesn't prove correctness — no tool here is ground truth, including
ANNOVAR — but it's strong triage signal for a manuscript's "is VarNova
correct?" question, and concretely separates "VarNova bug" from "ANNOVAR/
VEP/SnpEff quirk" instead of treating every 2-tool ANNOVAR-only disagreement
as if it were automatically VarNova's fault.

Joins on Chr:Pos:Ref:Alt (VEP/SnpEff don't expand multi-allelics the same
way VarNova/ANNOVAR do, so only the subset with an exact record at that
exact locus in every available tool is eligible for voting — reported
explicitly). SnpEff's ANN field and VEP's CSQ field both use Sequence
Ontology consequence terms, so the same term-mapping tables cover both.

Usage:
    python3 majority_vote.py \
        --varnova results/varnova_gene.tsv \
        --annovar results/annovar_full.hg38_multianno.txt \
        --vep results/vep_full.vcf \
        [--snpeff results/snpeff_full.vcf] \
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


def most_severe_ann(ann_field):
    """SnpEff ANN= field: Allele|Annotation|Impact|Gene_Name|... — Annotation
    uses the same Sequence Ontology terms as VEP's Consequence, so the same
    severity order/mapping tables apply directly."""
    best, best_rank = None, len(VEP_SEVERITY_ORDER)
    for block in ann_field.split(","):
        parts = block.split("|")
        if len(parts) < 2:
            continue
        for term in parts[1].split("&"):
            if term in VEP_SEVERITY_ORDER:
                rank = VEP_SEVERITY_ORDER.index(term)
                if rank < best_rank:
                    best_rank, best = rank, term
    return best


def load_snpeff_by_key(vcf_path):
    by_key = {}
    with open_maybe_gz(vcf_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 8:
                continue
            chrom = normalize_chrom(cols[0])
            pos, ref, alt_field, info = cols[1], cols[3], cols[4], cols[7]
            ann_field = next((kv[4:] for kv in info.split(";") if kv.startswith("ANN=")), None)
            if ann_field is None:
                continue
            term = most_severe_ann(ann_field)
            if term is None:
                continue
            for alt in alt_field.split(","):
                by_key[(chrom, pos, ref, alt)] = term
    return by_key


def snpeff_exonic(term):
    return VEP_TO_EXONIC_FUNC.get(term, ".")


def vote(values, tool_names):
    """Return (majority_value_or_None, outlier_tool_or_None) for N tool votes.
    With >3 tools, 'outlier' is only reported when exactly one tool disagrees
    with a majority shared by all the others — any other split is ambiguous."""
    counts = Counter(values)
    if len(counts) == 1:
        return values[0], None  # unanimous
    most_common, n = counts.most_common(1)[0]
    if n == len(values) - 1:
        outlier = [t for t, v in zip(tool_names, values) if v != most_common][0]
        return most_common, outlier
    return None, "all_disagree"


# Target counts per category, per the validation plan's gold-standard table.
# Categories are matched against ExonicFunc.refGene first, then (for variants
# with no exonic call) Func.refGene — covers UTR5/UTR3/splicing which aren't
# ExonicFunc categories. "Mitochondrial" matches on Chr == M/MT regardless of
# category, since the plan treats it as its own bucket.
GOLD_STANDARD_TARGETS = {
    "synonymous SNV": 100, "nonsynonymous SNV": 100, "stopgain": 100,
    "stoploss": 50, "startloss": 50,
    "frameshift insertion": 100, "frameshift deletion": 100,
    "nonframeshift insertion": 100, "nonframeshift deletion": 100,
    "splicing": 100, "UTR5": 50, "UTR3": 50, "mitochondrial": 100,
}


def gold_standard_category(varnova_row):
    chrom = varnova_row.get("Chr", "")
    if chrom in ("M", "MT"):
        return "mitochondrial"
    exonic = varnova_row.get("ExonicFunc.refGene", ".")
    if exonic in GOLD_STANDARD_TARGETS:
        return exonic
    func = varnova_row.get("Func.refGene", ".")
    if func in ("splicing", "UTR5", "UTR3"):
        return func
    return None


def export_gold_standard(varnova_rows, annovar_rows, vep_by_key, out_path, append=False):
    """Write 3-tool-corroborated (VarNova == ANNOVAR, and VEP agrees on the
    ExonicFunc category when a comparable VEP call exists at that locus)
    example variants, stratified by category, up to GOLD_STANDARD_TARGETS
    counts. Real variants with independent multi-tool agreement, standing in
    for hand-curation per the project's agreed substitute (see conversation:
    "derive from corroborated real variants ... not literal manual curation")."""
    counts = Counter()
    mode = "a" if append else "w"
    n_written = 0
    with open(out_path, mode) as f:
        if not append:
            f.write("Category\tChr\tStart\tRef\tAlt\tGene\tVarNova\tANNOVAR\tVEP\n")
        else:
            for line in open(out_path):
                parts = line.rstrip("\n").split("\t")
                if parts and parts[0] in GOLD_STANDARD_TARGETS:
                    counts[parts[0]] += 1

        n = min(len(varnova_rows), len(annovar_rows))
        for i in range(n):
            v, a = varnova_rows[i], annovar_rows[i]
            if (v.get("Chr") != a.get("Chr") or v.get("Start") != a.get("Start")
                    or v.get("Ref") != a.get("Ref") or v.get("Alt") != a.get("Alt")):
                continue
            category = gold_standard_category(v)
            if category is None or counts[category] >= GOLD_STANDARD_TARGETS[category]:
                continue

            v_exonic, a_exonic = v.get("ExonicFunc.refGene", "."), a.get("ExonicFunc.refGene", ".")
            v_func, a_func = v.get("Func.refGene", "."), a.get("Func.refGene", ".")
            if category == "mitochondrial":
                agree = v_exonic == a_exonic and v_func == a_func
            elif category in ("splicing", "UTR5", "UTR3"):
                agree = v_func == a_func
            else:
                agree = v_exonic == a_exonic

            vep_call = "."
            key = (v.get("Chr"), v.get("Start"), v.get("Ref"), v.get("Alt"))
            vep_rec = vep_by_key.get(key)
            if vep_rec is not None:
                _, vep_exonic = vep_func_and_exonic(vep_rec)
                vep_call = vep_exonic
                if category not in ("splicing", "UTR5", "UTR3", "mitochondrial") and vep_exonic != ".":
                    agree = agree and (vep_exonic == v_exonic)

            if not agree:
                continue

            counts[category] += 1
            n_written += 1
            f.write(f"{category}\t{v.get('Chr')}\t{v.get('Start')}\t{v.get('Ref')}\t"
                    f"{v.get('Alt')}\t{v.get('Gene.refGene')}\t{v_exonic or v_func}\t"
                    f"{a_exonic or a_func}\t{vep_call}\n")

    return counts, n_written


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--varnova", required=True)
    ap.add_argument("--annovar", required=True)
    ap.add_argument("--vep", required=True)
    ap.add_argument("--snpeff", help="optional — enables 4-tool voting when provided")
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--export-gold-standard", metavar="TSV_PATH",
                     help="optional — write/append corroborated example variants, "
                          "stratified by category, instead of running the vote report")
    ap.add_argument("--append-gold-standard", action="store_true",
                     help="append to (and respect existing counts in) --export-gold-standard "
                          "instead of overwriting — use to top up under-filled categories "
                          "from a second input dataset")
    args = ap.parse_args()

    if args.export_gold_standard:
        varnova_rows = load_tsv(args.varnova)
        annovar_rows = load_tsv(args.annovar)
        vep_by_key = load_vep_by_key(args.vep)
        counts, n_written = export_gold_standard(
            varnova_rows, annovar_rows, vep_by_key,
            args.export_gold_standard, append=args.append_gold_standard,
        )
        print(f"Wrote {n_written} new gold-standard rows to {args.export_gold_standard}")
        for cat, target in GOLD_STANDARD_TARGETS.items():
            print(f"  {cat}: {counts.get(cat, 0)}/{target}")
        return

    varnova_rows = load_tsv(args.varnova)
    annovar_rows = load_tsv(args.annovar)
    vep_by_key = load_vep_by_key(args.vep)
    snpeff_by_key = load_snpeff_by_key(args.snpeff) if args.snpeff else None

    tool_names = ["varnova", "annovar", "vep"] + (["snpeff"] if snpeff_by_key is not None else [])
    n_tools = len(tool_names)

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

        v_exonic, a_exonic = v.get("ExonicFunc.refGene", "."), a.get("ExonicFunc.refGene", ".")
        _, vep_exonic = vep_func_and_exonic(vep_rec)
        if vep_exonic == ".":
            continue  # VEP's term isn't in our coding-exon mapping table — not informative here

        values = [v_exonic, a_exonic, vep_exonic]
        if snpeff_by_key is not None:
            snpeff_term = snpeff_by_key.get(key)
            if snpeff_term is None:
                continue  # need all tools present for a fair N-way vote
            snpeff_exonic_val = snpeff_exonic(snpeff_term)
            if snpeff_exonic_val == ".":
                continue
            values.append(snpeff_exonic_val)

        eligible += 1
        majority, outlier = vote(values, tool_names)
        detail = " ".join(f"{t}='{val}'" for t, val in zip(tool_names, values))
        if outlier is None:
            outlier_counts["unanimous"] += 1
        elif outlier == "all_disagree":
            outlier_counts["all_disagree"] += 1
            if len(outlier_examples["all_disagree"]) < 20:
                outlier_examples["all_disagree"].append(
                    f"  {v.get('Chr')}:{v.get('Start')} {v.get('Ref')}>{v.get('Alt')} {detail}"
                )
        else:
            outlier_counts[outlier] += 1
            if len(outlier_examples[outlier]) < 20:
                outlier_examples[outlier].append(
                    f"  {v.get('Chr')}:{v.get('Start')} {v.get('Ref')}>{v.get('Alt')} "
                    f"gene={v.get('Gene.refGene')} {detail} (majority='{majority}')"
                )

    report.append("=" * 70)
    report.append(f"{n_tools}-tool majority vote: {' vs '.join(t.upper() for t in tool_names)} (ExonicFunc)")
    report.append("=" * 70)
    report.append(f"Variants with an eligible {n_tools}-way vote: {eligible}")
    report.append("")
    for label, count in outlier_counts.most_common():
        pct = 100.0 * count / eligible if eligible else 0.0
        report.append(f"{label}: {count} ({pct:.2f}%)")
    report.append("")
    report.append("Interpretation (no tool here is ground truth):")
    report.append("  '<tool>' outlier   = every other tool agrees and <tool> doesn't — for")
    report.append("                       'varnova', these are the ones most likely to be real")
    report.append("                       VarNova bugs; for any other tool, likely that tool's")
    report.append("                       own quirk/database artifact, not a VarNova bug.")
    report.append("  'all_disagree'     = no single-outlier majority; genuinely ambiguous,")
    report.append("                       needs manual review.")
    report.append("")

    for label in tool_names + ["all_disagree"]:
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
