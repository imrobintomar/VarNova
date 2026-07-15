#!/usr/bin/env python3
"""
Multi-tool ClinVar gold-standard accuracy scorer.

Compares VarNova, ANNOVAR, Ensembl VEP, and SnpEff against ClinVar's own
curated records for high-confidence Pathogenic/Likely_pathogenic variants.

Terminology: "concordance" throughout — ClinVar is the reference dataset,
not an infallible ground truth. See benchmark/config.sh commentary.

Metrics:
  Gene concordance            — all 4 tools vs ClinVar curated Gene symbol
  Transcript concordance      — VarNova + ANNOVAR only (RefSeq-based)
  HGVS.c concordance          — VarNova + ANNOVAR only (RefSeq-based)
  HGVS.p concordance          — VarNova + ANNOVAR only (RefSeq-based)
  Consequence concordance     — all 4 tools (mapped to 6-class vocabulary)
"""

import argparse
import csv
import gzip
import re
import sys
from collections import defaultdict

# ── Consequence vocabulary ────────────────────────────────────────────────────
# Canonical 6-class scheme used as the shared comparison space across tools.
# Derived from ANNOVAR ExonicFunc.refGene vocabulary.
CANONICAL_CLASSES = [
    "synonymous",
    "missense",
    "stopgain",
    "stoploss_startloss",
    "frameshift",
    "nonframeshift_inframe",
]

# VEP consequence → canonical class
VEP_TO_CANONICAL = {
    "synonymous_variant":     "synonymous",
    "missense_variant":       "missense",
    "stop_gained":            "stopgain",
    "stop_lost":              "stoploss_startloss",
    "start_lost":             "stoploss_startloss",
    "frameshift_variant":     "frameshift",
    "inframe_insertion":      "nonframeshift_inframe",
    "inframe_deletion":       "nonframeshift_inframe",
    "protein_altering_variant": "missense",
}

# ANNOVAR ExonicFunc → canonical class
ANNOVAR_TO_CANONICAL = {
    "synonymous SNV":          "synonymous",
    "nonsynonymous SNV":       "missense",
    "stopgain":                "stopgain",
    "stoploss":                "stoploss_startloss",
    "startloss":               "stoploss_startloss",
    "frameshift insertion":    "frameshift",
    "frameshift deletion":     "frameshift",
    "frameshift substitution": "frameshift",
    "nonframeshift insertion":      "nonframeshift_inframe",
    "nonframeshift deletion":       "nonframeshift_inframe",
    "nonframeshift substitution":   "nonframeshift_inframe",
}

# SnpEff impact/effect → canonical class (from ANN Effect field)
SNPEFF_TO_CANONICAL = {
    "synonymous_variant":       "synonymous",
    "missense_variant":         "missense",
    "stop_gained":              "stopgain",
    "stop_lost":                "stoploss_startloss",
    "start_lost":               "stoploss_startloss",
    "frameshift_variant":       "frameshift",
    "conservative_inframe_insertion":  "nonframeshift_inframe",
    "conservative_inframe_deletion":   "nonframeshift_inframe",
    "disruptive_inframe_insertion":    "nonframeshift_inframe",
    "disruptive_inframe_deletion":     "nonframeshift_inframe",
}

# ClinVar HGVSc/HGVSp patterns → canonical class (derived from truth)
def clinvar_consequence_from_hgvs(hgvsp: str, hgvsc: str) -> str | None:
    """Derive consequence class from ClinVar's own HGVS fields."""
    if hgvsp and hgvsp not in ("p.", ".", ""):
        body = hgvsp[2:] if hgvsp.startswith("p.") else hgvsp
        if re.search(r"Ter\b|fs|del.*ins|\*", body):
            if "fs" in body:
                return "frameshift"
            if "Ter" in body or "*" in body:
                return "stopgain"
        if re.search(r"del$|ins$", body):
            return "nonframeshift_inframe"
        m = re.match(r"([A-Za-z]{3})(\d+)(=)$", body)
        if m:
            return "synonymous"
        m = re.match(r"([A-Za-z]{3})(\d+)([A-Za-z]{3})$", body)
        if m:
            aa1, aa2 = m.group(1), m.group(3)
            if aa1 == aa2:
                return "synonymous"
            return "missense"
    return None


# ── Normalization helpers (shared with compute_accuracy.py) ──────────────────

def normalize_chrom(c: str) -> str:
    c = c[3:] if c.lower().startswith("chr") else c
    return "M" if c.upper() == "MT" else c


def clinvar_join_key(chrom, pos, ref, alt):
    """Anchor-strip indels to match VarNova/ANNOVAR output convention."""
    pos = int(pos)
    if len(ref) == 1 and len(alt) > 1 and alt.startswith(ref):
        return (normalize_chrom(chrom), pos, "-", alt[1:])
    if len(alt) == 1 and len(ref) > 1 and ref.startswith(alt):
        return (normalize_chrom(chrom), pos + 1, ref[1:], "-")
    return (normalize_chrom(chrom), pos, ref, alt)


def normalize_cdna_snv(cdna: str):
    """Unify ANNOVAR c.A123G vs HGVS c.123A>G notation."""
    m = re.match(r"c\.(\d+)([ACGT])>([ACGT])$", cdna)
    if m:
        return (m.group(1), m.group(2), m.group(3))
    m = re.match(r"c\.([ACGT])(\d+)([ACGT])$", cdna)
    if m:
        return (m.group(2), m.group(1), m.group(3))
    return None


def normalize_dup(cdna: str) -> str:
    return re.sub(r"dup[ACGT]+$", "dup", cdna)


_AA_1TO3 = {
    'A':'Ala','R':'Arg','N':'Asn','D':'Asp','C':'Cys','Q':'Gln',
    'E':'Glu','G':'Gly','H':'His','I':'Ile','L':'Leu','K':'Lys',
    'M':'Met','F':'Phe','P':'Pro','S':'Ser','T':'Thr','W':'Trp',
    'Y':'Tyr','V':'Val','X':'Ter','*':'Ter',
}

def normalize_hgvsp(p: str):
    if not p or not p.startswith("p."):
        return None
    body = p[2:]
    m = re.match(r"^([A-Za-z]{1,3})(\d+)[A-Za-z*]*fs", body)
    if m:
        aa = m.group(1)
        aa3 = _AA_1TO3.get(aa.upper(), aa) if len(aa) == 1 else aa
        return (m.group(2), aa3, "fs")
    m = re.match(r"^([A-Za-z]{1,3})(\d+)([A-Za-z*]{1,3})$", body)
    if m:
        aa1, pos, aa2 = m.group(1), m.group(2), m.group(3)
        aa1_3 = _AA_1TO3.get(aa1.upper(), aa1) if len(aa1) == 1 else aa1
        aa2_3 = "Ter" if aa2 in ("*", "X") else (_AA_1TO3.get(aa2.upper(), aa2) if len(aa2)==1 else aa2)
        return (pos, aa1_3, aa2_3)
    return None


def parse_gene_set(field: str) -> set:
    if not field or field in (".", "NONE", ""):
        return set()
    return {g for g in re.split(r"[,;]", field) if g}


def parse_aachange_set(field: str) -> set:
    """Returns set of (transcript_no_version, normalized_cdna) pairs."""
    out = set()
    if not field or field == ".":
        return out
    for entry in field.split(","):
        parts = entry.split(":")
        if len(parts) < 4:
            continue
        tx = parts[1].split(".")[0]
        cdna = parts[3]
        if not cdna.startswith("c."):
            continue
        snv = normalize_cdna_snv(cdna)
        out.add((tx, snv) if snv else (tx, normalize_dup(cdna)))
    return out


def parse_hgvsp_set(field: str) -> set:
    out = set()
    if not field or field == ".":
        return out
    for entry in field.split(","):
        parts = entry.split(":")
        if len(parts) < 5:
            continue
        tx = parts[1].split(".")[0]
        p = parts[4]
        if p.startswith("p."):
            norm = normalize_hgvsp(p)
            out.add((tx, norm if norm else p))
    return out


# ── Loaders ───────────────────────────────────────────────────────────────────

def open_gz(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def load_tsv(path: str) -> list[dict]:
    rows = []
    with open_gz(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if "Chr" in row:
                row["Chr"] = normalize_chrom(row["Chr"])
            rows.append(row)
    return rows


def load_clinvar_gold(path: str) -> dict:
    gold = {}
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            chrom = normalize_chrom(row["Chrom"])
            key = clinvar_join_key(chrom, row["Pos"], row["Ref"], row["Alt"])
            row["_chrom_norm"] = chrom
            gold[key] = row
    return gold


# ── VEP parser ────────────────────────────────────────────────────────────────

VEP_SEVERITY = [
    "stop_gained", "frameshift_variant", "stop_lost", "start_lost",
    "missense_variant", "protein_altering_variant",
    "inframe_insertion", "inframe_deletion",
    "splice_donor_variant", "splice_acceptor_variant",
    "synonymous_variant",
    "5_prime_UTR_variant", "3_prime_UTR_variant",
    "intron_variant", "upstream_gene_variant", "downstream_gene_variant",
    "intergenic_variant",
]

def parse_vep_csq_fields(vcf_path: str) -> list[str]:
    with open_gz(vcf_path) as f:
        for line in f:
            if line.startswith("##INFO=<ID=CSQ"):
                return line.split("Format:")[-1].strip().rstrip('">').split("|")
            if not line.startswith("#"):
                break
    return []


def load_vep_annotations(vcf_path: str) -> dict:
    """
    Returns dict: (chrom, pos, ref, alt) → {symbol, consequence_canonical}
    Picks the most severe CSQ block per variant.
    """
    fields = parse_vep_csq_fields(vcf_path)
    if not fields:
        return {}
    by_key = {}
    with open_gz(vcf_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 8:
                continue
            chrom = normalize_chrom(cols[0])
            pos, ref, alt_raw = cols[1], cols[3], cols[4]
            info = cols[7]
            csq_str = None
            for kv in info.split(";"):
                if kv.startswith("CSQ="):
                    csq_str = kv[4:]
                    break
            if csq_str is None:
                continue
            # pick most severe block
            best = None
            best_rank = len(VEP_SEVERITY)
            for block in csq_str.split(","):
                vals = block.split("|")
                rec = dict(zip(fields, vals))
                for term in rec.get("Consequence", "").split("&"):
                    rank = VEP_SEVERITY.index(term) if term in VEP_SEVERITY else len(VEP_SEVERITY)
                    if rank < best_rank:
                        best_rank = rank
                        best = rec
            if best is None:
                continue
            symbol = best.get("SYMBOL", best.get("Gene", "."))
            consequence = best.get("Consequence", "").split("&")[0]
            canonical = VEP_TO_CANONICAL.get(consequence)
            for alt in alt_raw.split(","):
                try:
                    key = clinvar_join_key(chrom, pos, ref, alt)
                except (ValueError, TypeError):
                    key = (chrom, pos, ref, alt)
                by_key[key] = {"symbol": symbol, "consequence": canonical}
    return by_key


# ── SnpEff parser ─────────────────────────────────────────────────────────────

def load_snpeff_annotations(vcf_path: str) -> dict:
    """
    ANN field format (| delimited):
      Allele|Effect|Impact|GeneName|GeneID|Feature_Type|Feature_ID|...
    Returns dict: (chrom, pos, ref, alt) → {gene, consequence_canonical}
    Picks the most severe ANN per variant (HIGH > MODERATE > LOW > MODIFIER).
    """
    impact_rank = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "MODIFIER": 3}
    by_key = {}
    with open_gz(vcf_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 8:
                continue
            chrom = normalize_chrom(cols[0])
            pos, ref, alt_raw = cols[1], cols[3], cols[4]
            info = cols[7]
            ann_str = None
            for kv in info.split(";"):
                if kv.startswith("ANN="):
                    ann_str = kv[4:]
                    break
            if ann_str is None:
                continue
            # ANN may contain multiple allele blocks separated by ','
            best_gene, best_consequence, best_rank = None, None, 999
            for block in ann_str.split(","):
                parts = block.split("|")
                if len(parts) < 4:
                    continue
                effect = parts[1]
                impact = parts[2]
                gene   = parts[3]
                rank = impact_rank.get(impact, 3)
                if rank < best_rank:
                    best_rank = rank
                    best_gene = gene
                    best_consequence = SNPEFF_TO_CANONICAL.get(effect)
            for alt in alt_raw.split(","):
                try:
                    key = clinvar_join_key(chrom, pos, ref, alt)
                except (ValueError, TypeError):
                    key = (chrom, pos, ref, alt)
                by_key[key] = {"gene": best_gene, "consequence": best_consequence}
    return by_key


# ── Per-tool concordance scorers ──────────────────────────────────────────────

def score_refseq_tool(rows: list[dict], gold: dict, tool_name: str, report: list) -> dict:
    """
    Score a RefSeq-based tool (VarNova or ANNOVAR) against ClinVar gold.
    Rows must have: Chr, Start, Ref, Alt, Gene.refGene, AAChange.refGene.
    Returns a metrics dict.
    """
    n = gene_ok = hgvsc_ok = hgvsp_ok = hgvsp_n = tx_ok = 0
    gene_ex, hgvsc_ex, hgvsp_ex = [], [], []

    for v in rows:
        try:
            key = clinvar_join_key(
                v.get("Chr", ""), v.get("Start", "0"),
                v.get("Ref", ""), v.get("Alt", "")
            )
        except (ValueError, TypeError):
            continue
        g = gold.get(key)
        if g is None:
            continue
        n += 1

        locus = f"{v.get('Chr')}:{v.get('Start')} {v.get('Ref')}>{v.get('Alt')}"
        aachange = v.get("AAChange.refGene", ".")

        # Gene
        if g["Gene"] in parse_gene_set(v.get("Gene.refGene", ".")):
            gene_ok += 1
        elif len(gene_ex) < 10:
            gene_ex.append(f"  {locus}  clinvar='{g['Gene']}' {tool_name}='{v.get('Gene.refGene','.')}'")

        # Transcript + HGVS.c
        gold_tx = g["Transcript"].split(".")[0]
        gold_snv = normalize_cdna_snv(g["HGVSc"])
        gold_cdna_key = (gold_tx, gold_snv if gold_snv else normalize_dup(g["HGVSc"]))
        aaset = parse_aachange_set(aachange)
        if gold_cdna_key in aaset:
            hgvsc_ok += 1
        elif len(hgvsc_ex) < 10:
            hgvsc_ex.append(f"  {locus}  gold='{gold_tx}:{g['HGVSc']}' {tool_name}='{aachange[:80]}'")

        # Transcript selection
        varnova_txs = {tx for tx, _ in aaset}
        if gold_tx in varnova_txs:
            tx_ok += 1

        # HGVS.p
        if g["HGVSp"] not in ("p.", ".", ""):
            hgvsp_n += 1
            gold_p_norm = normalize_hgvsp(g["HGVSp"])
            gold_p_key = (gold_tx, gold_p_norm if gold_p_norm else g["HGVSp"])
            pset = parse_hgvsp_set(aachange)
            if gold_p_key in pset:
                hgvsp_ok += 1
            elif len(hgvsp_ex) < 10:
                hgvsp_ex.append(f"  {locus}  gold='{gold_tx}:{g['HGVSp']}' {tool_name}='{aachange[:80]}'")

    metrics = {
        "tool": tool_name,
        "n_matched": n,
        "gene_pct":  100*gene_ok/n if n else 0,
        "gene_n":    gene_ok,
        "hgvsc_pct": 100*hgvsc_ok/n if n else 0,
        "hgvsc_n":   hgvsc_ok,
        "hgvsp_pct": 100*hgvsp_ok/hgvsp_n if hgvsp_n else None,
        "hgvsp_n":   hgvsp_ok,
        "hgvsp_denom": hgvsp_n,
        "tx_pct":    100*tx_ok/n if n else 0,
        "tx_n":      tx_ok,
    }

    report.append(f"\n{'='*60}")
    report.append(f"{tool_name} vs ClinVar gold")
    report.append(f"{'='*60}")
    report.append(f"  Locus-matched variants    : {n}")
    if n:
        report.append(f"  Gene concordance          : {metrics['gene_pct']:.3f}%  ({gene_ok}/{n})")
        report.append(f"  Transcript concordance    : {metrics['tx_pct']:.3f}%  ({tx_ok}/{n})")
        report.append(f"  HGVS.c concordance        : {metrics['hgvsc_pct']:.3f}%  ({hgvsc_ok}/{n})")
        if hgvsp_n:
            report.append(f"  HGVS.p concordance        : {metrics['hgvsp_pct']:.3f}%  ({hgvsp_ok}/{hgvsp_n}, protein-changing only)")
    for heading, examples in [
        ("Gene mismatches", gene_ex),
        ("HGVS.c mismatches", hgvsc_ex),
        ("HGVS.p mismatches", hgvsp_ex),
    ]:
        if examples:
            report.append(f"-- {heading} (up to 10) --")
            report.extend(examples)

    return metrics


def score_vep_gene(vep_ann: dict, gold: dict, tool_name: str, report: list) -> dict:
    """Gene concordance for VEP (SYMBOL field)."""
    n = gene_ok = 0
    gene_ex = []
    for key, g in gold.items():
        ann = vep_ann.get(key)
        if ann is None:
            continue
        n += 1
        symbol = (ann.get("symbol") or "").strip()
        if symbol and symbol in parse_gene_set(g["Gene"]):
            gene_ok += 1
        elif len(gene_ex) < 10:
            gene_ex.append(f"  {key}  clinvar='{g['Gene']}' vep='{symbol}'")

    metrics = {
        "tool": tool_name,
        "n_matched": n,
        "gene_pct": 100*gene_ok/n if n else 0,
        "gene_n": gene_ok,
        "hgvsc_pct": None, "hgvsc_n": None,
        "hgvsp_pct": None, "hgvsp_n": None, "hgvsp_denom": None,
        "tx_pct": None, "tx_n": None,
    }

    report.append(f"\n{'='*60}")
    report.append(f"{tool_name} vs ClinVar gold (gene name only — Ensembl transcripts differ from RefSeq)")
    report.append(f"{'='*60}")
    report.append(f"  Locus-matched variants    : {n}")
    if n:
        report.append(f"  Gene concordance          : {metrics['gene_pct']:.3f}%  ({gene_ok}/{n})")
        report.append("  HGVS.c/p concordance      : N/A (VEP uses Ensembl transcripts, ClinVar uses RefSeq)")
    if gene_ex:
        report.append("-- Gene mismatches (up to 10) --")
        report.extend(gene_ex)

    return metrics


def score_snpeff_gene(snpeff_ann: dict, gold: dict, tool_name: str, report: list) -> dict:
    """Gene concordance for SnpEff (ANN GeneName field)."""
    n = gene_ok = 0
    gene_ex = []
    for key, g in gold.items():
        ann = snpeff_ann.get(key)
        if ann is None:
            continue
        n += 1
        gene_name = (ann.get("gene") or "").strip()
        if gene_name and gene_name in parse_gene_set(g["Gene"]):
            gene_ok += 1
        elif len(gene_ex) < 10:
            gene_ex.append(f"  {key}  clinvar='{g['Gene']}' snpeff='{gene_name}'")

    metrics = {
        "tool": tool_name,
        "n_matched": n,
        "gene_pct": 100*gene_ok/n if n else 0,
        "gene_n": gene_ok,
        "hgvsc_pct": None, "hgvsc_n": None,
        "hgvsp_pct": None, "hgvsp_n": None, "hgvsp_denom": None,
        "tx_pct": None, "tx_n": None,
    }

    report.append(f"\n{'='*60}")
    report.append(f"{tool_name} vs ClinVar gold (gene name only — Ensembl transcripts differ from RefSeq)")
    report.append(f"{'='*60}")
    report.append(f"  Locus-matched variants    : {n}")
    if n:
        report.append(f"  Gene concordance          : {metrics['gene_pct']:.3f}%  ({gene_ok}/{n})")
        report.append("  HGVS.c/p concordance      : N/A (SnpEff uses Ensembl transcripts, ClinVar uses RefSeq)")
    if gene_ex:
        report.append("-- Gene mismatches (up to 10) --")
        report.extend(gene_ex)

    return metrics


# ── Consequence concordance (all 4 tools) ────────────────────────────────────

def score_consequence(gold: dict, tools_ann: dict[str, dict], report: list) -> list[dict]:
    """
    tools_ann: { tool_name → { variant_key → canonical_consequence } }
    All tools compared against consequence derived from ClinVar's own HGVSc/HGVSp.
    """
    # Build gold consequence map
    gold_csq = {}
    for key, g in gold.items():
        c = clinvar_consequence_from_hgvs(g.get("HGVSp", ""), g.get("HGVSc", ""))
        if c:
            gold_csq[key] = c

    report.append(f"\n{'='*60}")
    report.append("Consequence concordance vs ClinVar (all tools)")
    report.append("(ClinVar consequence derived from HGVSc/HGVSp; only variants with a")
    report.append(" determinable coding consequence are scored)")
    report.append(f"{'='*60}")
    report.append(f"  Gold variants with determinable consequence: {len(gold_csq)}")

    rows = []
    for tool_name, ann_by_key in tools_ann.items():
        n = ok = 0
        for key, gold_class in gold_csq.items():
            pred = ann_by_key.get(key)
            if pred is None:
                continue
            n += 1
            if pred == gold_class:
                ok += 1
        pct = 100*ok/n if n else 0
        report.append(f"  {tool_name:12s}: {pct:.2f}%  ({ok}/{n})")
        rows.append({"tool": tool_name, "consequence_pct": pct, "consequence_n": ok, "consequence_denom": n})
    return rows


# ── Main ─────────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--varnova",      required=True, help="VarNova TSV (gene-db only)")
    ap.add_argument("--annovar",      help="ANNOVAR hg38_multianno.txt")
    ap.add_argument("--vep",          help="VEP output VCF")
    ap.add_argument("--snpeff",       help="SnpEff output VCF")
    ap.add_argument("--clinvar-gold", required=True, help="clinvar_gold_truth.tsv")
    ap.add_argument("--out-dir",      default=".", help="Output directory")
    ap.add_argument("--results-tsv",  help="Output TSV for concordance table")
    args = ap.parse_args()

    report = [
        "=" * 70,
        "Multi-tool Accuracy Benchmark — ClinVar Gold Standard",
        "(Pathogenic/Likely_pathogenic, criteria_provided_multiple_submitters_no_conflicts",
        " or expert_panel/practice_guideline review status)",
        "=" * 70,
    ]

    print("Loading ClinVar gold standard ...", flush=True)
    gold = load_clinvar_gold(args.clinvar_gold)
    report.append(f"\nGold-standard variants: {len(gold)}")

    all_metrics = []
    consequence_ann = {}

    # ── VarNova ──
    print("Loading VarNova annotations ...", flush=True)
    vn_rows = load_tsv(args.varnova)
    vn_metrics = score_refseq_tool(vn_rows, gold, "VarNova", report)
    all_metrics.append(vn_metrics)
    # Build consequence map for VarNova
    vn_csq_map = {}
    for v in vn_rows:
        try:
            key = clinvar_join_key(v.get("Chr",""), v.get("Start","0"), v.get("Ref",""), v.get("Alt",""))
        except (ValueError, TypeError):
            continue
        ef = v.get("ExonicFunc.refGene", ".")
        canon = ANNOVAR_TO_CANONICAL.get(ef)
        if canon:
            vn_csq_map[key] = canon
    consequence_ann["VarNova"] = vn_csq_map

    # ── ANNOVAR ──
    if args.annovar:
        print("Loading ANNOVAR annotations ...", flush=True)
        an_rows = load_tsv(args.annovar)
        an_metrics = score_refseq_tool(an_rows, gold, "ANNOVAR", report)
        all_metrics.append(an_metrics)
        an_csq_map = {}
        for v in an_rows:
            try:
                key = clinvar_join_key(v.get("Chr",""), v.get("Start","0"), v.get("Ref",""), v.get("Alt",""))
            except (ValueError, TypeError):
                continue
            ef = v.get("ExonicFunc.refGene", ".")
            canon = ANNOVAR_TO_CANONICAL.get(ef)
            if canon:
                an_csq_map[key] = canon
        consequence_ann["ANNOVAR"] = an_csq_map

    # ── VEP ──
    if args.vep:
        print("Loading VEP annotations ...", flush=True)
        vep_ann = load_vep_annotations(args.vep)
        vep_metrics = score_vep_gene(vep_ann, gold, "VEP", report)
        all_metrics.append(vep_metrics)
        consequence_ann["VEP"] = {k: v["consequence"] for k, v in vep_ann.items() if v["consequence"]}

    # ── SnpEff ──
    if args.snpeff:
        print("Loading SnpEff annotations ...", flush=True)
        se_ann = load_snpeff_annotations(args.snpeff)
        se_metrics = score_snpeff_gene(se_ann, gold, "SnpEff", report)
        all_metrics.append(se_metrics)
        consequence_ann["SnpEff"] = {k: v["consequence"] for k, v in se_ann.items() if v["consequence"]}

    # ── Consequence concordance (all tools) ──
    if consequence_ann:
        csq_rows = score_consequence(gold, consequence_ann, report)
        # Merge consequence metrics into all_metrics
        csq_by_tool = {r["tool"]: r for r in csq_rows}
        for m in all_metrics:
            csq = csq_by_tool.get(m["tool"], {})
            m["consequence_pct"]   = csq.get("consequence_pct")
            m["consequence_n"]     = csq.get("consequence_n")
            m["consequence_denom"] = csq.get("consequence_denom")

    # ── Print report ──
    text = "\n".join(report)
    print("\n" + text)

    report_path = f"{args.out_dir}/accuracy_report.txt"
    with open(report_path, "w") as f:
        f.write(text + "\n")
    print(f"\nReport written to: {report_path}", flush=True)

    # ── Write TSV ──
    tsv_path = args.results_tsv or f"{args.out_dir}/accuracy_results.tsv"
    fields = [
        "Tool", "N_matched",
        "Gene_pct", "Gene_n",
        "Transcript_pct", "Transcript_n",
        "HGVSc_pct", "HGVSc_n",
        "HGVSp_pct", "HGVSp_n", "HGVSp_denom",
        "Consequence_pct", "Consequence_n", "Consequence_denom",
        "Notes",
    ]
    notes_map = {
        "VarNova": "RefSeq-based (hg38_refGene.txt); full HGVS+transcript concordance available",
        "ANNOVAR": "RefSeq-based (hg38_refGene.txt); pairwise reference — not ground truth",
        "VEP":     "Ensembl v115 cache; HGVS/transcript concordance N/A (different transcript system)",
        "SnpEff":  "Ensembl transcripts; HGVS/transcript concordance N/A (different transcript system)",
    }

    def fmt(v):
        if v is None:
            return "N/A"
        if isinstance(v, float):
            return f"{v:.3f}"
        return str(v)

    with open(tsv_path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(fields)
        for m in all_metrics:
            w.writerow([
                m["tool"],
                fmt(m["n_matched"]),
                fmt(m["gene_pct"]),   fmt(m["gene_n"]),
                fmt(m.get("tx_pct")),   fmt(m.get("tx_n")),
                fmt(m.get("hgvsc_pct")), fmt(m.get("hgvsc_n")),
                fmt(m.get("hgvsp_pct")), fmt(m.get("hgvsp_n")), fmt(m.get("hgvsp_denom")),
                fmt(m.get("consequence_pct")), fmt(m.get("consequence_n")), fmt(m.get("consequence_denom")),
                notes_map.get(m["tool"], ""),
            ])

    print(f"Results TSV written to: {tsv_path}", flush=True)

    # ── Summary table ──
    print("\n" + "="*70)
    print("SUMMARY — Gene concordance vs ClinVar gold standard")
    print("="*70)
    print(f"{'Tool':<12} {'Gene %':>8} {'HGVS.c %':>10} {'HGVS.p %':>10} {'Tx %':>8} {'Csq %':>8}")
    print("-"*60)
    for m in all_metrics:
        gene  = f"{m['gene_pct']:.2f}%" if m.get("gene_pct") is not None else "N/A"
        hgvsc = f"{m['hgvsc_pct']:.2f}%" if m.get("hgvsc_pct") is not None else "N/A"
        hgvsp = f"{m['hgvsp_pct']:.2f}%" if m.get("hgvsp_pct") is not None else "N/A"
        tx    = f"{m['tx_pct']:.2f}%" if m.get("tx_pct") is not None else "N/A"
        csq   = f"{m.get('consequence_pct', None):.2f}%" if m.get("consequence_pct") is not None else "N/A"
        print(f"  {m['tool']:<10} {gene:>8} {hgvsc:>10} {hgvsp:>10} {tx:>8} {csq:>8}")


if __name__ == "__main__":
    main()
