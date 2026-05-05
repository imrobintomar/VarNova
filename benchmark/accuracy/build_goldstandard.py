"""
Build a gold standard variant set from ClinVar for accuracy benchmarking.

Gold standard = ClinVar variants that:
  - Are Pathogenic or Likely_pathogenic (review status >= 1 star)
  - Exist in the test VCF (so we can measure recall)
  - Have a known gene (GENEINFO present)

Outputs:
  goldstandard.tsv  - variants with known truth labels
  test_subset.vcf   - subset of test VCF containing gold standard variants
"""

import sys
import csv
from pathlib import Path

CLINVAR  = "/media/drprabudh/m1/annovar/hg38_humandb/hg38_clinvar_20240416.txt"
TEST_VCF = "/media/drprabudh/m3/varnova/testVCF/SRR36790057.vcf"
OUT_DIR  = Path("/media/drprabudh/m3/varnova/benchmark/accuracy")
OUT_DIR.mkdir(parents=True, exist_ok=True)

# ── Consequence mapping: ClinVar MC field → standard class ────────────────────

MC_MAP = {
    "frameshift_variant":              "frameshift",
    "stop_gained":                     "stopgain",
    "stop_lost":                       "stoploss",
    "start_lost":                      "startloss",
    "missense_variant":                "nonsynonymous_SNV",
    "synonymous_variant":              "synonymous_SNV",
    "splice_donor_variant":            "splicing",
    "splice_acceptor_variant":         "splicing",
    "splice_region_variant":           "splicing",
    "5_prime_UTR_variant":             "UTR5",
    "3_prime_UTR_variant":             "UTR3",
    "intron_variant":                  "intronic",
    "upstream_gene_variant":           "upstream",
    "downstream_gene_variant":         "downstream",
    "intergenic_variant":              "intergenic",
}

PATHOGENIC_SIGS = {
    "Pathogenic", "Likely_pathogenic",
    "Pathogenic/Likely_pathogenic",
}

REVIEW_PASS = {
    "criteria_provided,_multiple_submitters,_no_conflicts",
    "criteria_provided,_single_submitter",
    "reviewed_by_expert_panel",
    "practice_guideline",
}

# ── Load test VCF variants ────────────────────────────────────────────────────

print("Loading test VCF variants...", flush=True)
vcf_variants = set()
with open(TEST_VCF) as f:
    for line in f:
        if line.startswith("#"):
            continue
        parts = line.split("\t")
        chrom = parts[0].lstrip("chr")
        pos   = parts[1]
        ref   = parts[3].upper()
        alt   = parts[4].split(",")[0].upper()
        vcf_variants.add((chrom, pos, ref, alt))

print(f"  {len(vcf_variants):,} variants in test VCF", flush=True)

# ── Load ClinVar, keep pathogenic variants that overlap test VCF ──────────────

print("Scanning ClinVar for gold standard variants...", flush=True)

gold = []
seen = set()

with open(CLINVAR) as f:
    reader = csv.DictReader(f, delimiter="\t")
    for row in reader:
        sig      = row.get("CLNSIG", "")
        review   = row.get("CLNREVSTAT", "").replace(" ", "_")
        mc_field = row.get("MC", "")
        geneinfo = row.get("GENEINFO", "")
        chrom    = row["#Chr"].lstrip("chr")
        start    = row["Start"]
        ref      = row["Ref"].upper()
        alt      = row["Alt"].upper()

        # filter: pathogenic + reviewed
        if sig not in PATHOGENIC_SIGS:
            continue
        if review not in REVIEW_PASS:
            continue
        if not geneinfo:
            continue

        # must overlap test VCF
        key = (chrom, start, ref, alt)
        if key not in vcf_variants:
            continue
        if key in seen:
            continue
        seen.add(key)

        # parse gene from GENEINFO (format: GENE:ID)
        gene = geneinfo.split(":")[0].split("|")[0]

        # parse consequence from MC field (format: SO:0001587|stop_gained)
        truth_consequence = "unknown"
        if mc_field:
            for part in mc_field.split(","):
                so_term = part.split("|")[-1] if "|" in part else part
                if so_term in MC_MAP:
                    truth_consequence = MC_MAP[so_term]
                    break

        gold.append({
            "chrom":            chrom,
            "start":            start,
            "end":              row["End"],
            "ref":              ref,
            "alt":              alt,
            "gene_truth":       gene,
            "consequence_truth":truth_consequence,
            "clnsig":           sig,
            "clnrevstat":       review,
            "clndn":            row.get("CLNDN", ""),
        })

print(f"  {len(gold):,} gold standard variants found in test VCF", flush=True)

# ── Write gold standard TSV ───────────────────────────────────────────────────

gs_path = OUT_DIR / "goldstandard.tsv"
with open(gs_path, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=gold[0].keys(), delimiter="\t")
    writer.writeheader()
    writer.writerows(gold)

print(f"  Written: {gs_path}", flush=True)

# ── Summary ───────────────────────────────────────────────────────────────────

from collections import Counter
sigs  = Counter(v["clnsig"]              for v in gold)
conss = Counter(v["consequence_truth"]   for v in gold)

print("\nGold standard breakdown:")
print("  Significance:")
for k, v in sigs.most_common():
    print(f"    {k}: {v}")
print("  Consequence:")
for k, v in conss.most_common():
    print(f"    {k}: {v}")

print(f"\nGold standard ready: {len(gold)} variants")
print(f"File: {gs_path}")
