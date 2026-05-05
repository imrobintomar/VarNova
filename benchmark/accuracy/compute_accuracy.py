"""
Compute accuracy metrics for each annotation tool against the gold standard.

Metrics:
  1. Gene accuracy        - correct gene symbol vs gold standard
  2. Consequence accuracy - correct consequence class vs gold standard
  3. ClinVar recall       - % pathogenic variants retrieved from ClinVar DB
  4. gnomAD lookup rate   - % variants with a gnomAD AF value (not '.')
  5. Consequence concordance matrix - tools vs tools agreement

Input files (all in benchmark/results/):
  goldstandard.tsv
  varnova_gene.tsv           (VarNova gene output)
  varnova_full/SRR*.tsv      (VarNova table output)
  annovar_gene.variant_function
  annovar_full.hg38_multianno.txt

Output:
  accuracy_report.txt
  accuracy_metrics.csv
  plots/  (PNG charts)
"""

import sys
import csv
import json
from pathlib import Path
from collections import defaultdict, Counter

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns

# ── Paths ─────────────────────────────────────────────────────────────────────

ACCURACY_DIR = Path("/media/drprabudh/m3/varnova/benchmark/accuracy")
RESULTS_DIR  = Path("/media/drprabudh/m3/varnova/benchmark/results")
PLOT_DIR     = ACCURACY_DIR / "plots"
PLOT_DIR.mkdir(parents=True, exist_ok=True)

GS_FILE = ACCURACY_DIR / "goldstandard.tsv"

# ── Consequence normalisation ─────────────────────────────────────────────────

# Map all tool-specific consequence names → canonical class
CONSEQUENCE_NORM = {
    # VarNova
    "frameshift_insertion":         "frameshift",
    "frameshift_deletion":          "frameshift",
    "frameshift_block_substitution":"frameshift",
    "stopgain":                     "stopgain",
    "stoploss":                     "stoploss",
    "startloss":                    "startloss",
    "nonsynonymous_SNV":            "nonsynonymous_SNV",
    "splicing":                     "splicing",
    "synonymous_SNV":               "synonymous_SNV",
    "UTR5":                         "UTR5",
    "UTR3":                         "UTR3",
    "intronic":                     "intronic",
    "ncRNA":                        "ncRNA",
    "upstream":                     "upstream",
    "downstream":                   "downstream",
    "intergenic":                   "intergenic",
    # ANNOVAR synonyms
    "exonic":                       "nonsynonymous_SNV",
    "splicing":                     "splicing",
    "UTR3":                         "UTR3",
    "UTR5":                         "UTR5",
    "intronic":                     "intronic",
    "upstream":                     "upstream",
    "downstream":                   "downstream",
    "intergenic":                   "intergenic",
    "ncRNA_exonic":                 "ncRNA",
    "ncRNA_intronic":               "ncRNA",
    # VEP
    "missense_variant":             "nonsynonymous_SNV",
    "synonymous_variant":           "synonymous_SNV",
    "stop_gained":                  "stopgain",
    "stop_lost":                    "stoploss",
    "start_lost":                   "startloss",
    "splice_donor_variant":         "splicing",
    "splice_acceptor_variant":      "splicing",
    "frameshift_variant":           "frameshift",
    "5_prime_UTR_variant":          "UTR5",
    "3_prime_UTR_variant":          "UTR3",
    "intron_variant":               "intronic",
    "upstream_gene_variant":        "upstream",
    "downstream_gene_variant":      "downstream",
    "intergenic_variant":           "intergenic",
    # SnpEff
    "missense_variant&splice_region_variant": "nonsynonymous_SNV",
    "stop_gained&splice_region_variant":      "stopgain",
}

def norm_consequence(c: str) -> str:
    c = c.strip().lower()
    for k, v in CONSEQUENCE_NORM.items():
        if k.lower() == c:
            return v
    return c  # return as-is if unknown


# ── Load gold standard ─────────────────────────────────────────────────────────

def normalize_indel(chrom: str, start: str, ref: str, alt: str):
    """
    Normalize VCF alleles to ANNOVAR/VarNova convention.
    For deletions (ref > alt): strip shared prefix, return left-trimmed coords.
    For insertions (alt > ref): return (pos, pos, '-', inserted_bases).
    For SNVs: return as-is.
    Returns list of (chrom, start, ref, alt) tuples — one per alt allele.
    """
    pos = int(start)
    ref = ref.upper()
    alt = alt.upper()

    if ref == alt:
        return [(chrom, start, ref, alt)]

    if len(ref) == len(alt):
        # SNV or MNV — keep original
        return [(chrom, start, ref, alt)]

    if len(ref) < len(alt):
        # insertion
        ins = alt[len(ref):]
        return [(chrom, str(pos), "-", ins)]

    # deletion
    del_bases = ref[len(alt):]
    new_start  = pos + len(alt)
    new_end    = new_start + len(del_bases) - 1
    # ANNOVAR style: (start, end, del_bases, -)
    return [
        (chrom, str(new_start), del_bases, "-"),
        # also keep original key as fallback
        (chrom, start, ref, alt),
    ]


def load_gold(path: Path) -> dict:
    """
    Returns {(chrom,start,ref,alt): {gene, consequence, clnsig}}
    Keys are expanded to include both original and normalized forms
    so they match whatever coordinate system the tool uses.
    """
    gs = {}
    with open(path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            truth = {
                "gene":        row["gene_truth"],
                "consequence": row["consequence_truth"],
                "clnsig":      row["clnsig"],
            }
            # original VCF key
            orig_key = (row["chrom"], row["start"], row["ref"], row["alt"])
            gs[orig_key] = truth

            # normalized keys (for tools that left-trim indels)
            for norm_key in normalize_indel(
                row["chrom"], row["start"], row["ref"], row["alt"]
            ):
                if norm_key != orig_key:
                    gs[norm_key] = truth
    return gs


# ── Parsers for each tool output ──────────────────────────────────────────────

def parse_varnova(path: Path) -> dict:
    """Parse VarNova TSV → {(chrom,start,ref,alt): {gene, consequence, ...}}"""
    results = {}
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            key = (row["CHROM"], row["START"], row["REF"], row["ALT"])
            results[key] = {
                "gene":        row.get("GENE", ""),
                "consequence": norm_consequence(row.get("FUNC", "")),
                "clinvar":     row.get("ClinVar", "."),
                "gnomad":      row.get("gnomAD", row.get("gnomAD41_exome", ".")),
            }
    return results


def parse_annovar_gene(variant_func: Path) -> dict:
    """
    Parse ANNOVAR .variant_function
    Format: consequence TAB gene TAB chr TAB start TAB end TAB ref TAB alt TAB [rest]
    """
    results = {}
    with open(variant_func) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 7:
                continue
            consequence = norm_consequence(parts[0])
            gene        = parts[1].split("(")[0].split(";")[0]
            chrom       = parts[2].lstrip("chr")
            start       = parts[3]
            # parts[4] = end (skip)
            ref         = parts[5]
            alt         = parts[6]
            key = (chrom, start, ref, alt)
            results[key] = {"gene": gene, "consequence": consequence}
    return results


def parse_annovar_table(multianno: Path) -> dict:
    """Parse ANNOVAR .hg38_multianno.txt → {(chrom,start,ref,alt): {gene, consequence, ...}}"""
    results = {}
    with open(multianno) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            chrom = row.get("Chr", "").lstrip("chr")
            start = row.get("Start", "")
            ref   = row.get("Ref", "")
            alt   = row.get("Alt", "")
            key   = (chrom, start, ref, alt)

            gene = row.get("Gene.refGene", "")
            func = row.get("Func.refGene", "")
            exf  = row.get("ExonicFunc.refGene", "")

            # map ANNOVAR exonic function to canonical consequence
            exf_map = {
                "nonsynonymous SNV":        "nonsynonymous_SNV",
                "synonymous SNV":           "synonymous_SNV",
                "stopgain":                 "stopgain",
                "stoploss":                 "stoploss",
                "frameshift insertion":     "frameshift",
                "frameshift deletion":      "frameshift",
                "nonframeshift insertion":  "nonsynonymous_SNV",
                "nonframeshift deletion":   "nonsynonymous_SNV",
                "unknown":                  "unknown",
            }
            if exf and exf not in (".", ""):
                cons = exf_map.get(exf.strip(), norm_consequence(exf))
            else:
                cons = norm_consequence(func)

            # ClinVar: look for CLNSIG column (ANNOVAR puts it as clinvar_YYYYMMDD_CLNSIG)
            clinvar = "."
            for col in row:
                if "CLNSIG" in col or "clnsig" in col.lower():
                    clinvar = row[col]
                    break

            # gnomAD: look for AF column
            gnomad = "."
            for col in row:
                if "gnomad" in col.lower() and col.endswith("AF"):
                    gnomad = row[col]
                    break

            results[key] = {
                "gene":        gene,
                "consequence": cons,
                "clinvar":     clinvar,
                "gnomad":      gnomad,
            }
    return results


def parse_snpeff(vcf_out: Path) -> dict:
    """
    Parse SnpEff annotated VCF.
    SnpEff adds ANN field: Allele|Effect|Impact|GeneName|GeneID|...
    """
    results = {}
    with open(vcf_out) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 8:
                continue
            chrom = parts[0].lstrip("chr")
            start = parts[1]
            ref   = parts[3]
            alt   = parts[4].split(",")[0]
            info  = parts[7]

            gene, cons = "", "unknown"
            for field in info.split(";"):
                if field.startswith("ANN="):
                    # take first annotation (highest impact)
                    ann = field[4:].split(",")[0].split("|")
                    if len(ann) >= 4:
                        cons = norm_consequence(ann[1].split("&")[0])
                        gene = ann[3]  # GeneName
                    break

            key = (chrom, start, ref, alt)
            results[key] = {"gene": gene, "consequence": cons}
    return results


def parse_vep(vcf_out: Path) -> dict:
    """
    Parse VEP annotated VCF.
    Handles CSQ field from gene annotation + plugin fields
    (gnomAD AF, ClinVar CLNSIG, dbNSFP scores).
    """
    results = {}
    csq_fields = []

    with open(vcf_out) as f:
        for line in f:
            line = line.rstrip("\n")

            # parse CSQ format from header
            if line.startswith("##INFO=<ID=CSQ"):
                try:
                    fmt = line.split("Format: ")[1].rstrip('">').split("|")
                    csq_fields = fmt
                except IndexError:
                    pass
                continue

            # skip all header and empty lines
            if line.startswith("#") or not line.strip():
                continue

            parts = line.split("\t")
            # guard: need at least CHROM POS ID REF ALT QUAL FILTER INFO
            if len(parts) < 8:
                continue

            chrom = parts[0].lstrip("chr")
            start = parts[1]
            ref   = parts[3]
            alt   = parts[4].split(",")[0]
            info  = parts[7]

            gene, cons = "", "unknown"
            gnomad, clinvar, dbnsfp = ".", ".", "."

            for field in info.split(";"):
                # ── CSQ: gene + consequence ───────────────────────────────────
                if field.startswith("CSQ=") and csq_fields:
                    # pick first annotation (canonical transcript / highest impact)
                    first_ann = field[4:].split(",")[0].split("|")
                    if len(first_ann) >= len(csq_fields):
                        d = dict(zip(csq_fields, first_ann))
                        gene = d.get("SYMBOL", "")
                        cons = norm_consequence(
                            d.get("Consequence", "").split("&")[0])

                # ── gnomAD custom ──────────────────────────────────────────────
                elif field.startswith("gnomAD_genome_AF="):
                    gnomad = field.split("=", 1)[1]

                # ── ClinVar custom ────────────────────────────────────────────
                elif field.startswith("ClinVar_CLNSIG="):
                    clinvar = field.split("=", 1)[1]

                # ── dbNSFP plugin (CADD_phred, REVEL_score etc.) ──────────────
                elif field.startswith("dbNSFP_CADD_phred="):
                    dbnsfp = field.split("=", 1)[1]

            key = (chrom, start, ref, alt)
            results[key] = {
                "gene":        gene,
                "consequence": cons,
                "gnomad":      gnomad,
                "clinvar":     clinvar,
                "dbnsfp":      dbnsfp,
            }
    return results


# ── Accuracy metrics ──────────────────────────────────────────────────────────

def compute_metrics(tool_name: str, tool_results: dict, gold: dict) -> dict:
    total_gold = len(gold)
    found = 0
    gene_correct = 0
    cons_correct = 0
    clinvar_hits = 0
    gnomad_found = 0

    for key, truth in gold.items():
        pred = tool_results.get(key)
        if pred is None:
            continue
        found += 1

        # gene accuracy
        pred_gene = pred.get("gene", "").upper().split(";")[0].split("(")[0].strip()
        true_gene = truth["gene"].upper().strip()
        if pred_gene == true_gene:
            gene_correct += 1

        # consequence accuracy
        pred_cons = pred.get("consequence", "")
        true_cons = truth["consequence"]
        if pred_cons == true_cons:
            cons_correct += 1

        # ClinVar recall (did the tool retrieve a ClinVar value?)
        cv = pred.get("clinvar", ".")
        if cv and cv not in (".", "N/A", ""):
            clinvar_hits += 1

        # gnomAD lookup rate
        gn = pred.get("gnomad", ".")
        if gn and gn not in (".", "N/A", ""):
            gnomad_found += 1

    recall        = found          / total_gold * 100 if total_gold else 0
    gene_acc      = gene_correct   / found       * 100 if found else 0
    cons_acc      = cons_correct   / found       * 100 if found else 0
    clinvar_rate  = clinvar_hits   / found       * 100 if found else 0
    gnomad_rate   = gnomad_found   / found       * 100 if found else 0

    return {
        "tool":            tool_name,
        "total_gold":      total_gold,
        "variants_found":  found,
        "recall_%":        round(recall,       2),
        "gene_accuracy_%": round(gene_acc,     2),
        "cons_accuracy_%": round(cons_acc,     2),
        "clinvar_rate_%":  round(clinvar_rate, 2),
        "gnomad_rate_%":   round(gnomad_rate,  2),
    }


# ── Concordance between tools ─────────────────────────────────────────────────

def concordance_matrix(tools: dict) -> pd.DataFrame:
    """
    For each pair of tools, compute % of variants where consequence agrees.
    """
    tool_names = list(tools.keys())
    n = len(tool_names)
    mat = np.zeros((n, n))

    # collect all variant keys seen by at least one tool
    all_keys = set()
    for results in tools.values():
        all_keys.update(results.keys())

    for i, t1 in enumerate(tool_names):
        for j, t2 in enumerate(tool_names):
            shared = [k for k in all_keys
                      if k in tools[t1] and k in tools[t2]]
            if not shared:
                mat[i][j] = 0
                continue
            agree = sum(
                1 for k in shared
                if tools[t1][k].get("consequence") == tools[t2][k].get("consequence")
            )
            mat[i][j] = agree / len(shared) * 100

    return pd.DataFrame(mat, index=tool_names, columns=tool_names)


# ── Plot functions ─────────────────────────────────────────────────────────────

def plot_accuracy_bars(metrics_list: list, out_path: Path):
    df = pd.DataFrame(metrics_list)
    df = df[df["variants_found"] > 0]

    metrics = ["recall_%", "gene_accuracy_%", "cons_accuracy_%",
               "clinvar_rate_%", "gnomad_rate_%"]
    labels  = ["Variant Recall", "Gene Accuracy", "Consequence\nAccuracy",
               "ClinVar\nRetrieval", "gnomAD\nLookup Rate"]

    x     = np.arange(len(metrics))
    width = 0.8 / len(df)
    colors = plt.cm.Set2(np.linspace(0, 1, len(df)))

    fig, ax = plt.subplots(figsize=(12, 6))

    for idx, (_, row) in enumerate(df.iterrows()):
        vals = [row[m] for m in metrics]
        bars = ax.bar(x + idx * width - 0.4 + width / 2,
                      vals, width, label=row["tool"],
                      color=colors[idx], alpha=0.85, edgecolor="white")
        for bar, val in zip(bars, vals):
            if val > 3:
                ax.text(bar.get_x() + bar.get_width() / 2,
                        bar.get_height() + 0.5,
                        f"{val:.1f}%", ha="center", va="bottom",
                        fontsize=7, fontweight="bold")

    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=10)
    ax.set_ylabel("Accuracy (%)", fontsize=11)
    ax.set_ylim(0, 110)
    ax.set_title("Annotation Accuracy vs ClinVar Gold Standard",
                 fontsize=13, fontweight="bold")
    ax.legend(loc="lower right", fontsize=9)
    ax.axhline(100, color="gray", linestyle="--", alpha=0.4)
    ax.grid(axis="y", alpha=0.3)
    plt.tight_layout()
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {out_path}")


def plot_concordance_heatmap(mat: pd.DataFrame, out_path: Path):
    fig, ax = plt.subplots(figsize=(8, 6))
    sns.heatmap(mat, annot=True, fmt=".1f", cmap="YlGn",
                vmin=0, vmax=100, ax=ax,
                cbar_kws={"label": "Consequence Agreement (%)"},
                linewidths=0.5, linecolor="white")
    ax.set_title("Tool Concordance — Consequence Annotation Agreement (%)",
                 fontsize=12, fontweight="bold")
    plt.tight_layout()
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {out_path}")


def plot_consequence_distribution(tools: dict, gold: dict, out_path: Path):
    """Compare consequence distribution between tools and gold standard."""
    fig, axes = plt.subplots(1, len(tools) + 1,
                             figsize=(4 * (len(tools) + 1), 5), sharey=True)

    classes = ["frameshift", "stopgain", "nonsynonymous_SNV",
               "splicing", "synonymous_SNV", "UTR5", "UTR3",
               "intronic", "intergenic", "other"]

    def get_dist(results):
        counts = Counter()
        for v in results.values():
            c = v.get("consequence", "unknown")
            if c in classes:
                counts[c] += 1
            else:
                counts["other"] += 1
        total = sum(counts.values()) or 1
        return [counts[c] / total * 100 for c in classes]

    # gold standard distribution
    gold_dist_vals = []
    gold_counts = Counter(v["consequence"] for v in gold.values())
    for c in classes:
        gold_dist_vals.append(gold_counts.get(c, 0))

    colors = plt.cm.tab10(np.linspace(0, 1, len(classes)))
    y = np.arange(len(classes))

    # plot gold standard
    axes[0].barh(y, gold_dist_vals, color=colors, alpha=0.8)
    axes[0].set_title("Gold Standard\n(ClinVar)", fontsize=9, fontweight="bold")
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(classes, fontsize=8)
    axes[0].set_xlabel("Count", fontsize=8)

    # plot each tool
    for ax, (tool_name, results) in zip(axes[1:], tools.items()):
        dist = get_dist(results)
        ax.barh(y, dist, color=colors, alpha=0.8)
        ax.set_title(tool_name, fontsize=9, fontweight="bold")
        ax.set_xlabel("% variants", fontsize=8)

    plt.suptitle("Consequence Distribution Comparison", fontsize=12,
                 fontweight="bold", y=1.02)
    plt.tight_layout()
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {out_path}")


# ── Main ───────────────────────────────────────────────────────────────────────

def main():
    print("Loading gold standard...", flush=True)
    gold = load_gold(GS_FILE)
    print(f"  {len(gold)} gold standard variants", flush=True)

    # ── Load tool outputs (skip if file missing) ──────────────────────────────
    tools_results   = {}   # name → {key: {gene, consequence, ...}}
    metrics_list    = []

    # VarNova gene
    vn_gene = RESULTS_DIR / "varnova_gene.tsv"
    if vn_gene.exists():
        print("Parsing VarNova gene output...", flush=True)
        tools_results["VarNova_gene"] = parse_varnova(vn_gene)

    # VarNova full (first annotated tsv found)
    vn_full = next(RESULTS_DIR.glob("SRR*.annotated.tsv"), None) or \
              next(RESULTS_DIR.glob("varnova_full*.tsv"), None)
    if vn_full:
        print(f"Parsing VarNova full: {vn_full.name}...", flush=True)
        tools_results["VarNova_full"] = parse_varnova(vn_full)

    # ANNOVAR gene
    av_gene = RESULTS_DIR / "annovar_gene.variant_function"
    if av_gene.exists():
        print("Parsing ANNOVAR gene output...", flush=True)
        tools_results["ANNOVAR_gene"] = parse_annovar_gene(av_gene)

    # ANNOVAR full
    av_full = next(RESULTS_DIR.glob("annovar_full*.hg38_multianno.txt"), None)
    if av_full:
        print(f"Parsing ANNOVAR full: {av_full.name}...", flush=True)
        tools_results["ANNOVAR_full"] = parse_annovar_table(av_full)

    # SnpEff
    snpeff_out = RESULTS_DIR / "snpeff_out.vcf"
    if snpeff_out.exists():
        print("Parsing SnpEff output...", flush=True)
        tools_results["SnpEff"] = parse_snpeff(snpeff_out)

    # VEP
    vep_out = RESULTS_DIR / "vep_out.vcf"
    if vep_out.exists():
        print("Parsing VEP output...", flush=True)
        tools_results["VEP"] = parse_vep(vep_out)

    if not tools_results:
        print("ERROR: no tool output files found in", RESULTS_DIR)
        print("Run benchmark.sh first, then re-run this script.")
        sys.exit(1)

    # ── Compute accuracy metrics ──────────────────────────────────────────────
    print("\nComputing accuracy metrics...", flush=True)
    for name, results in tools_results.items():
        m = compute_metrics(name, results, gold)
        metrics_list.append(m)
        print(f"\n  {name}:")
        for k, v in m.items():
            if k != "tool":
                print(f"    {k:25s}: {v}")

    # ── Concordance matrix ────────────────────────────────────────────────────
    print("\nComputing concordance matrix...", flush=True)
    conc_mat = concordance_matrix(tools_results)

    # ── Save metrics CSV ──────────────────────────────────────────────────────
    metrics_csv = ACCURACY_DIR / "accuracy_metrics.csv"
    pd.DataFrame(metrics_list).to_csv(metrics_csv, index=False)
    print(f"\nAccuracy metrics saved: {metrics_csv}")

    conc_csv = ACCURACY_DIR / "concordance_matrix.csv"
    conc_mat.to_csv(conc_csv)
    print(f"Concordance matrix saved: {conc_csv}")

    # ── Plots ──────────────────────────────────────────────────────────────────
    print("\nGenerating plots...", flush=True)

    plot_accuracy_bars(
        metrics_list,
        PLOT_DIR / "accuracy_bars.png"
    )
    plot_concordance_heatmap(
        conc_mat,
        PLOT_DIR / "concordance_heatmap.png"
    )
    plot_consequence_distribution(
        tools_results, gold,
        PLOT_DIR / "consequence_distribution.png"
    )

    # ── Print final summary table ─────────────────────────────────────────────
    df = pd.DataFrame(metrics_list).set_index("tool")
    print("\n" + "="*70)
    print("ACCURACY SUMMARY")
    print("="*70)
    print(df.to_string())
    print("="*70)
    print(f"\nPlots saved to: {PLOT_DIR}")


if __name__ == "__main__":
    main()
