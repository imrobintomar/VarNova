#!/usr/bin/env python3
"""
Generate publication-ready manuscript tables and figure CSVs from benchmark results.

Reads all four benchmark result directories and produces:

  Manuscript tables (TSV):
    table1_performance.tsv       — Tool comparison (Table 1)
    table2_scalability.tsv       — VarNova scalability (Table 2)
    table3_clinvar.tsv           — ClinVar concordance (Table 3)
    table4_giab.tsv              — GIAB robustness (Table 4)

  Figure data (CSV):
    figure1_performance.csv      — Figure 1: bar chart data
    figure2_scalability.csv      — Figure 2: line chart data (dataset size + threads)
    figure3_clinvar.csv          — Figure 3: concordance bar chart
    figure4_giab.csv             — Figure 4: per-sample heatmap data

  Summary:
    statistics.txt               — All key numbers in one place
    software_versions.txt        — Consolidated software version table

Usage:
    python3 benchmark/tables/generate_tables.py \
        --results-dir benchmark/results/ \
        --out-dir benchmark/manuscript_tables/

The script finds the most recent run of each benchmark type automatically.
Override with explicit paths if needed.
"""

import argparse
import csv
import json
import os
import re
import sys
from pathlib import Path
from datetime import datetime


def find_latest(results_dir: Path, prefix: str) -> Path | None:
    """Find the most recently created results directory matching prefix_*."""
    candidates = sorted(
        [d for d in results_dir.iterdir()
         if d.is_dir() and d.name.startswith(prefix + "_")],
        reverse=True
    )
    return candidates[0] if candidates else None


def read_tsv(path: Path) -> list[dict]:
    if not path or not path.exists():
        return []
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def read_json(path: Path) -> dict:
    if not path or not path.exists():
        return {}
    return json.loads(path.read_text())


def fmt(v, digits=3, suffix=""):
    """Format a numeric string to fixed decimal places."""
    try:
        return f"{float(v):.{digits}f}{suffix}"
    except (ValueError, TypeError):
        return str(v) if v else "."


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str] | None = None):
    if not rows:
        path.write_text("")
        return
    fieldnames = fieldnames or list(rows[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"  Written: {path}")


def write_csv(path: Path, rows: list[dict], fieldnames: list[str] | None = None):
    if not rows:
        path.write_text("")
        return
    fieldnames = fieldnames or list(rows[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)
    print(f"  Written: {path}")


# ── Table 1 & Figure 1: Performance comparison ────────────────────────────────

def build_table1(perf_dir: Path, out_dir: Path):
    summary = perf_dir / "performance_summary.tsv" if perf_dir else None
    rows_in = read_tsv(summary)
    if not rows_in:
        print("  [Table 1] No performance_summary.tsv found — skipping")
        return

    varnova_wall = next(
        (float(r["Wall_mean_sec"]) for r in rows_in if r["Tool"] == "VarNova"), 1.0
    )

    table_rows = []
    for r in rows_in:
        tool = r["Tool"]
        wall = float(r["Wall_mean_sec"])
        wall_sd = float(r["Wall_sd_sec"])
        ram = r.get("PeakRAM_mean_MB", ".")
        vps = r.get("Var_per_sec", ".")
        speedup = f"{wall / varnova_wall:.1f}x" if tool != "VarNova" else "1.0x (reference)"
        table_rows.append({
            "Tool": tool,
            "N_variants": r.get("Variants", "."),
            "Wall_time_mean_s": fmt(wall, 2),
            "Wall_time_SD_s": fmt(wall_sd, 3),
            "Throughput_var_per_s": vps,
            "Peak_RAM_MB": fmt(ram, 0),
            "Speedup_vs_VarNova": speedup,
            "Threads": "24",
            "Mode": "Gene annotation only",
        })

    write_tsv(out_dir / "table1_performance.tsv", table_rows)

    # Figure 1 CSV — bar chart: tool vs wall time with SD
    fig_rows = [
        {"Tool": r["Tool"], "Wall_mean_s": r["Wall_time_mean_s"],
         "Wall_sd_s": r["Wall_time_SD_s"], "Throughput_vps": r["Throughput_var_per_s"],
         "Peak_RAM_MB": r["Peak_RAM_MB"]}
        for r in table_rows
    ]
    write_csv(out_dir / "figure1_performance.csv", fig_rows)


# ── Table 2 & Figure 2: Scalability ───────────────────────────────────────────

def build_table2(scale_dir: Path, out_dir: Path):
    size_tsv = scale_dir / "scalability.tsv" if scale_dir else None
    thread_tsv = scale_dir / "thread_scaling.tsv" if scale_dir else None

    size_rows = read_tsv(size_tsv)
    thread_rows = read_tsv(thread_tsv)

    table_rows = []
    for r in size_rows:
        table_rows.append({
            "Dataset": r.get("Dataset", "."),
            "Variants": r.get("Variants", "."),
            "Wall_mean_s": fmt(r.get("Wall_mean_sec", "."), 2),
            "Wall_SD_s": fmt(r.get("Wall_sd_sec", "."), 3),
            "Throughput_mean_vps": r.get("Throughput_mean_vps", "."),
            "Throughput_SD_vps": r.get("Throughput_sd_vps", "."),
            "Peak_RAM_mean_MB": r.get("PeakRAM_mean_MB", "."),
            "Threads": "24",
        })

    if table_rows:
        write_tsv(out_dir / "table2_scalability.tsv", table_rows)

    # Figure 2a: dataset-size scaling
    fig2a = [
        {"Dataset": r["Dataset"], "Variants": r["Variants"],
         "Wall_mean_s": r["Wall_mean_s"], "Throughput_vps": r["Throughput_mean_vps"]}
        for r in table_rows
    ]
    write_csv(out_dir / "figure2a_size_scaling.csv", fig2a)

    # Figure 2b: thread scaling
    if thread_rows:
        fig2b = [
            {"Threads": r.get("Threads", "."),
             "Wall_mean_s": fmt(r.get("Wall_mean_sec", "."), 3),
             "Throughput_vps": r.get("Throughput_mean_vps", "."),
             "Speedup": r.get("Speedup", "."),
             "Efficiency_pct": r.get("Efficiency_pct", ".")}
            for r in thread_rows
        ]
        write_csv(out_dir / "figure2b_thread_scaling.csv", fig2b)


# ── Table 3 & Figure 3: ClinVar concordance ───────────────────────────────────

def build_table3(clinvar_dir: Path, out_dir: Path):
    tsv = clinvar_dir / "clinvar_results.tsv" if clinvar_dir else None
    rows_in = read_tsv(tsv)
    if not rows_in:
        print("  [Table 3] No clinvar_results.tsv found — skipping")
        return

    table_rows = []
    for r in rows_in:
        table_rows.append({
            "Metric": r.get("Metric", "."),
            "Concordance_pct": r.get("Value", "."),
            "Numerator": r.get("Numerator", "."),
            "Denominator": r.get("Denominator", "."),
            "Terminology": "reference concordance",
            "Note": r.get("Note", "."),
        })

    write_tsv(out_dir / "table3_clinvar.tsv", table_rows)

    fig_rows = [
        {"Metric": r["Metric"], "Concordance_pct": r["Concordance_pct"]}
        for r in table_rows
    ]
    write_csv(out_dir / "figure3_clinvar.csv", fig_rows)


# ── Table 4 & Figure 4: GIAB robustness ──────────────────────────────────────

def build_table4(giab_dir: Path, out_dir: Path):
    tsv = giab_dir / "giab_results.tsv" if giab_dir else None
    rows_in = read_tsv(tsv)
    if not rows_in:
        print("  [Table 4] No giab_results.tsv found — skipping")
        return

    table_rows = []
    for r in rows_in:
        table_rows.append({
            "Sample": r.get("Sample", "."),
            "Variants": r.get("Variants", "."),
            "VarNova_wall_s": r.get("VarNova_wall_sec", "."),
            "Func_concordance_pct": r.get("Func_concordance_pct", "."),
            "Gene_concordance_pct": r.get("Gene_concordance_pct", "."),
            "ExonicFunc_concordance_pct": r.get("ExonicFunc_concordance_pct", "."),
            "HGVS_c_concordance_pct": r.get("AAChange_concordance_pct", "."),
            "Terminology": "reference concordance vs ANNOVAR",
        })

    write_tsv(out_dir / "table4_giab.tsv", table_rows)

    per_sample = [r for r in table_rows if r["Sample"] not in ("Mean", "SD")]
    fig_rows = [
        {"Sample": r["Sample"],
         "Func_pct": r["Func_concordance_pct"],
         "Gene_pct": r["Gene_concordance_pct"],
         "ExonicFunc_pct": r["ExonicFunc_concordance_pct"],
         "HGVS_c_pct": r["HGVS_c_concordance_pct"]}
        for r in per_sample
    ]
    write_csv(out_dir / "figure4_giab.csv", fig_rows)


# ── statistics.txt ────────────────────────────────────────────────────────────

def build_statistics(perf_dir, scale_dir, clinvar_dir, giab_dir, out_dir: Path):
    lines = [
        "VarNova Benchmark — Key Statistics",
        "=" * 60,
        f"Generated: {datetime.utcnow().strftime('%Y-%m-%d %H:%M UTC')}",
        "",
    ]

    # Performance
    if perf_dir:
        rows = read_tsv(perf_dir / "performance_summary.tsv")
        lines.append("Benchmark 1 — Computational Performance")
        lines.append("-" * 40)
        for r in rows:
            lines.append(
                f"  {r.get('Tool',''):<12} "
                f"wall={r.get('Wall_mean_sec','.')}±{r.get('Wall_sd_sec','.')}s  "
                f"RAM={r.get('PeakRAM_mean_MB','.')}MB  "
                f"var/s={r.get('Var_per_sec','.')}  "
                f"speedup={r.get('Speedup_vs_VarNova','.')}"
            )
        lines.append("")

    # Scalability
    if scale_dir:
        rows = read_tsv(scale_dir / "scalability.tsv")
        lines.append("Benchmark 2 — VarNova Scalability")
        lines.append("-" * 40)
        for r in rows:
            lines.append(
                f"  {r.get('Dataset',''):<8} "
                f"{int(r.get('Variants',0)):>12,} variants  "
                f"wall={r.get('Wall_mean_sec','.')}±{r.get('Wall_sd_sec','.')}s  "
                f"var/s={r.get('Throughput_mean_vps','.')}"
            )
        lines.append("")

    # ClinVar
    if clinvar_dir:
        rows = read_tsv(clinvar_dir / "clinvar_results.tsv")
        lines.append("Benchmark 3 — ClinVar Biological Validation")
        lines.append("-" * 40)
        for r in rows:
            lines.append(f"  {r.get('Metric',''):<50} {r.get('Value','.')}%")
        lines.append("")

    # GIAB
    if giab_dir:
        rows = read_tsv(giab_dir / "giab_results.tsv")
        lines.append("Benchmark 4 — GIAB Robustness")
        lines.append("-" * 40)
        for r in rows:
            lines.append(
                f"  {r.get('Sample',''):<8}  "
                f"Func={r.get('Func_concordance_pct','.')}%  "
                f"Gene={r.get('Gene_concordance_pct','.')}%  "
                f"ExonicFunc={r.get('ExonicFunc_concordance_pct','.')}%  "
                f"HGVS.c={r.get('AAChange_concordance_pct','.')}%"
            )
        lines.append("")

    text = "\n".join(lines)
    (out_dir / "statistics.txt").write_text(text)
    print(f"  Written: {out_dir / 'statistics.txt'}")
    print(text)


# ── software_versions.txt ─────────────────────────────────────────────────────

def build_versions(results_dir: Path, out_dir: Path):
    # Find any metadata JSON across all results dirs
    metas = sorted(results_dir.rglob("benchmark_metadata.json"), reverse=True)
    if not metas:
        return
    meta = read_json(metas[0])
    sv = meta.get("software_versions", {})
    sys_info = meta.get("system", {})

    lines = [
        "Software Versions",
        "=" * 40,
        f"VarNova : {sv.get('varnova','.')}",
        f"ANNOVAR : {sv.get('annovar','.')}",
        f"VEP     : {sv.get('vep','.')}",
        f"SnpEff  : {sv.get('snpeff','.')}",
        f"Rust    : {sv.get('rust','.')}",
        f"Perl    : {sv.get('perl','.')}",
        f"Java    : {sv.get('java','.')}",
        f"Python  : {sv.get('python_version', sys_info.get('python_version','.'))}",
        "",
        "Hardware",
        "=" * 40,
        f"CPU     : {sys_info.get('cpu_model','.')}",
        f"Cores   : {sys_info.get('cpu_cores','.')}",
        f"RAM     : {sys_info.get('ram_gb','.')} GB",
        f"OS      : {sys_info.get('os','.')}",
        f"Kernel  : {sys_info.get('kernel','.')}",
    ]
    text = "\n".join(lines)
    (out_dir / "software_versions.txt").write_text(text)
    print(f"  Written: {out_dir / 'software_versions.txt'}")


# ── main ──────────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results-dir", default="benchmark/results",
                    help="Directory containing benchmark result subdirs")
    ap.add_argument("--out-dir", default="benchmark/manuscript_tables")
    ap.add_argument("--perf-dir",     help="Override: performance results dir")
    ap.add_argument("--scale-dir",    help="Override: scalability results dir")
    ap.add_argument("--clinvar-dir",  help="Override: clinvar results dir")
    ap.add_argument("--giab-dir",     help="Override: giab results dir")
    args = ap.parse_args()

    results_dir = Path(args.results_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    perf_dir    = Path(args.perf_dir)   if args.perf_dir   else find_latest(results_dir, "performance")
    scale_dir   = Path(args.scale_dir)  if args.scale_dir  else find_latest(results_dir, "scalability")
    clinvar_dir = Path(args.clinvar_dir) if args.clinvar_dir else find_latest(results_dir, "clinvar")
    giab_dir    = Path(args.giab_dir)   if args.giab_dir   else find_latest(results_dir, "giab")

    print(f"Performance  : {perf_dir or 'not found'}")
    print(f"Scalability  : {scale_dir or 'not found'}")
    print(f"ClinVar      : {clinvar_dir or 'not found'}")
    print(f"GIAB         : {giab_dir or 'not found'}")
    print(f"Output       : {out_dir}")
    print()

    print("Generating Table 1 (Performance) ...")
    build_table1(perf_dir, out_dir)

    print("Generating Table 2 (Scalability) ...")
    build_table2(scale_dir, out_dir)

    print("Generating Table 3 (ClinVar) ...")
    build_table3(clinvar_dir, out_dir)

    print("Generating Table 4 (GIAB) ...")
    build_table4(giab_dir, out_dir)

    print("Generating statistics.txt ...")
    build_statistics(perf_dir, scale_dir, clinvar_dir, giab_dir, out_dir)

    print("Generating software_versions.txt ...")
    build_versions(results_dir, out_dir)

    print(f"\nAll outputs written to: {out_dir}")


if __name__ == "__main__":
    main()
