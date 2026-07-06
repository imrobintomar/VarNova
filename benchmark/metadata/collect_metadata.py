#!/usr/bin/env python3
"""
Collect benchmark metadata and write benchmark_metadata.json.

Captures: date, hostname, CPU model, RAM, OS, kernel, compiler versions,
software versions (VarNova, ANNOVAR, VEP, SnpEff), thread count, dataset,
git commit hash.

All benchmark scripts call this at the start of each run so every result
directory contains a complete provenance record.
"""

import argparse
import json
import os
import platform
import re
import shutil
import socket
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path


def run(cmd, **kw):
    try:
        out = subprocess.check_output(cmd, stderr=subprocess.DEVNULL,
                                      text=True, **kw)
        return out.strip()
    except Exception:
        return "."


def cpu_model():
    try:
        with open("/proc/cpuinfo") as f:
            for line in f:
                if line.startswith("model name"):
                    return line.split(":", 1)[1].strip()
    except Exception:
        pass
    return run(["sysctl", "-n", "machdep.cpu.brand_string"])


def total_ram_gb():
    try:
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemTotal"):
                    kb = int(line.split()[1])
                    return round(kb / 1024 / 1024, 1)
    except Exception:
        pass
    return "."


def n_cpu_cores():
    try:
        return os.cpu_count()
    except Exception:
        return "."


def varnova_version(repo_root):
    binary = Path(repo_root) / "target" / "release" / "varnova"
    if binary.exists():
        v = run([str(binary), "--version"])
        return v if v != "." else "built (version unknown)"
    return "not built"


def annovar_version(annovar_dir):
    pl = Path(annovar_dir) / "annotate_variation.pl"
    if pl.exists():
        v = run(["perl", str(pl), "--version"])
        if v == ".":
            # grep version from script header
            try:
                with open(pl) as f:
                    for line in f:
                        if "version" in line.lower():
                            return line.strip()[:80]
            except Exception:
                pass
        return v if v != "." else "found (version unknown)"
    return "not found"


def vep_version():
    v = run(["conda", "run", "-n", "vep", "vep", "--help"])
    m = re.search(r"ensembl-vep\s+([\d.]+)", v, re.I)
    return m.group(1) if m else run(["conda", "run", "-n", "vep", "vep", "--version"])


def snpeff_version(jar_path):
    if not Path(jar_path).exists():
        return "not found"
    v = run(["java", "-jar", jar_path, "-version"])
    return v.split("\n")[0] if v != "." else "found (version unknown)"


def rust_version():
    return run(["rustc", "--version"])


def perl_version():
    v = run(["perl", "-e", "print $^V"])
    return v if v != "." else run(["perl", "--version"])


def java_version():
    return run(["java", "-version"])


def git_commit(repo_root):
    return run(["git", "-C", repo_root, "rev-parse", "HEAD"])


def git_branch(repo_root):
    return run(["git", "-C", repo_root, "rev-parse", "--abbrev-ref", "HEAD"])


def git_dirty(repo_root):
    status = run(["git", "-C", repo_root, "status", "--porcelain"])
    return bool(status and status != ".")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--dataset", default=".")
    ap.add_argument("--n-variants", type=int, default=0)
    ap.add_argument("--threads", type=int, default=24)
    ap.add_argument("--benchmark", default=".")
    args = ap.parse_args()

    # Locate repo root (two levels up from this script)
    repo_root = str(Path(__file__).resolve().parents[2])
    annovar_dir = "/media/drprabudh/m1/annovar2025/annovar"
    snpeff_jar = "/home/drprabudh/anaconda3/envs/snpeff/share/snpeff-5.2-3/snpEff.jar"

    meta = {
        "benchmark": args.benchmark,
        "dataset": args.dataset,
        "n_variants": args.n_variants,
        "threads": args.threads,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "hostname": socket.gethostname(),
        "system": {
            "os": platform.platform(),
            "kernel": platform.release(),
            "cpu_model": cpu_model(),
            "cpu_cores": n_cpu_cores(),
            "ram_gb": total_ram_gb(),
            "python_version": platform.python_version(),
        },
        "software_versions": {
            "varnova": varnova_version(repo_root),
            "annovar": annovar_version(annovar_dir),
            "vep": vep_version(),
            "snpeff": snpeff_version(snpeff_jar),
            "rust": rust_version(),
            "perl": perl_version(),
            "java": java_version(),
        },
        "git": {
            "commit": git_commit(repo_root),
            "branch": git_branch(repo_root),
            "dirty": git_dirty(repo_root),
        },
        "paths": {
            "repo_root": repo_root,
            "annovar_dir": annovar_dir,
        },
    }

    out_path = Path(args.out_dir) / "benchmark_metadata.json"
    out_path.write_text(json.dumps(meta, indent=2))
    print(f"Metadata written: {out_path}", file=sys.stderr)

    # Also write a human-readable summary
    txt_path = Path(args.out_dir) / "system_info.txt"
    with open(txt_path, "w") as f:
        f.write(f"VarNova Benchmark System Information\n")
        f.write(f"=====================================\n")
        f.write(f"Date (UTC)   : {meta['timestamp_utc']}\n")
        f.write(f"Hostname     : {meta['hostname']}\n")
        f.write(f"OS           : {meta['system']['os']}\n")
        f.write(f"Kernel       : {meta['system']['kernel']}\n")
        f.write(f"CPU          : {meta['system']['cpu_model']}\n")
        f.write(f"CPU cores    : {meta['system']['cpu_cores']}\n")
        f.write(f"RAM          : {meta['system']['ram_gb']} GB\n")
        f.write(f"\nSoftware versions:\n")
        for k, v in meta["software_versions"].items():
            f.write(f"  {k:<12}: {v}\n")
        f.write(f"\nGit commit   : {meta['git']['commit']}\n")
        f.write(f"Git branch   : {meta['git']['branch']}\n")
        f.write(f"Dirty        : {meta['git']['dirty']}\n")
    print(f"System info written: {txt_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
