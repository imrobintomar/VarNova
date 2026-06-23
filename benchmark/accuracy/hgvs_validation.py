#!/usr/bin/env python3
"""
Section 4 — HGVS validation against Mutalyzer.

For each VarNova-annotated coding variant, take its AAChange.refGene field
(GENE:NM_xxx:exonN:c.XXX:p.YYY), submit the c.HGVS substring to Mutalyzer's
public normalize API (https://mutalyzer.nl/api/), and compare Mutalyzer's
independently-computed protein consequence against VarNova's own p.
prediction. This is an external, independently-implemented cross-check of
VarNova's HGVS/codon-translation logic — not just self-consistency.

This calls a public, shared API sequentially with a small delay between
requests to be a reasonable API citizen — for large batches (1000+ variants)
expect this to take a while and budget for transient failures/rate limits.

Usage:
    python3 hgvs_validation.py --input results/varnova_gene.tsv --limit 100
"""
import argparse
import csv
import re
import time
import urllib.request
import urllib.error
import json

MUTALYZER_BASE = "https://mutalyzer.nl/api/normalize/"

AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V", "Ter": "*",
}


def parse_aachange(field):
    """GENE:NM_xxx:exonN:c.XXX:p.YYY (comma-joined for multiple transcripts) -> list of (tx, cdna)."""
    out = []
    for entry in field.split(","):
        parts = entry.split(":")
        if len(parts) < 5:
            continue
        gene, tx, _exon, cdna, prot = parts[0], parts[1], parts[2], parts[3], parts[4]
        if not cdna.startswith("c."):
            continue
        out.append((tx, cdna, prot))
    return out


def protein_one_letter(p_field):
    """p.Ala547Val -> A547V (for easy comparison); p.Leu121Leu -> L121L."""
    m = re.match(r"p\.([A-Za-z]{3})(\d+)([A-Za-z]{3}|\?)", p_field)
    if not m:
        return None
    ref_aa, pos, alt_aa = m.groups()
    ref1 = AA3_TO_1.get(ref_aa, "?")
    alt1 = AA3_TO_1.get(alt_aa, "?") if alt_aa != "?" else "?"
    return f"{ref1}{pos}{alt1}"


def mutalyzer_protein(tx, cdna, timeout=10):
    url = MUTALYZER_BASE + f"{tx}:{cdna}".replace(">", "%3E")
    try:
        with urllib.request.urlopen(url, timeout=timeout) as resp:
            data = json.loads(resp.read())
    except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError, json.JSONDecodeError) as e:
        return None, str(e)
    if "errors" in data and data["errors"]:
        return None, "; ".join(e.get("message", str(e)) for e in data["errors"])
    desc = data.get("protein", {}).get("description")
    if not desc:
        return None, "no protein description in response"
    # e.g. "NM_004958.4(NP_004949.1):p.(Leu2427Pro)" or, for a synonymous
    # change, the bare "p.(=)" with no position/AA codes at all.
    if "p.(=)" in desc or desc.endswith("p.="):
        return "SYNONYMOUS", None
    m = re.search(r"p\.\(?([A-Za-z]{3})(\d+)([A-Za-z]{3}|\?)\)?", desc)
    if not m:
        return None, f"could not parse protein desc: {desc}"
    ref_aa, pos, alt_aa = m.groups()
    ref1 = AA3_TO_1.get(ref_aa, "?")
    alt1 = AA3_TO_1.get(alt_aa, "?")
    return f"{ref1}{pos}{alt1}", None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True, help="VarNova gene-annotation TSV")
    ap.add_argument("--limit", type=int, default=100)
    ap.add_argument("--delay", type=float, default=0.3, help="seconds between API calls")
    ap.add_argument("--out-dir", default=".")
    args = ap.parse_args()

    candidates = []
    with open(args.input) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            aac = row.get("AAChange.refGene", "")
            if not aac or aac == ".":
                continue
            for tx, cdna, prot in parse_aachange(aac):
                if protein_one_letter(prot):
                    candidates.append((row["Chr"], row["Start"], row["Ref"], row["Alt"], tx, cdna, prot))
                    break  # one transcript per variant is enough signal
            if len(candidates) >= args.limit:
                break

    report = []
    agree, disagree, api_error = 0, 0, 0
    disagreements = []
    errors = []

    for chrom, pos, ref, alt, tx, cdna, prot in candidates:
        varnova_aa = protein_one_letter(prot)
        mut_aa, err = mutalyzer_protein(tx, cdna)
        time.sleep(args.delay)
        if err:
            api_error += 1
            errors.append(f"  {chrom}:{pos} {ref}>{alt} {tx}:{cdna} -> ERROR: {err}")
            continue
        varnova_is_synonymous = bool(re.match(r"([A-Z])(\d+)\1$", varnova_aa or ""))
        is_match = (mut_aa == varnova_aa) or (mut_aa == "SYNONYMOUS" and varnova_is_synonymous)
        if is_match:
            agree += 1
        else:
            disagree += 1
            disagreements.append(
                f"  {chrom}:{pos} {ref}>{alt} {tx}:{cdna} varnova={varnova_aa} mutalyzer={mut_aa}"
            )

    total_compared = agree + disagree
    pct = 100.0 * agree / total_compared if total_compared else 0.0

    report.append("=" * 60)
    report.append("Section 4 — HGVS validation against Mutalyzer")
    report.append("=" * 60)
    report.append(f"Candidates attempted: {len(candidates)}")
    report.append(f"API errors (network/parse, excluded from concordance): {api_error}")
    report.append(f"Compared: {total_compared}  Agree: {agree}  Disagree: {disagree}")
    report.append(f"Protein-consequence concordance: {pct:.2f}%")
    report.append("")
    if disagreements:
        report.append("-- Disagreements --")
        report.extend(disagreements)
        report.append("")
    if errors:
        report.append("-- API errors (sample) --")
        report.extend(errors[:20])

    text = "\n".join(report)
    print(text)
    with open(f"{args.out_dir}/hgvs_validation_report.txt", "w") as f:
        f.write(text + "\n")


if __name__ == "__main__":
    main()
