//! SV annotation engine.
//!
//! Uses the existing GenomeIndex interval tree (rust-lapper based) for gene
//! overlap queries and SvDb for population frequency / DGV overlap lookups.
//! ClingenDb provides gene-level dosage sensitivity (HI/TS) scores.

use std::collections::HashSet;

use varnova_core::types::Variant;
use varnova_core::GenomeIndex;
use varnova_io::SvDb;
use crate::clingen::ClingenDb;

// ── Public output struct ─────────────────────────────────────────────────────

pub struct SvAnnotation {
    pub sv_type:      String,  // DEL / DUP / INV / INS / BND / CPX / "."
    pub sv_len:       String,  // absolute bp length
    pub sv_end:       String,  // END coordinate (1-based)
    pub sv_hgvs:      String,  // g.start_end_del / _dup / _inv etc.
    pub sv_class:     String,  // whole-gene-deletion / partial-exonic / intronic / intergenic
    pub gene_overlap: String,  // comma-sep overlapping gene symbols
    pub gene_count:   String,  // number of unique overlapping genes
    pub exon_overlap: String,  // total exon segments overlapped across all transcripts
    // Phase 3 stubs — filled when SV population DBs are integrated
    pub gnomad_sv_af:    String,
    pub gnomad_sv_popmax: String,
    pub dgv_id:          String,
    pub dgv_af:          String,
    pub clingen_hi:      String,  // 0 = no evidence, 3 = sufficient evidence
    pub clingen_ts:      String,
}

// ── Header and TSV formatting ────────────────────────────────────────────────

pub fn sv_tsv_header() -> &'static str {
    "Chr\tStart\tEnd\tRef\tAlt\
     \tSVTYPE\tSVLEN\tSV_END\tSV_HGVS\tSV_CLASS\
     \tGene_Overlap\tGene_Count\tExon_Overlap\
     \tgnomAD_SV_AF\tgnomAD_SV_POPMAX\tDGV_ID\tDGV_AF\
     \tClinGen_HI\tClinGen_TS"
}

pub fn sv_to_tsv_line(variant: &Variant, anno: &SvAnnotation) -> String {
    format!(
        "{}\t{}\t{}\t{}\t{}\
         \t{}\t{}\t{}\t{}\t{}\
         \t{}\t{}\t{}\
         \t{}\t{}\t{}\t{}\
         \t{}\t{}",
        variant.chrom, variant.start, variant.end, variant.ref_al, variant.alt_al,
        anno.sv_type, anno.sv_len, anno.sv_end, anno.sv_hgvs, anno.sv_class,
        anno.gene_overlap, anno.gene_count, anno.exon_overlap,
        anno.gnomad_sv_af, anno.gnomad_sv_popmax, anno.dgv_id, anno.dgv_af,
        anno.clingen_hi, anno.clingen_ts,
    )
}

// ── Core annotation function ─────────────────────────────────────────────────

/// Reciprocal-overlap threshold for SV population DB queries (50%).
const SV_RO: f32 = 0.5;

pub fn annotate_sv(
    variant: &Variant,
    index: &GenomeIndex,
    gnomad_sv: Option<&SvDb>,
    dgv:       Option<&SvDb>,
    clingen:   Option<&ClingenDb>,
) -> SvAnnotation {
    let sv_type = variant.sv_type.as_ref()
        .map_or(".".to_string(), |t| t.as_str().to_string());

    // Resolve the SV end coordinate: prefer INFO END, fall back to Variant.end
    let sv_end_u32 = variant.sv_end
        .unwrap_or(variant.end as u64)
        .min(u32::MAX as u64) as u32;
    let sv_end = variant.sv_end.map_or(".".to_string(), |e| e.to_string());

    // Absolute length: prefer SVLEN, fall back to coordinate span
    let sv_len = match variant.sv_len {
        Some(l) => l.unsigned_abs().to_string(),
        None    => sv_end_u32.saturating_sub(variant.start).to_string(),
    };

    // Gene overlap via the existing interval tree — works for any span
    let transcripts = index.query(&variant.chrom, variant.start, sv_end_u32);

    // Deduplicate gene symbols, preserving first-occurrence order
    let mut seen = HashSet::new();
    let genes: Vec<&str> = transcripts.iter()
        .filter_map(|t| {
            if seen.insert(t.gene.as_str()) { Some(t.gene.as_str()) } else { None }
        })
        .collect();

    let gene_count   = genes.len().to_string();
    let gene_overlap = if genes.is_empty() { ".".to_string() } else { genes.join(",") };

    // Count exon segments overlapped (sum across all matching transcripts)
    let exon_count: usize = transcripts.iter()
        .map(|t| {
            t.exons.iter()
                .filter(|(es, ee)| *ee >= variant.start && *es <= sv_end_u32)
                .count()
        })
        .sum();
    let exon_overlap = exon_count.to_string();

    let sv_hgvs  = build_hgvs_sv(variant, &sv_type, sv_end_u32);
    let sv_class = classify_sv_impact(variant.start, sv_end_u32, &transcripts, &sv_type);

    // ── gnomAD-SV population frequency ───────────────────────────────────────
    let (gnomad_sv_af, gnomad_sv_popmax) = gnomad_sv
        .and_then(|db| db.best_hit(
            &variant.chrom, variant.start, sv_end_u32,
            sv_type_filter(&sv_type), SV_RO,
        ))
        .map(|hit| {
            let popmax = hit.extra.first().map(|s| s.as_str()).unwrap_or(".").to_string();
            (hit.af.clone(), popmax)
        })
        .unwrap_or_else(|| (".".to_string(), ".".to_string()));

    // ── DGV variant ID + frequency ────────────────────────────────────────────
    let (dgv_id, dgv_af) = dgv
        .and_then(|db| db.best_hit(
            &variant.chrom, variant.start, sv_end_u32,
            sv_type_filter(&sv_type), SV_RO,
        ))
        .map(|hit| (hit.id.clone(), hit.af.clone()))
        .unwrap_or_else(|| (".".to_string(), ".".to_string()));

    // ── ClinGen Dosage Sensitivity — gene-level ───────────────────────────────
    // Report the most severe (highest numeric) score across all overlapping genes
    let (clingen_hi, clingen_ts) = clingen
        .map(|db| {
            genes.iter()
                .map(|g| db.lookup(g))
                .fold((".".to_string(), ".".to_string()), |acc, (hi, ts)| {
                    (max_score(&acc.0, hi), max_score(&acc.1, ts))
                })
        })
        .unwrap_or_else(|| (".".to_string(), ".".to_string()));

    SvAnnotation {
        sv_type, sv_len, sv_end, sv_hgvs, sv_class,
        gene_overlap, gene_count, exon_overlap,
        gnomad_sv_af, gnomad_sv_popmax,
        dgv_id, dgv_af,
        clingen_hi, clingen_ts,
    }
}

// ── Internal helpers ─────────────────────────────────────────────────────────

fn build_hgvs_sv(v: &Variant, sv_type: &str, sv_end: u32) -> String {
    // Genomic-level HGVS SV notation (g. prefix, 1-based)
    match sv_type {
        "DEL" => format!("g.{}_{}_del",     v.start, sv_end),
        "DUP" => format!("g.{}_{}_dup",     v.start, sv_end),
        "INV" => format!("g.{}_{}_inv",     v.start, sv_end),
        "INS" => format!("g.{}_{}_ins",     v.start, sv_end),
        "BND" => format!("g.{}_bnd",        v.start),
        "CPX" => format!("g.{}_{}_cpx",     v.start, sv_end),
        _     => ".".to_string(),
    }
}

fn classify_sv_impact(
    start: u32,
    end: u32,
    txs: &[&varnova_core::types::Transcript],
    sv_type: &str,
) -> String {
    if txs.is_empty() {
        return "intergenic".to_string();
    }
    // Whole-gene deletion: SV spans the full tx from start to end
    if sv_type == "DEL"
        && txs.iter().any(|t| start <= t.tx_start && end >= t.tx_end)
    {
        return "whole-gene-deletion".to_string();
    }
    // Any exon overlapped
    let exonic = txs.iter().any(|t| {
        t.exons.iter().any(|(es, ee)| *ee >= start && *es <= end)
    });
    if exonic {
        return "partial-exonic".to_string();
    }
    "intronic".to_string()
}

/// Map SV type string to the filter used for DB overlap queries.
/// BND and INS use proximity search (no type filter) since they rarely
/// appear as typed entries in population DBs.
fn sv_type_filter(sv_type: &str) -> Option<&str> {
    match sv_type {
        "DEL" | "DUP" | "INV" | "CNV" | "CPX" => Some(sv_type),
        _ => None,
    }
}

/// Return the "larger" of two ClinGen scores (as strings), treating "." as 0
/// and preferring the numerically higher value.
fn max_score(a: &str, b: &str) -> String {
    let to_f = |s: &str| -> f64 {
        match s { "." => -1.0, _ => s.parse().unwrap_or(-1.0) }
    };
    if to_f(a) >= to_f(b) { a.to_string() } else { b.to_string() }
}
