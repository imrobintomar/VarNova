//! ACMG/AMP 2015 variant classification — Richards et al., Genetics in Medicine 2015
//!
//! Implements a subset of the 28 evidence criteria to automatically assign:
//!   Pathogenic | Likely_pathogenic | VUS | Likely_benign | Benign
//!
//! Evidence strength levels:
//!   PVS = Very Strong Pathogenic    BS = Strong Benign
//!   PS  = Strong Pathogenic         BP = Supporting Benign
//!   PM  = Moderate Pathogenic
//!   PP  = Supporting Pathogenic
//!
//! Implemented: PVS1 (approximate), PM2, PM4, PP3, BA1, BS1, BP4, BP7,
//! plus a ClinVar-pathogenic override (mislabeled "PS1" in earlier versions
//! — see comment at that branch).
//!
//! NOT implemented (require external curated data this engine doesn't load):
//!   - True PS1 (same AA change as an established pathogenic variant)
//!   - PM1 (mutational hot spot / critical domain)
//!   - PM5 (novel missense at a residue with a different known pathogenic
//!     missense) — needs a codon-position-keyed pathogenic-variant database
//!   - PP2/BP1 (gene-level missense intolerance / truncating-only genes)
//! Callers should not assume full ACMG/AMP coverage from this module.

use varnova_core::types::{Annotation, FuncClass};

// ── Classification result ─────────────────────────────────────────────────────

#[derive(Debug, Clone, PartialEq)]
pub enum AcmgClass {
    Pathogenic,
    LikelyPathogenic,
    VUS,
    LikelyBenign,
    Benign,
}

impl AcmgClass {
    pub fn as_str(&self) -> &'static str {
        match self {
            AcmgClass::Pathogenic        => "Pathogenic",
            AcmgClass::LikelyPathogenic  => "Likely_pathogenic",
            AcmgClass::VUS               => "VUS",
            AcmgClass::LikelyBenign      => "Likely_benign",
            AcmgClass::Benign            => "Benign",
        }
    }
}

#[derive(Debug, Clone)]
pub struct AcmgResult {
    pub classification: AcmgClass,
    pub criteria:       Vec<&'static str>,  // e.g. ["PVS1", "PM2", "PP3"]
    pub score:          i32,                // weighted sum
}

// ── Evidence weights ──────────────────────────────────────────────────────────

const PVS: i32 = 8;
const PS:  i32 = 4;
const PM:  i32 = 2;
const PP:  i32 = 1;
const BS:  i32 = -4;
const BP:  i32 = -1;

// ── Main classifier ───────────────────────────────────────────────────────────

/// Classify a variant using available annotation data.
///
/// Parameters from the annotation pipeline:
/// - `anno`        : gene annotation (func, ExonicFunc)
/// - `gnomad_af`   : allele frequency from gnomAD — `None` if a gnomAD DB was
///                   loaded but the variant wasn't found in it (true absence).
///                   Pass `gnomad_loaded = false` when no gnomAD DB is loaded
///                   at all, so absence-of-evidence isn't scored as evidence.
/// - `gnomad_loaded` : whether a gnomAD (or equivalent population) filter DB
///                     was loaded for this run
/// - `clinvar_sig` : ClinVar significance string (None if not annotated)
/// - `sift_score`  : SIFT score from dbNSFP (None if unavailable)
/// - `polyphen_score` : PolyPhen2 HDIV score
/// - `cadd_phred`  : CADD phred score
/// - `revel_score` : REVEL score
/// - `alpha_score` : AlphaMissense score
pub fn classify_acmg(
    anno:           &Annotation,
    gnomad_af:      Option<f64>,
    gnomad_loaded:  bool,
    clinvar_sig:    Option<&str>,
    sift_score:     Option<f64>,
    polyphen_score: Option<f64>,
    cadd_phred:     Option<f64>,
    revel_score:    Option<f64>,
    alpha_score:    Option<f64>,
) -> AcmgResult {
    let mut score = 0i32;
    let mut criteria: Vec<&'static str> = Vec::new();

    // ── Pathogenic criteria ───────────────────────────────────────────────────

    // PVS1: null variant in LoF-intolerant gene
    if matches!(anno.func, FuncClass::FrameshiftInsertion | FuncClass::FrameshiftDeletion |
                FuncClass::StopGain) && anno.exonic_func != "." {
        score += PVS;
        criteria.push("PVS1");
    }

    // NOTE: this is NOT ACMG PS1 ("same amino acid change as an established
    // pathogenic variant, via a different nucleotide change"). True PS1 needs
    // a codon-position-keyed lookup of known pathogenic variants, which this
    // engine doesn't have. This branch only checks whether ClinVar already
    // calls *this exact variant* pathogenic — labeled honestly as ClinVar_P.
    // (The classification is force-set to Pathogenic by the override below
    // regardless of this score contribution, so this only affects the
    // reported evidence list, not the final classification.)
    if let Some(sig) = clinvar_sig {
        let sig_lower = sig.to_lowercase();
        if sig_lower.contains("pathogenic") && !sig_lower.contains("likely") &&
           !sig_lower.contains("benign") {
            score += PS;
            criteria.push("ClinVar_P");
        }
    }

    // PM1: located in mutational hot spot / critical domain
    // PM2: absent from population databases (only meaningful if one was queried)
    if let Some(af) = gnomad_af {
        if af < 0.0001 {
            score += PM;
            criteria.push("PM2");
        }
    } else if gnomad_loaded {
        // queried gnomAD and found nothing = even stronger absence
        score += PM;
        criteria.push("PM2");
    }
    // gnomad_loaded == false: no population DB available — absence of
    // evidence is not evidence of absence, so PM2 is skipped entirely.

    // PM4: protein length change (in-frame indel or stoploss)
    if matches!(anno.func, FuncClass::NonframeshiftInsertion | FuncClass::NonframeshiftDeletion |
                FuncClass::NonframeshiftBlockSubstitution | FuncClass::StopLoss) {
        score += PM;
        criteria.push("PM4");
    }

    // PP2: missense in gene with low benign missense rate (requires gene-level data)
    // PP3: multiple computational evidence of deleterious effect
    let mut computational_evidence = 0u32;
    if let Some(s) = sift_score     { if s < 0.05  { computational_evidence += 1; } }
    if let Some(p) = polyphen_score { if p > 0.85  { computational_evidence += 1; } }
    if let Some(c) = cadd_phred     { if c > 20.0  { computational_evidence += 1; } }
    if let Some(r) = revel_score    { if r > 0.5   { computational_evidence += 1; } }
    if let Some(a) = alpha_score    { if a > 0.564 { computational_evidence += 1; } } // likely pathogenic

    if computational_evidence >= 3 {
        score += PP;
        criteria.push("PP3");
    }

    // ── Benign criteria ───────────────────────────────────────────────────────

    // BA1: allele frequency > 5% in any population
    if let Some(af) = gnomad_af {
        if af > 0.05 {
            score += BS * 2; // BA1 is Very Strong Benign
            criteria.push("BA1");
        }
        // BS1: allele frequency > 1%
        else if af > 0.01 {
            score += BS;
            criteria.push("BS1");
        }
    }

    // BP1: missense in gene where only truncating mutations cause disease
    // (requires gene-level knowledge — skipped in automated mode)

    // BP4: multiple computational evidence of benign effect
    let mut benign_evidence = 0u32;
    if let Some(s) = sift_score     { if s > 0.5  { benign_evidence += 1; } }
    if let Some(p) = polyphen_score { if p < 0.15 { benign_evidence += 1; } }
    if let Some(c) = cadd_phred     { if c < 10.0 { benign_evidence += 1; } }
    if let Some(r) = revel_score    { if r < 0.3  { benign_evidence += 1; } }
    if let Some(a) = alpha_score    { if a < 0.34 { benign_evidence += 1; } }

    if benign_evidence >= 3 {
        score += BP;
        criteria.push("BP4");
    }

    // BP7: synonymous variant with no predicted splice impact
    if anno.func == FuncClass::SynonymousSNV {
        score += BP;
        criteria.push("BP7");
    }

    // ── ClinVar overrides ────────────────────────────────────────────────────

    let classification = if let Some(sig) = clinvar_sig {
        let sig_lower = sig.to_lowercase();
        if sig_lower.contains("pathogenic") && !sig_lower.contains("likely") &&
           !sig_lower.contains("benign") {
            AcmgClass::Pathogenic
        } else if sig_lower.contains("likely pathogenic") {
            AcmgClass::LikelyPathogenic
        } else if sig_lower.contains("likely benign") {
            AcmgClass::LikelyBenign
        } else if sig_lower.contains("benign") && !sig_lower.contains("likely") {
            AcmgClass::Benign
        } else {
            score_to_class(score)
        }
    } else {
        score_to_class(score)
    };

    AcmgResult { classification, criteria, score }
}

fn score_to_class(score: i32) -> AcmgClass {
    match score {
        s if s >= PS + PM + PP  => AcmgClass::Pathogenic,
        s if s >= PM + PM       => AcmgClass::LikelyPathogenic,
        s if s <= BP + BP       => AcmgClass::LikelyBenign,
        s if s <= BS            => AcmgClass::Benign,
        _                       => AcmgClass::VUS,
    }
}

// ── Parse helpers ─────────────────────────────────────────────────────────────

/// Parse a score string that may be "." or a float.
pub fn parse_score(s: &str) -> Option<f64> {
    let s = s.trim();
    if s == "." || s.is_empty() { return None; }
    s.parse().ok()
}

#[cfg(test)]
mod tests {
    use super::*;
    use varnova_core::types::Variant;

    fn dummy_anno(func: FuncClass) -> Annotation {
        Annotation {
            variant: Variant {
                chrom: "1".into(), start: 100, end: 100,
                ref_al: "A".into(), alt_al: "T".into(),
                info: None, tumor_vaf: None, vcf_original: None,
            },
            func: func.clone(),
            func_str: func.as_func_str().to_string(),
            gene: "TEST".into(),
            gene_detail: String::new(),
            exonic_func: func.as_exonic_str().to_string(),
            aa_change_full: String::new(),
            transcript: String::new(),
            extra: vec![],
        }
    }

    #[test]
    fn test_pm2_skipped_when_no_gnomad_db_loaded() {
        let anno = dummy_anno(FuncClass::Intronic);
        let result = classify_acmg(&anno, None, false, None, None, None, None, None, None);
        assert!(!result.criteria.contains(&"PM2"));
    }

    #[test]
    fn test_pm2_fires_when_gnomad_loaded_and_absent() {
        let anno = dummy_anno(FuncClass::Intronic);
        let result = classify_acmg(&anno, None, true, None, None, None, None, None, None);
        assert!(result.criteria.contains(&"PM2"));
    }

    #[test]
    fn test_pm2_fires_when_gnomad_rare() {
        let anno = dummy_anno(FuncClass::Intronic);
        let result = classify_acmg(&anno, Some(0.00001), true, None, None, None, None, None, None);
        assert!(result.criteria.contains(&"PM2"));
    }
}