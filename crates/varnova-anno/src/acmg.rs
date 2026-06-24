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

    // ════════════════════════════════════════════════════════════════════
    // Option 1 — rule-correctness: each criterion fires/doesn't fire
    // exactly per ITS OWN coded definition (not against any external
    // truth source like ClinVar/InterVar, which the project deliberately
    // does not treat as ground truth for ACMG specifically). Boundary
    // values are tested explicitly since off-by-one/off-by-equals errors
    // on a clinical threshold are exactly the kind of silent mistake that
    // matters here.
    // ════════════════════════════════════════════════════════════════════

    #[test]
    fn test_pvs1_fires_only_on_null_variant_types() {
        for func in [FuncClass::FrameshiftInsertion, FuncClass::FrameshiftDeletion, FuncClass::StopGain] {
            let anno = dummy_anno(func.clone());
            let result = classify_acmg(&anno, None, false, None, None, None, None, None, None);
            assert!(result.criteria.contains(&"PVS1"), "{func:?} should fire PVS1");
        }
    }

    #[test]
    fn test_pvs1_never_fires_on_non_null_variant_types() {
        // Critical safety property: PVS1 is "very strong pathogenic" — it
        // must never fire on a missense, synonymous, or in-frame change.
        // A false PVS1 firing is exactly the kind of mistake that could
        // wrongly escalate a benign variant toward "Pathogenic".
        for func in [FuncClass::NonsynonymousSNV, FuncClass::SynonymousSNV,
                     FuncClass::NonframeshiftInsertion, FuncClass::StopLoss] {
            let anno = dummy_anno(func.clone());
            let result = classify_acmg(&anno, None, false, None, None, None, None, None, None);
            assert!(!result.criteria.contains(&"PVS1"), "{func:?} must NOT fire PVS1");
        }
    }

    #[test]
    fn test_pm2_boundary_exact_threshold_does_not_fire() {
        // Code uses strict '<' — af exactly at 0.0001 must NOT fire.
        let anno = dummy_anno(FuncClass::Intronic);
        let result = classify_acmg(&anno, Some(0.0001), true, None, None, None, None, None, None);
        assert!(!result.criteria.contains(&"PM2"));
    }

    #[test]
    fn test_pm4_fires_only_on_inframe_indel_or_stoploss() {
        for func in [FuncClass::NonframeshiftInsertion, FuncClass::NonframeshiftDeletion,
                     FuncClass::NonframeshiftBlockSubstitution, FuncClass::StopLoss] {
            let anno = dummy_anno(func.clone());
            let result = classify_acmg(&anno, None, false, None, None, None, None, None, None);
            assert!(result.criteria.contains(&"PM4"), "{func:?} should fire PM4");
        }
    }

    #[test]
    fn test_pm4_never_fires_on_frameshift_or_substitution_types() {
        for func in [FuncClass::FrameshiftInsertion, FuncClass::NonsynonymousSNV, FuncClass::SynonymousSNV] {
            let anno = dummy_anno(func.clone());
            let result = classify_acmg(&anno, None, false, None, None, None, None, None, None);
            assert!(!result.criteria.contains(&"PM4"), "{func:?} must NOT fire PM4");
        }
    }

    #[test]
    fn test_pp3_requires_at_least_three_of_five_damaging_predictors() {
        let anno = dummy_anno(FuncClass::NonsynonymousSNV);
        // exactly 2 damaging-direction signals (SIFT, PolyPhen) -> must NOT fire
        let result = classify_acmg(&anno, None, false, None, Some(0.01), Some(0.95), None, None, None);
        assert!(!result.criteria.contains(&"PP3"), "2 of 5 damaging signals must not be enough for PP3");
        // exactly 3 (+ CADD) -> must fire
        let result = classify_acmg(&anno, None, false, None, Some(0.01), Some(0.95), Some(25.0), None, None);
        assert!(result.criteria.contains(&"PP3"));
    }

    #[test]
    fn test_bp4_requires_at_least_three_of_five_benign_predictors() {
        let anno = dummy_anno(FuncClass::NonsynonymousSNV);
        let result = classify_acmg(&anno, None, false, None, Some(0.9), Some(0.05), None, None, None);
        assert!(!result.criteria.contains(&"BP4"), "2 of 5 benign signals must not be enough for BP4");
        let result = classify_acmg(&anno, None, false, None, Some(0.9), Some(0.05), Some(5.0), None, None);
        assert!(result.criteria.contains(&"BP4"));
    }

    #[test]
    fn test_ba1_boundary_exact_five_percent_does_not_fire_but_bs1_does() {
        // Code uses strict '>' for BA1 (af > 0.05) — exactly 5% must NOT
        // trigger BA1, but DOES satisfy BS1's '>0.01' in the else-if branch.
        let anno = dummy_anno(FuncClass::Intronic);
        let result = classify_acmg(&anno, Some(0.05), true, None, None, None, None, None, None);
        assert!(!result.criteria.contains(&"BA1"), "exactly 5% AF must not trigger BA1");
        assert!(result.criteria.contains(&"BS1"), "exactly 5% AF should still satisfy BS1 (>1%)");
    }

    #[test]
    fn test_bs1_boundary_exact_one_percent_fires_nothing() {
        // Code uses strict '>' for BS1 (af > 0.01) — exactly 1% must not
        // trigger BS1, BA1, or PM2 (it's not rare enough for PM2 either).
        let anno = dummy_anno(FuncClass::Intronic);
        let result = classify_acmg(&anno, Some(0.01), true, None, None, None, None, None, None);
        assert!(!result.criteria.contains(&"BS1"), "exactly 1% AF must not trigger BS1");
        assert!(!result.criteria.contains(&"BA1"));
        assert!(!result.criteria.contains(&"PM2"));
    }

    #[test]
    fn test_bp7_fires_only_on_synonymous() {
        let anno = dummy_anno(FuncClass::SynonymousSNV);
        let result = classify_acmg(&anno, None, false, None, None, None, None, None, None);
        assert!(result.criteria.contains(&"BP7"));

        let anno2 = dummy_anno(FuncClass::NonsynonymousSNV);
        let result2 = classify_acmg(&anno2, None, false, None, None, None, None, None, None);
        assert!(!result2.criteria.contains(&"BP7"));
    }

    #[test]
    fn test_clinvar_pathogenic_override_wins_even_against_strong_benign_evidence() {
        // Even if population frequency AND every computational signal say
        // benign, an explicit ClinVar "Pathogenic" significance must still
        // force the final classification to Pathogenic — this override
        // exists specifically so a known-pathogenic variant is never
        // silently downgraded by the automated scoring path. (This is the
        // override itself being tested, not a claim that ClinVar's label
        // is always correct — see the comment at the ClinVar_P branch.)
        let anno = dummy_anno(FuncClass::NonsynonymousSNV);
        let result = classify_acmg(
            &anno,
            Some(0.20), true,           // common in population -> BA1 (strong benign)
            Some("Pathogenic"),
            Some(0.9), Some(0.05), Some(5.0), Some(0.1), Some(0.1), // all benign-direction
        );
        assert_eq!(result.classification, AcmgClass::Pathogenic);
    }

    // ════════════════════════════════════════════════════════════════════
    // Option 2 — internal logical-consistency: certain criteria pairs are
    // mutually exclusive BY DEFINITION (e.g. "common in population" and
    // "absent from population" can't both be true of the same variant).
    // This sweeps a representative grid of inputs and confirms the
    // classifier never produces a logically impossible pair — checkable
    // purely from the rules' own structure, no external truth needed.
    // ════════════════════════════════════════════════════════════════════

    #[test]
    fn test_no_logically_contradictory_criteria_pairs_across_input_grid() {
        let forbidden_pairs: &[(&str, &str)] = &[
            ("BA1", "PM2"),  // can't be both common (>5%) and absent/rare
            ("BS1", "PM2"),  // can't be both >1% and absent/rare
            ("BA1", "BS1"),  // mutually exclusive af bands (if/else-if)
            ("PVS1", "BP7"), // can't be both a null variant and synonymous
            ("PVS1", "PM4"), // null-variant func types and inframe/stoploss func types are disjoint
            ("PP3", "BP4"),  // would require >=3 damaging AND >=3 benign from only 5 disjoint-threshold scores
        ];

        let afs = [None, Some(0.0), Some(0.00001), Some(0.0001), Some(0.001),
                   Some(0.01), Some(0.05), Some(0.06), Some(0.5)];
        let funcs = [
            FuncClass::FrameshiftInsertion, FuncClass::StopGain, FuncClass::NonsynonymousSNV,
            FuncClass::SynonymousSNV, FuncClass::NonframeshiftDeletion, FuncClass::StopLoss,
            FuncClass::Intronic,
        ];
        // damaging value, benign value, neutral value, missing — per predictor
        let sift    = [None, Some(0.01), Some(0.9), Some(0.3)];
        let polyphen = [None, Some(0.95), Some(0.05), Some(0.5)];
        let cadd    = [None, Some(25.0), Some(5.0), Some(15.0)];
        let revel   = [None, Some(0.8), Some(0.1), Some(0.4)];
        let alpha   = [None, Some(0.7), Some(0.1), Some(0.45)];

        let mut checked = 0u64;
        for func in &funcs {
            for af in &afs {
                for &s in &sift {
                    for &p in &polyphen {
                        for &c in &cadd {
                            for &r in &revel {
                                for &a in &alpha {
                                    let anno = dummy_anno(func.clone());
                                    let result = classify_acmg(&anno, *af, true, None, s, p, c, r, a);
                                    checked += 1;
                                    for &(x, y) in forbidden_pairs {
                                        assert!(
                                            !(result.criteria.contains(&x) && result.criteria.contains(&y)),
                                            "contradictory pair {x}+{y} fired together: func={func:?} af={af:?} \
                                             sift={s:?} polyphen={p:?} cadd={c:?} revel={r:?} alpha={a:?} \
                                             criteria={:?}", result.criteria
                                        );
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        assert!(checked > 10_000, "grid sweep should exercise a large input space, only checked {checked}");
    }
}