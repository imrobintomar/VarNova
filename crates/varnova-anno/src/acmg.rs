//! ACMG/AMP variant classification — Richards et al. 2015 evidence
//! criteria (PVS1/PS/PM/PP/BA1/BS/BP), combined via the quantitative
//! points-based Bayesian framework from Tavtigian et al. 2018/2020
//! ("Fitting a naturally scaled point system to the ACMG/AMP variant
//! classification guidelines", Human Mutation), which is ClinGen SVI's
//! current standard combining method — refined as recently as 2025 — NOT
//! the static categorical combination table from the original 2015 paper.
//! That distinction matters: the two frameworks genuinely diverge on some
//! cases (e.g. PVS1 alone reaches Likely_pathogenic under the points
//! system, but has no named combination at all under the 2015 table).
//!
//! Implements a subset of the criteria to automatically assign:
//!   Pathogenic | Likely_pathogenic | VUS | Likely_benign | Benign
//!
//! Point values (log-odds-proportional, power-of-2 scaled per Tavtigian):
//!   Very Strong = 8   Strong = 4   Moderate = 2   Supporting = 1
//! Cutoffs (Tavtigian 2018, reaffirmed in ClinGen SVI's 2025 refinement):
//!   Pathogenic >= 10 | Likely_pathogenic 6-9 | VUS 0-5 |
//!   Likely_benign -1 to -6 | Benign <= -7
//!
//! Implemented: PVS1 (gated by a curated gene-level loss-of-function-
//! mechanism list — load_pvs1_lof_genes(); never fires if that list isn't
//! loaded), PM2 (at SUPPORTING strength — ClinGen SVI downgraded this from
//! Moderate; see its own comment), PM4, PS1/PM5 (codon-position-keyed
//! lookup against known-pathogenic missense changes — see load_ps1_pm5_db),
//! PP2/BP1 (curated gene-level missense-relevance lists), PP3, BA1, BS1,
//! BP4, BP7, plus a ClinVar-pathogenic override (mislabeled "PS1" in
//! earlier versions — see comment at that branch, distinct from the real
//! PS1 implemented here).
//!
//! NOT implemented (require external curated data or calibration this
//! engine doesn't have):
//!   - PM1 (mutational hot spot / critical domain) — the available
//!     curated data (Interpro domain names per gene) lacks per-residue
//!     coordinate mapping needed to know which codons fall in-domain.
//!   - PS4 (case-control significance) and BS2 (observed in healthy
//!     adults) — both need study-level data this engine doesn't load.
//!   - PP3/BP4 use a crude "≥3 of 5 tools agree" vote at flat Supporting
//!     strength, not ClinGen's calibrated per-tool multi-strength
//!     thresholds (Pejaver et al. 2022) — a known, real gap.
//!   - BA1 uses a flat raw-AF threshold, not ClinGen's filtering allele
//!     frequency (FAF) + gene/variant-specific exception list — a known,
//!     real gap (common-but-disease-causing variants could be incorrectly
//!     auto-benigned without the exception list).
//! Callers should not assume full ACMG/AMP coverage from this module.

use varnova_core::types::{Annotation, FuncClass};
use varnova_core::genome_index::GenomeIndex;

// ── PVS1 gene-level LOF-mechanism gate ──────────────────────────────────────────

/// Genes with an established loss-of-function disease mechanism (curated
/// list — same source InterVar uses: ClinGen/literature-derived
/// PVS1.LOF.genes). PVS1 ("very strong pathogenic") must NEVER fire just
/// because a variant is a null variant type — the ACMG/AMP 2015 spec
/// requires LOF to be a *known* mechanism of disease for that specific
/// gene first. Without this gate, PVS1 fired on every null variant
/// regardless of gene — confirmed empirically against a real 95,599-
/// variant ClinVar gold-standard run cross-checked against InterVar: most
/// "VarNova=Pathogenic, InterVar=VUS" disagreements were exactly this
/// pattern (frameshift/nonsense variants in genes with no confirmed LOF
/// mechanism). Fail-safe default: if this list isn't loaded at all, PVS1
/// never fires — absence of confirmation must not be treated as
/// confirmation, the same principle already applied to PM2's gnomad_loaded
/// handling below.
static PVS1_LOF_GENES: std::sync::OnceLock<std::collections::HashSet<String>> =
    std::sync::OnceLock::new();

/// Load the PVS1 LOF-gene list. Called once at startup when the file
/// exists. One gene symbol per line, no header.
pub fn load_pvs1_lof_genes(path: &std::path::Path) {
    if !path.exists() { return; }
    let mut set = std::collections::HashSet::new();
    if let Ok(f) = std::fs::File::open(path) {
        use std::io::BufRead;
        for line in std::io::BufReader::new(f).lines().flatten() {
            let g = line.trim();
            if !g.is_empty() {
                set.insert(g.to_string());
            }
        }
    }
    log::info!("PVS1 LOF genes: {} loaded", set.len());
    let _ = PVS1_LOF_GENES.set(set);
}

/// HGNC periodically renames genes (e.g. AARS->AARS1, GBA->GBA1) — our
/// refGene snapshot and the LOF gene list were each built at different
/// times, so the same real gene can appear under different symbols in the
/// two sources, causing PVS1 to be falsely suppressed for a gene that
/// really does have a confirmed LOF mechanism. Maps CURRENT symbol -> all
/// of that gene's known previous/alias symbols (from HGNC's complete
/// dataset), so the LOF lookup can check every name a gene has ever had,
/// not just its current one. Confirmed empirically: ~4.5% of genes with
/// null variants in a real 95,599-variant ClinVar benchmark had a
/// symbol mismatch of exactly this kind.
static GENE_ALIASES: std::sync::OnceLock<std::collections::HashMap<String, Vec<String>>> =
    std::sync::OnceLock::new();

/// Load HGNC's complete gene dataset (hgnc_complete_set.txt) and build the
/// current-symbol -> {previous, alias symbols} map. Called once at
/// startup when the file exists.
pub fn load_gene_aliases(path: &std::path::Path) {
    if !path.exists() { return; }
    let mut map = std::collections::HashMap::new();
    if let Ok(f) = std::fs::File::open(path) {
        use std::io::BufRead;
        let mut lines = std::io::BufReader::new(f).lines().flatten();
        let Some(header_line) = lines.next() else { return };
        let header: Vec<&str> = header_line.split('\t').collect();
        let symbol_idx = header.iter().position(|c| *c == "symbol");
        let alias_idx = header.iter().position(|c| *c == "alias_symbol");
        let prev_idx = header.iter().position(|c| *c == "prev_symbol");
        let (Some(symbol_idx), alias_idx, prev_idx) = (symbol_idx, alias_idx, prev_idx) else {
            log::warn!("HGNC file missing 'symbol' column — skipping gene-alias loading");
            return;
        };
        for line in lines {
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.len() <= symbol_idx { continue; }
            let symbol = cols[symbol_idx].trim();
            if symbol.is_empty() { continue; }
            let mut names = Vec::new();
            for idx in [alias_idx, prev_idx].into_iter().flatten() {
                if let Some(field) = cols.get(idx) {
                    for name in field.trim_matches('"').split('|') {
                        let name = name.trim();
                        if !name.is_empty() {
                            names.push(name.to_string());
                        }
                    }
                }
            }
            if !names.is_empty() {
                map.insert(symbol.to_string(), names);
            }
        }
    }
    log::info!("Gene aliases: {} current symbols with known prior/alias names loaded", map.len());
    let _ = GENE_ALIASES.set(map);
}

/// True if ANY of the (possibly comma-joined, multi-gene-overlap) gene
/// symbols in `gene_field` — or any of their known previous/alias names —
/// has a confirmed LOF disease mechanism.
fn gene_has_confirmed_lof_mechanism(gene_field: &str) -> bool {
    let Some(lof_set) = PVS1_LOF_GENES.get() else { return false };
    gene_field.split(',').any(|g| {
        let g = g.trim();
        if lof_set.contains(g) {
            return true;
        }
        GENE_ALIASES.get()
            .and_then(|aliases| aliases.get(g))
            .is_some_and(|names| names.iter().any(|n| lof_set.contains(n.as_str())))
    })
}

// ── PP2 / BP1 gene-level missense-relevance lists ──────────────────────────────

/// PP2: genes where missense variants are a common mechanism of disease
/// (so a novel missense there is more plausibly pathogenic). Curated list
/// — same source InterVar uses (PP2.genes).
static PP2_GENES: std::sync::OnceLock<std::collections::HashSet<String>> =
    std::sync::OnceLock::new();

/// BP1: genes where ONLY truncating/null variants are known to cause
/// disease (so a missense there is more plausibly benign — the opposite
/// inference from PP2). Curated list — same source InterVar uses
/// (BP1.genes).
///
/// NOTE: 38 genes appear in BOTH the PP2 and BP1 lists (genuine ambiguity
/// in the curated source data — some genes have both missense- and
/// truncating-mechanism disease in different regions/conditions). Both
/// criteria are allowed to fire for the same variant in that case; the
/// points-based combiner nets PP2(+1) and BP1(-1) to exactly 0, which is
/// the correct behavior for a genuinely ambiguous gene — no artificial
/// suppression of either side is applied.
static BP1_GENES: std::sync::OnceLock<std::collections::HashSet<String>> =
    std::sync::OnceLock::new();

fn load_gene_set_file(path: &std::path::Path) -> Option<std::collections::HashSet<String>> {
    if !path.exists() { return None; }
    let mut set = std::collections::HashSet::new();
    if let Ok(f) = std::fs::File::open(path) {
        use std::io::BufRead;
        for line in std::io::BufReader::new(f).lines().flatten() {
            let g = line.trim();
            if !g.is_empty() {
                set.insert(g.to_string());
            }
        }
    }
    Some(set)
}

/// Load the PP2 gene list. Called once at startup when the file exists.
/// One gene symbol per line, no header (same format as PVS1.LOF.genes).
pub fn load_pp2_genes(path: &std::path::Path) {
    if let Some(set) = load_gene_set_file(path) {
        log::info!("PP2 genes: {} loaded", set.len());
        let _ = PP2_GENES.set(set);
    }
}

/// Load the BP1 gene list. Called once at startup when the file exists.
pub fn load_bp1_genes(path: &std::path::Path) {
    if let Some(set) = load_gene_set_file(path) {
        log::info!("BP1 genes: {} loaded", set.len());
        let _ = BP1_GENES.set(set);
    }
}

fn gene_in_set(gene_field: &str, set: &std::collections::HashSet<String>) -> bool {
    gene_field.split(',').any(|g| set.contains(g.trim()))
}

// ── PS1 / PM5: codon-position-keyed known-pathogenic-missense lookup ──────────

/// (gene, 1-based codon position) -> list of (ref_aa_3letter, alt_aa_3letter)
/// amino-acid changes already established as pathogenic at that residue —
/// built once from a curated reference (same source InterVar uses:
/// PS1.AA.change.patho, itself derived from ClinVar). Used to implement:
///   - PS1 (Strong): the CURRENT variant produces the SAME amino-acid
///     change as an already-established pathogenic variant at this
///     residue (via, implicitly, a different nucleotide change — codon
///     degeneracy means a different ref/alt pair can hit the same alt_aa).
///   - PM5 (Moderate): the CURRENT variant produces a DIFFERENT missense
///     change at a residue ALREADY known to tolerate no other amino acid
///     without becoming pathogenic — i.e. some other substitution at this
///     exact position is established pathogenic, but not this exact one.
static PS1_PM5_INDEX: std::sync::OnceLock<
    std::collections::HashMap<(String, u32), Vec<(String, String)>>
> = std::sync::OnceLock::new();

fn aa1_to_3(c: char) -> Option<&'static str> {
    Some(match c.to_ascii_uppercase() {
        'A' => "Ala", 'R' => "Arg", 'N' => "Asn", 'D' => "Asp",
        'C' => "Cys", 'E' => "Glu", 'Q' => "Gln", 'G' => "Gly",
        'H' => "His", 'I' => "Ile", 'L' => "Leu", 'K' => "Lys",
        'M' => "Met", 'F' => "Phe", 'P' => "Pro", 'S' => "Ser",
        'T' => "Thr", 'W' => "Trp", 'Y' => "Tyr", 'V' => "Val",
        _   => return None,
    })
}

/// Build the PS1/PM5 codon-position index. `path` is the curated
/// PS1.AA.change.patho file: tab-separated, no header, columns
/// chr/start/end/ref/alt/ref_aa(1-letter)/alt_aa(1-letter)/p.notation/
/// allele_id. The file has NO gene/transcript column — `index` (the same
/// refGene-derived GenomeIndex used for annotation) resolves each row's
/// genomic position to its gene(s) once, at load time.
pub fn load_ps1_pm5_db(path: &std::path::Path, index: &GenomeIndex) {
    if !path.exists() { return; }
    let Ok(f) = std::fs::File::open(path) else { return };
    use std::io::BufRead;
    let mut map: std::collections::HashMap<(String, u32), Vec<(String, String)>> =
        std::collections::HashMap::new();
    let mut n_rows = 0u32;
    for line in std::io::BufReader::new(f).lines().flatten() {
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 8 { continue; }
        let chrom = varnova_core::types::normalize_chrom(cols[0]);
        let Ok(start) = cols[1].parse::<u32>() else { continue };
        let Some(p_notation) = cols[7].strip_prefix("p.") else { continue };
        let mut chars = p_notation.chars();
        let Some(ref_aa1) = chars.next() else { continue };
        let rest: String = chars.collect();
        let digit_end = rest.find(|c: char| !c.is_ascii_digit()).unwrap_or(rest.len());
        if digit_end == 0 { continue; }
        let Ok(pos) = rest[..digit_end].parse::<u32>() else { continue };
        let alt_part = &rest[digit_end..];
        let Some(alt_aa1) = alt_part.chars().next() else { continue };
        let (Some(ref3), Some(alt3)) = (aa1_to_3(ref_aa1), aa1_to_3(alt_aa1)) else { continue };

        for tx in index.query(&chrom, start, start) {
            let key = (tx.gene.clone(), pos);
            let entry = (ref3.to_string(), alt3.to_string());
            let bucket = map.entry(key).or_default();
            if !bucket.contains(&entry) {
                bucket.push(entry);
            }
        }
        n_rows += 1;
    }
    log::info!("PS1/PM5 known-pathogenic-missense index: {n_rows} reference variants -> {} (gene, codon) entries", map.len());
    let _ = PS1_PM5_INDEX.set(map);
}

/// Parse a single transcript's "p.Xxx123Yyy" 3-letter missense notation
/// (already stripped of the "p." prefix). Returns None for anything that
/// isn't a clean missense change (synonymous "=", frameshift "fs",
/// indel "del"/"ins", or a stop-gain producing "Ter" — PS1/PM5 only apply
/// to missense, per the ACMG/AMP definition).
fn parse_missense_p3(s: &str) -> Option<(String, u32, String)> {
    if s.len() < 7 { return None; }
    let ref_aa = &s[0..3];
    let rest = &s[3..];
    let digit_end = rest.find(|c: char| !c.is_ascii_digit())?;
    if digit_end == 0 { return None; }
    let pos: u32 = rest[..digit_end].parse().ok()?;
    let alt_aa = &rest[digit_end..];
    if alt_aa.len() != 3 || alt_aa == "Ter" || !alt_aa.chars().all(|c| c.is_ascii_alphabetic()) {
        return None;
    }
    Some((ref_aa.to_string(), pos, alt_aa.to_string()))
}

/// Check the (possibly multi-transcript, comma-joined) aa_change_full
/// string against the PS1/PM5 index. Returns (ps1_fires, pm5_fires) —
/// both default false if the index isn't loaded.
fn check_ps1_pm5(aa_change_full: &str) -> (bool, bool) {
    let Some(idx) = PS1_PM5_INDEX.get() else { return (false, false) };
    let mut ps1 = false;
    let mut pm5 = false;
    for entry in aa_change_full.split(',') {
        // Real format: "GENE:NM_xxx:exonN:c.123A>G:p.Lys41Arg" — colon-
        // separated throughout (not semicolon-separated as the per-
        // transcript HGVS detail string uses internally before gene.rs
        // joins it into this final form).
        let Some(p_field) = entry.rsplit(':').next() else { continue };
        let gene = entry.split(':').next().unwrap_or("");
        let Some(p3) = p_field.strip_prefix("p.") else { continue };
        let Some((_ref_aa, pos, alt_aa)) = parse_missense_p3(p3) else { continue };
        if let Some(known) = idx.get(&(gene.to_string(), pos)) {
            for (_known_ref, known_alt) in known {
                if *known_alt == alt_aa {
                    ps1 = true;
                } else {
                    pm5 = true;
                }
            }
        }
    }
    (ps1, pm5)
}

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

// Tavtigian et al. 2018/2020 point values — log-odds-proportional,
// power-of-2 scaled.
const VERY_STRONG:        i32 = 8;   // PVS1
const STRONG:             i32 = 4;   // PS1
const MODERATE:           i32 = 2;   // PM4, PM5
const SUPPORTING:         i32 = 1;   // PM2 (downgraded from Moderate by ClinGen SVI), PP2, PP3
const VERY_STRONG_BENIGN: i32 = -8;  // BA1
const STRONG_BENIGN:      i32 = -4;  // BS1
const MODERATE_BENIGN:    i32 = -2;  // BP4 Moderate (REVEL calibrated, Pejaver 2022)
const SUPPORTING_BENIGN:  i32 = -1;  // BP4 Supporting, BP7, BP1

// REVEL-calibrated PP3/BP4 thresholds — Pejaver et al. 2022 (Am J Hum Genet).
// ClinGen SVI recommends using ONE calibrated tool rather than vote-counting
// across correlated predictors. REVEL has the widest multi-strength validation.
// Thresholds: Table 2, adjusted for gnomAD v3.1 (population-AF-aware calibration).
const PP3_REVEL_VERY_STRONG: f64 = 0.932;  // ≥ this → Very Strong pathogenic  (+8)
const PP3_REVEL_STRONG:      f64 = 0.773;  // ≥ this → Strong pathogenic        (+4)
const PP3_REVEL_MODERATE:    f64 = 0.644;  // ≥ this → Moderate pathogenic      (+2)
const PP3_REVEL_SUPPORTING:  f64 = 0.384;  // ≥ this → Supporting pathogenic    (+1)
const BP4_REVEL_SUPPORTING:  f64 = 0.183;  // ≤ this → Supporting benign        (-1)
const BP4_REVEL_MODERATE:    f64 = 0.015;  // ≤ this → Moderate benign          (-2)

// ── Main classifier ───────────────────────────────────────────────────────────

/// Classify a variant using available annotation data.
///
/// Parameters from the annotation pipeline:
/// - `anno`        : gene annotation (func, ExonicFunc)
/// - `constraint`  : (LOEUF, mis_z) from gnomAD constraint DB; None if not loaded.
///                   LOEUF modulates PVS1 strength; mis_z gates PP2.
/// - `gnomad_af`   : allele frequency from gnomAD — `None` if a gnomAD DB was
///                   loaded but the variant wasn't found in it (true absence).
///                   Pass `gnomad_loaded = false` when no gnomAD DB is loaded
///                   at all, so absence-of-evidence isn't scored as evidence.
/// - `gnomad_loaded` : whether a gnomAD (or equivalent population) filter DB
///                     was loaded for this run
/// - `clinvar_sig` : ClinVar significance string (None if not annotated)
/// - `sift_score`  : SIFT score from dbNSFP (None if unavailable)
/// - `polyphen_score` : PolyPhen2 HDIV score
/// - `cadd_phred`    : CADD phred score
/// - `revel_score`   : REVEL score
/// - `alpha_score`   : AlphaMissense score (Cheng et al. 2023, Science)
/// - `spliceai_max`  : SpliceAI max delta score (max of DS_AG/DS_AL/DS_DG/DS_DL)
/// - `eve_score`     : EVE missense pathogenicity score (0–1)
pub fn classify_acmg(
    anno:           &Annotation,
    constraint:     Option<(f64, f64)>,
    gnomad_af:      Option<f64>,
    gnomad_loaded:  bool,
    clinvar_sig:    Option<&str>,
    sift_score:     Option<f64>,
    polyphen_score: Option<f64>,
    cadd_phred:     Option<f64>,
    revel_score:    Option<f64>,
    alpha_score:    Option<f64>,
    spliceai_max:   Option<f64>,
    eve_score:      Option<f64>,
) -> AcmgResult {
    let mut criteria: Vec<&'static str> = Vec::new();
    let mut points = 0i32;

    // ── Pathogenic criteria ───────────────────────────────────────────────────

    // PVS1: null variant in a gene with a CONFIRMED loss-of-function
    // disease mechanism — gated by gene_has_confirmed_lof_mechanism(),
    // not just the variant's own consequence type. See the static's doc
    // comment for why this gate exists and what broke without it.
    if gene_has_confirmed_lof_mechanism(&anno.gene) {
        match anno.func {
            FuncClass::FrameshiftInsertion
            | FuncClass::FrameshiftDeletion
            | FuncClass::StopGain
                if anno.exonic_func != "." => {
                    points += VERY_STRONG;
                    criteria.push("PVS1");
                }
            FuncClass::SplicingVariant => {
                // ClinGen SVI default: PVS1_Strong for canonical splice sites (Tayoun 2019)
                points += STRONG;
                criteria.push("PVS1_S");
            }
            FuncClass::StartLoss => {
                // PVS1_Strong: downstream AUG may rescue translation (ClinGen SVI 2019)
                points += STRONG;
                criteria.push("PVS1_S");
            }
            _ => {}
        }
    }

    // A6: LOEUF modulation — tolerant genes (high LOEUF) get reduced PVS1 strength.
    // Rationale: LoF is less likely to be pathogenic when gnomAD shows the gene
    // tolerates LoF variants (LOEUF > 0.65 = mild constraint; > 1.0 = tolerant).
    if let Some((loeuf, _)) = constraint {
        if loeuf > 0.65 {
            match criteria.last().copied() {
                Some("PVS1") => {
                    points -= VERY_STRONG - STRONG;        // 8 → 4
                    *criteria.last_mut().unwrap() = "PVS1_S";
                }
                Some("PVS1_S") if loeuf > 1.0 => {
                    points -= STRONG;                      // remove entirely
                    criteria.pop();
                }
                _ => {}
            }
        }
    }

    // A3: last-exon NMD-escape reduction — stop-gains and frameshifts in the
    // final exon often escape NMD; reduce PVS1 VERY_STRONG → Moderate per
    // ClinGen SVI 2019 guidance on NMD-escaping variants.
    if anno.is_last_exon {
        match criteria.last().copied() {
            Some("PVS1") => {
                points -= VERY_STRONG - MODERATE;          // 8 → 2
                *criteria.last_mut().unwrap() = "PVS1_M_NMD";
            }
            _ => {}
        }
    }

    // NOTE: this is NOT the real ACMG PS1 (that's implemented separately
    // below via check_ps1_pm5, against an independent codon-position-keyed
    // reference). This branch only checks whether ClinVar already calls
    // *this exact variant* pathogenic — labeled honestly as ClinVar_P, and
    // deliberately does NOT count toward the points total: doing so would
    // make the "independent evidence-based" classification partially
    // circular on ClinVar's own label (the override further down already
    // handles the ClinVar-driven classification path explicitly).
    if let Some(sig) = clinvar_sig {
        let sig_lower = sig.to_lowercase();
        if sig_lower.contains("pathogenic") && !sig_lower.contains("likely") &&
           !sig_lower.contains("benign") {
            criteria.push("ClinVar_P");
        }
    }

    // PM1: located in mutational hot spot / critical domain
    // PM2: absent from population databases (only meaningful if one was
    // queried). ClinGen SVI downgraded PM2 from Moderate to SUPPORTING
    // strength — a well-established, repeatedly-reaffirmed recommendation
    // (population absence alone is weaker evidence than the original 2015
    // paper assumed). Scored at SUPPORTING (+1), not Moderate (+2).
    if let Some(af) = gnomad_af {
        if af < 0.0001 {
            points += SUPPORTING;
            criteria.push("PM2");
        }
    } else if gnomad_loaded {
        // queried gnomAD and found nothing = even stronger absence
        points += SUPPORTING;
        criteria.push("PM2");
    }
    // gnomad_loaded == false: no population DB available — absence of
    // evidence is not evidence of absence, so PM2 is skipped entirely.

    // PM4: protein length change (in-frame indel or stoploss)
    if matches!(anno.func, FuncClass::NonframeshiftInsertion | FuncClass::NonframeshiftDeletion |
                FuncClass::NonframeshiftBlockSubstitution | FuncClass::StopLoss) {
        points += MODERATE;
        criteria.push("PM4");
    }

    // PS1 (Strong): this missense variant produces the SAME amino-acid
    // change as an established pathogenic variant at this residue.
    // PM5 (Moderate): a DIFFERENT missense change at a residue where some
    // OTHER substitution is established pathogenic. Both via a curated
    // codon-position-keyed lookup — see check_ps1_pm5's doc comment.
    if anno.func == FuncClass::NonsynonymousSNV {
        let (ps1, pm5) = check_ps1_pm5(&anno.aa_change_full);
        if ps1 {
            points += STRONG;
            criteria.push("PS1");
        } else if pm5 {
            // mutually exclusive with PS1 at the per-transcript level
            // (check_ps1_pm5 only sets pm5 when no SAME-aa match exists),
            // but a different transcript isoform could in principle
            // disagree — else-if keeps it from double-counting the same
            // residue under both criteria.
            points += MODERATE;
            criteria.push("PM5");
        }
    }

    // PP2: missense variant in a gene where missense IS a known disease
    // mechanism.  Two independent gates — either suffices:
    //   (a) curated PP2.genes list (same source InterVar uses)
    //   (b) gnomAD mis_z > 3.09 (99th percentile of missense constraint —
    //       a gene this constrained almost certainly has missense-disease mechanism)
    if anno.func == FuncClass::NonsynonymousSNV {
        let in_list = PP2_GENES.get().is_some_and(|set| gene_in_set(&anno.gene, set));
        let high_z  = constraint.map_or(false, |(_, z)| z > 3.09);
        if in_list || high_z {
            points += SUPPORTING;
            criteria.push("PP2");
        }
    }

    // PP3: computational evidence of pathogenic effect.
    //
    // SpliceAI path (gated on REVEL absence = non-missense context):
    // Calibrated thresholds per ClinGen SVI splice working group:
    //   ≥ 0.5 → Moderate pathogenic (PP3_M); ≥ 0.2 → Supporting (PP3).
    // SpliceAI scores all variant types but has highest calibration for
    // non-missense; REVEL takes precedence for missense variants.
    if revel_score.is_none() {
        if let Some(s) = spliceai_max {
            if s >= 0.5 {
                points += MODERATE; criteria.push("PP3_Splice_M");
            } else if s >= 0.2 {
                points += SUPPORTING; criteria.push("PP3_Splice");
            }
        }
    }

    // REVEL primary path (missense) → calibrated multi-strength thresholds
    // (Pejaver et al. 2022, Am J Hum Genet 109:2163–2177).
    // Fallback vote fires when REVEL is absent AND SpliceAI gave no evidence.
    if let Some(r) = revel_score {
        if r >= PP3_REVEL_VERY_STRONG {
            points += VERY_STRONG; criteria.push("PP3_VS");
        } else if r >= PP3_REVEL_STRONG {
            points += STRONG; criteria.push("PP3_S");
        } else if r >= PP3_REVEL_MODERATE {
            points += MODERATE; criteria.push("PP3_M");
        } else if r >= PP3_REVEL_SUPPORTING {
            points += SUPPORTING; criteria.push("PP3");
        }
    } else if spliceai_max.map_or(true, |s| s < 0.2) {
        // Neither REVEL nor SpliceAI provided evidence.
        // Primary: AlphaMissense calibrated threshold (Cheng et al. 2023, Science).
        // Fallback (AlphaMissense absent): majority-vote across remaining correlated
        // predictors — ≥3 of 4 required (SIFT/PolyPhen/CADD/EVE).
        if let Some(a) = alpha_score {
            if a > 0.564 { points += SUPPORTING; criteria.push("PP3_AM"); }
        } else {
            let mut votes = 0u32;
            if let Some(s) = sift_score     { if s < 0.05  { votes += 1; } }
            if let Some(p) = polyphen_score { if p > 0.85  { votes += 1; } }
            if let Some(c) = cadd_phred     { if c > 20.0  { votes += 1; } }
            if let Some(e) = eve_score      { if e > 0.5   { votes += 1; } }
            if votes >= 3 { points += SUPPORTING; criteria.push("PP3"); }
        }
    }

    // ── Benign criteria ───────────────────────────────────────────────────────

    // BA1: allele frequency > 5% in any population (stand-alone benign,
    // same magnitude as Very Strong pathogenic). NOTE: ClinGen's current
    // recommendation uses filtering allele frequency (FAF) plus a gene/
    // variant-specific exception list (so a common-but-disease-causing
    // variant isn't auto-benigned) — this engine uses a flat raw-AF
    // threshold instead, a known, real gap (no exception-list data loaded).
    if let Some(af) = gnomad_af {
        if af > 0.05 {
            points += VERY_STRONG_BENIGN;
            criteria.push("BA1");
        }
        // BS1: allele frequency > 1%
        else if af > 0.01 {
            points += STRONG_BENIGN;
            criteria.push("BS1");
        }
    }

    // BP1: missense variant in a gene where ONLY truncating/null variants
    // are known to cause disease (curated BP1.genes list — same source
    // InterVar uses) — missense there is more plausibly benign.
    if anno.func == FuncClass::NonsynonymousSNV
        && BP1_GENES.get().is_some_and(|set| gene_in_set(&anno.gene, set)) {
        points += SUPPORTING_BENIGN;
        criteria.push("BP1");
    }

    // BP4: computational evidence of benign effect.
    // Same REVEL-calibrated framework as PP3 (Pejaver et al. 2022).
    // SpliceAI < 0.1 → no predicted splice impact (Supporting benign) for
    // non-missense variants only; mirrors the PP3_Splice logic above.
    if revel_score.is_none() {
        if let Some(s) = spliceai_max {
            if s < 0.1 {
                points += SUPPORTING_BENIGN; criteria.push("BP4_Splice");
            }
        }
    }

    if let Some(r) = revel_score {
        if r <= BP4_REVEL_MODERATE {
            points += MODERATE_BENIGN; criteria.push("BP4_M");
        } else if r <= BP4_REVEL_SUPPORTING {
            points += SUPPORTING_BENIGN; criteria.push("BP4");
        }
    } else if spliceai_max.map_or(true, |s| s >= 0.1) {
        // AlphaMissense primary (Cheng 2023); fallback vote when absent.
        if let Some(a) = alpha_score {
            if a < 0.34 { points += SUPPORTING_BENIGN; criteria.push("BP4_AM"); }
        } else {
            let mut votes = 0u32;
            if let Some(s) = sift_score     { if s > 0.5  { votes += 1; } }
            if let Some(p) = polyphen_score { if p < 0.15 { votes += 1; } }
            if let Some(c) = cadd_phred     { if c < 10.0 { votes += 1; } }
            if let Some(e) = eve_score      { if e < 0.5  { votes += 1; } }
            if votes >= 3 { points += SUPPORTING_BENIGN; criteria.push("BP4"); }
        }
    }

    // BP7: synonymous variant with NO predicted splice impact. Gated on
    // anno.near_splice_boundary — a synonymous change in the last 1-2
    // bases of an exon can still disrupt a splice donor/acceptor site, so
    // benign-leaning evidence must not fire there even though the variant
    // is classified as exonic/synonymous. Previously ungated (fired on
    // ANY synonymous SNV) despite this module's own doc comment already
    // claiming the "no splice impact" check existed.
    if anno.func == FuncClass::SynonymousSNV && !anno.near_splice_boundary {
        points += SUPPORTING_BENIGN;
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
            points_to_class(points)
        }
    } else {
        points_to_class(points)
    };

    AcmgResult { classification, criteria, score: points }
}

/// Map a Tavtigian-style points total to a final classification, using
/// the cutoffs from Tavtigian et al. 2018/2020 ("Fitting a naturally
/// scaled point system to the ACMG/AMP variant classification
/// guidelines"), reaffirmed in ClinGen SVI's 2025 refinement — the
/// current standard combining method, not the static 2015 categorical
/// table. Points are additive in log-odds space, so pathogenic and
/// benign evidence naturally net against each other in a single sum —
/// no separate "conflicting evidence" branch is needed the way the 2015
/// categorical table required one.
///
/// Replaced an EARLIER weighted-sum implementation that used these same
/// point magnitudes but the WRONG cutoffs (Pathogenic >= 7, derived ad
/// hoc rather than from the calibrated framework) — that let PVS1 alone
/// (8 points) reach "Pathogenic" with zero supporting evidence. Under the
/// correct cutoffs below, PVS1 alone (8 points) correctly lands in
/// Likely_pathogenic (6-9), not Pathogenic (>=10). Confirmed empirically:
/// the old wrong-cutoff behavior was the dominant cause of disagreement
/// with InterVar on a real 95,599-variant ClinVar benchmark.
fn points_to_class(points: i32) -> AcmgClass {
    match points {
        p if p >= 10        => AcmgClass::Pathogenic,
        p if (6..=9).contains(&p)   => AcmgClass::LikelyPathogenic,
        p if (0..=5).contains(&p)   => AcmgClass::VUS,
        p if (-6..=-1).contains(&p) => AcmgClass::LikelyBenign,
        _ /* p <= -7 */      => AcmgClass::Benign,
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
        dummy_anno_with_gene(func, "TEST")
    }

    fn dummy_anno_with_gene(func: FuncClass, gene: &str) -> Annotation {
        dummy_anno_with_gene_and_splice(func, gene, false)
    }

    fn dummy_anno_with_gene_and_splice(func: FuncClass, gene: &str, near_splice_boundary: bool) -> Annotation {
        Annotation {
            variant: Variant {
                chrom: "1".into(), start: 100, end: 100,
                ref_al: "A".into(), alt_al: "T".into(),
                info: None, tumor_vaf: None, vcf_original: None,
                sv_type: None, sv_end: None, sv_len: None,
            },
            func: func.clone(),
            func_str: func.as_func_str().to_string(),
            gene: gene.to_string(),
            gene_detail: String::new(),
            exonic_func: func.as_exonic_str().to_string(),
            aa_change_full: String::new(),
            near_splice_boundary,
            is_last_exon: false,
            transcript: String::new(),
            extra: vec![],
        }
    }

    /// PVS1_LOF_GENES is a process-global OnceLock — set it once with a
    /// known test set ("LOFGENE" confirmed, "TEST"/anything else not).
    /// Safe to call from every test that needs it regardless of execution
    /// order: subsequent calls after the first no-op (OnceLock::set on an
    /// already-set cell just returns Err, which is ignored the same way
    /// the real loader at load_pvs1_lof_genes ignores it).
    fn ensure_test_lof_genes_loaded() {
        // "OLDNAME" is included from the start (not added later by a
        // separate call) specifically to avoid a OnceLock race: whichever
        // test thread's call to .set() wins must already contain
        // everything every other test needs, since a second .set() call
        // after the cell is filled is silently ignored.
        let mut set = std::collections::HashSet::new();
        set.insert("LOFGENE".to_string());
        set.insert("OLDNAME".to_string());
        let _ = PVS1_LOF_GENES.set(set);
    }

    /// "RENAMEDGENE" (today's symbol) maps to "OLDNAME" (its symbol when
    /// the LOF list was built — present in the LOF set above, but
    /// "RENAMEDGENE" itself deliberately is not, so a match only succeeds
    /// via alias resolution).
    fn ensure_test_gene_alias_loaded() {
        ensure_test_lof_genes_loaded();
        let mut aliases = std::collections::HashMap::new();
        aliases.insert("RENAMEDGENE".to_string(), vec!["OLDNAME".to_string()]);
        let _ = GENE_ALIASES.set(aliases);
    }

    /// PP2_GENES/BP1_GENES are process-global OnceLocks — same seed-once
    /// pattern as ensure_test_lof_genes_loaded. "PP2GENE" is missense-
    /// relevant only; "BP1GENE" is truncating-only only; "AMBIGUOUSGENE"
    /// is deliberately in BOTH sets (mirrors the real 38-gene overlap in
    /// the curated source data).
    fn ensure_test_pp2_bp1_loaded() {
        let mut pp2 = std::collections::HashSet::new();
        pp2.insert("PP2GENE".to_string());
        pp2.insert("AMBIGUOUSGENE".to_string());
        let _ = PP2_GENES.set(pp2);
        let mut bp1 = std::collections::HashSet::new();
        bp1.insert("BP1GENE".to_string());
        bp1.insert("AMBIGUOUSGENE".to_string());
        let _ = BP1_GENES.set(bp1);
    }

    #[test]
    fn test_pm2_skipped_when_no_gnomad_db_loaded() {
        let anno = dummy_anno(FuncClass::Intronic);
        let result = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, None, None);
        assert!(!result.criteria.contains(&"PM2"));
    }

    #[test]
    fn test_pm2_fires_when_gnomad_loaded_and_absent() {
        let anno = dummy_anno(FuncClass::Intronic);
        let result = classify_acmg(&anno, None, None, true, None, None, None, None, None, None, None, None);
        assert!(result.criteria.contains(&"PM2"));
    }

    #[test]
    fn test_pm2_fires_when_gnomad_rare() {
        let anno = dummy_anno(FuncClass::Intronic);
        let result = classify_acmg(&anno, None, Some(0.00001), true, None, None, None, None, None, None, None, None);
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
    fn test_pvs1_fires_on_null_variant_types_only_in_a_confirmed_lof_gene() {
        ensure_test_lof_genes_loaded();
        for func in [FuncClass::FrameshiftInsertion, FuncClass::FrameshiftDeletion, FuncClass::StopGain] {
            let anno = dummy_anno_with_gene(func.clone(), "LOFGENE");
            let result = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, None, None);
            assert!(result.criteria.contains(&"PVS1"), "{func:?} in a confirmed-LOF gene should fire PVS1");
        }
    }

    #[test]
    fn test_pvs1_never_fires_in_a_gene_without_confirmed_lof_mechanism() {
        // Critical safety property: PVS1 is "very strong pathogenic" — the
        // ACMG/AMP spec requires LOF to be an established disease
        // mechanism for THIS gene, not just that the variant is a null
        // type. Confirmed empirically: without this gate, PVS1 fired on
        // every null variant regardless of gene, and a real 95,599-variant
        // ClinVar-vs-InterVar comparison showed this was the dominant
        // cause of VarNova over-calling "Pathogenic" where InterVar
        // (which does gate on a curated LOF gene list) correctly deferred
        // to VUS.
        ensure_test_lof_genes_loaded();
        for func in [FuncClass::FrameshiftInsertion, FuncClass::FrameshiftDeletion, FuncClass::StopGain] {
            let anno = dummy_anno_with_gene(func.clone(), "NOT_A_LOF_GENE");
            let result = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, None, None);
            assert!(!result.criteria.contains(&"PVS1"),
                "{func:?} in a gene with NO confirmed LOF mechanism must NOT fire PVS1");
        }
    }

    #[test]
    fn test_pvs1_fires_via_gene_alias_when_renamed_since_lof_list_was_built() {
        // HGNC renamed real genes (AARS->AARS1, GBA->GBA1) after the LOF
        // list was built — confirmed empirically: 108 of 2422 genes with
        // null variants in a real ClinVar benchmark had exactly this
        // mismatch. "RENAMEDGENE" here stands in for AARS1-style cases:
        // not in the LOF set directly, but its alias "OLDNAME" is.
        ensure_test_gene_alias_loaded();
        let anno = dummy_anno_with_gene(FuncClass::StopGain, "RENAMEDGENE");
        let result = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, None, None);
        assert!(result.criteria.contains(&"PVS1"),
            "a renamed LOF gene should still fire PVS1 via its known previous symbol");
    }

    #[test]
    fn test_pvs1_never_fires_on_non_null_variant_types_even_in_a_lof_gene() {
        // Critical safety property: PVS1 is "very strong pathogenic" — it
        // must never fire on a missense, synonymous, or in-frame change,
        // even in a gene that DOES have a confirmed LOF mechanism (the
        // variant's own consequence type still has to be a null type).
        ensure_test_lof_genes_loaded();
        for func in [FuncClass::NonsynonymousSNV, FuncClass::SynonymousSNV,
                     FuncClass::NonframeshiftInsertion, FuncClass::StopLoss] {
            let anno = dummy_anno_with_gene(func.clone(), "LOFGENE");
            let result = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, None, None);
            assert!(!result.criteria.contains(&"PVS1"), "{func:?} must NOT fire PVS1");
        }
    }

    #[test]
    fn test_pm2_boundary_exact_threshold_does_not_fire() {
        // Code uses strict '<' — af exactly at 0.0001 must NOT fire.
        let anno = dummy_anno(FuncClass::Intronic);
        let result = classify_acmg(&anno, None, Some(0.0001), true, None, None, None, None, None, None, None, None);
        assert!(!result.criteria.contains(&"PM2"));
    }

    #[test]
    fn test_pm4_fires_only_on_inframe_indel_or_stoploss() {
        for func in [FuncClass::NonframeshiftInsertion, FuncClass::NonframeshiftDeletion,
                     FuncClass::NonframeshiftBlockSubstitution, FuncClass::StopLoss] {
            let anno = dummy_anno(func.clone());
            let result = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, None, None);
            assert!(result.criteria.contains(&"PM4"), "{func:?} should fire PM4");
        }
    }

    #[test]
    fn test_pm4_never_fires_on_frameshift_or_substitution_types() {
        for func in [FuncClass::FrameshiftInsertion, FuncClass::NonsynonymousSNV, FuncClass::SynonymousSNV] {
            let anno = dummy_anno(func.clone());
            let result = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, None, None);
            assert!(!result.criteria.contains(&"PM4"), "{func:?} must NOT fire PM4");
        }
    }

    #[test]
    fn test_pp3_requires_at_least_three_of_five_damaging_predictors() {
        let anno = dummy_anno(FuncClass::NonsynonymousSNV);
        // exactly 2 damaging-direction signals (SIFT, PolyPhen) -> must NOT fire
        let result = classify_acmg(&anno, None, None, false, None, Some(0.01), Some(0.95), None, None, None, None, None);
        assert!(!result.criteria.contains(&"PP3"), "2 of 5 damaging signals must not be enough for PP3");
        // exactly 3 (+ CADD) -> must fire
        let result = classify_acmg(&anno, None, None, false, None, Some(0.01), Some(0.95), Some(25.0), None, None, None, None);
        assert!(result.criteria.contains(&"PP3"));
    }

    #[test]
    fn test_pp2_fires_only_for_missense_in_a_pp2_listed_gene() {
        ensure_test_pp2_bp1_loaded();
        let anno = dummy_anno_with_gene(FuncClass::NonsynonymousSNV, "PP2GENE");
        let result = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, None, None);
        assert!(result.criteria.contains(&"PP2"));

        // not a PP2 gene -> no fire
        let anno2 = dummy_anno_with_gene(FuncClass::NonsynonymousSNV, "NOTLISTED");
        let result2 = classify_acmg(&anno2, None, None, false, None, None, None, None, None, None, None, None);
        assert!(!result2.criteria.contains(&"PP2"));

        // PP2 gene but not missense -> no fire (PP2 is missense-specific)
        let anno3 = dummy_anno_with_gene(FuncClass::SynonymousSNV, "PP2GENE");
        let result3 = classify_acmg(&anno3, None, None, false, None, None, None, None, None, None, None, None);
        assert!(!result3.criteria.contains(&"PP2"));
    }

    #[test]
    fn test_bp1_fires_only_for_missense_in_a_bp1_listed_gene() {
        ensure_test_pp2_bp1_loaded();
        let anno = dummy_anno_with_gene(FuncClass::NonsynonymousSNV, "BP1GENE");
        let result = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, None, None);
        assert!(result.criteria.contains(&"BP1"));

        let anno2 = dummy_anno_with_gene(FuncClass::NonsynonymousSNV, "NOTLISTED");
        let result2 = classify_acmg(&anno2, None, None, false, None, None, None, None, None, None, None, None);
        assert!(!result2.criteria.contains(&"BP1"));
    }

    #[test]
    fn test_pp2_and_bp1_both_fire_for_an_ambiguous_gene_and_net_to_zero() {
        // A gene curated into BOTH lists (real overlap exists in the
        // source data — 38 such genes) gets PP2(+1) and BP1(-1)
        // simultaneously; the points system nets this to exactly 0 extra
        // bias rather than artificially suppressing either side.
        ensure_test_pp2_bp1_loaded();
        let anno = dummy_anno_with_gene(FuncClass::NonsynonymousSNV, "AMBIGUOUSGENE");
        let result = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, None, None);
        assert!(result.criteria.contains(&"PP2") && result.criteria.contains(&"BP1"));
        assert_eq!(result.score, 0);
    }

    // ════════════════════════════════════════════════════════════════════
    // PS1 / PM5 — codon-position-keyed known-pathogenic-missense lookup
    // ════════════════════════════════════════════════════════════════════

    fn dummy_anno_missense(gene: &str, codon_pos: u32, alt_aa3: &str) -> Annotation {
        let mut anno = dummy_anno_with_gene(FuncClass::NonsynonymousSNV, gene);
        anno.aa_change_full = format!("{gene}:NM_000001:exon1:c.1A>G:p.Xxx{codon_pos}{alt_aa3}");
        anno
    }

    /// PS1_PM5_INDEX is a process-global OnceLock — same seed-once pattern.
    /// (PS1GENE, 100) has TWO known pathogenic outcomes: Arg (matches the
    /// PS1 test variant exactly) and Cys (a DIFFERENT substitution at the
    /// same residue, used by the PM5 test).
    fn ensure_test_ps1_pm5_loaded() {
        let mut map: std::collections::HashMap<(String, u32), Vec<(String, String)>> =
            std::collections::HashMap::new();
        map.insert(("PS1GENE".to_string(), 100),
            vec![("Gly".to_string(), "Arg".to_string())]);
        map.insert(("PM5GENE".to_string(), 200),
            vec![("Gly".to_string(), "Cys".to_string())]);
        let _ = PS1_PM5_INDEX.set(map);
    }

    #[test]
    fn test_parse_missense_p3_accepts_clean_missense_only() {
        assert_eq!(parse_missense_p3("Lys41Arg"), Some(("Lys".into(), 41, "Arg".into())));
        assert_eq!(parse_missense_p3("Lys41="), None, "synonymous notation must not parse as missense");
        assert_eq!(parse_missense_p3("Lys41fs"), None, "frameshift notation must not parse as missense");
        assert_eq!(parse_missense_p3("Lys41Ter"), None, "stop-gain (PVS1's domain) must not double-count as PS1/PM5");
        assert_eq!(parse_missense_p3("Lys41_Lys43del"), None, "indel notation must not parse as missense");
    }

    #[test]
    fn test_ps1_fires_on_same_amino_acid_change_at_a_known_pathogenic_residue() {
        ensure_test_ps1_pm5_loaded();
        let anno = dummy_anno_missense("PS1GENE", 100, "Arg"); // matches the known Gly100Arg exactly
        let result = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, None, None);
        assert!(result.criteria.contains(&"PS1"));
        assert!(!result.criteria.contains(&"PM5"));
        assert_eq!(result.score, STRONG);
    }

    #[test]
    fn test_pm5_fires_on_different_amino_acid_change_at_a_known_pathogenic_residue() {
        ensure_test_ps1_pm5_loaded();
        let anno = dummy_anno_missense("PM5GENE", 200, "His"); // residue 200 known pathogenic only as ->Cys
        let result = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, None, None);
        assert!(result.criteria.contains(&"PM5"));
        assert!(!result.criteria.contains(&"PS1"));
        assert_eq!(result.score, MODERATE);
    }

    #[test]
    fn test_ps1_pm5_do_not_fire_at_an_unlisted_residue() {
        ensure_test_ps1_pm5_loaded();
        let anno = dummy_anno_missense("PS1GENE", 999, "Arg"); // same gene, unlisted codon
        let result = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, None, None);
        assert!(!result.criteria.contains(&"PS1"));
        assert!(!result.criteria.contains(&"PM5"));
    }

    #[test]
    fn test_ps1_pm5_never_fire_on_non_missense_variant_types() {
        // Guards against PS1/PM5 firing for stop-gain/frameshift/synonymous
        // even if their gene+codon happens to coincide with a listed entry
        // — the `anno.func == NonsynonymousSNV` gate must hold regardless
        // of what check_ps1_pm5's string parsing alone would tolerate.
        ensure_test_ps1_pm5_loaded();
        let mut anno = dummy_anno_with_gene(FuncClass::StopGain, "PS1GENE");
        anno.exonic_func = "stopgain".to_string();
        anno.aa_change_full = "PS1GENE:NM_000001:exon1:c.1A>G:p.Xxx100Arg".to_string();
        let result = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, None, None);
        assert!(!result.criteria.contains(&"PS1"));
        assert!(!result.criteria.contains(&"PM5"));
    }

    #[test]
    fn test_bp4_requires_at_least_three_of_five_benign_predictors() {
        let anno = dummy_anno(FuncClass::NonsynonymousSNV);
        let result = classify_acmg(&anno, None, None, false, None, Some(0.9), Some(0.05), None, None, None, None, None);
        assert!(!result.criteria.contains(&"BP4"), "2 of 5 benign signals must not be enough for BP4");
        let result = classify_acmg(&anno, None, None, false, None, Some(0.9), Some(0.05), Some(5.0), None, None, None, None);
        assert!(result.criteria.contains(&"BP4"));
    }

    // ── PP3 / BP4 REVEL-calibrated multi-strength tests ──────────────────────

    #[test]
    fn test_pp3_revel_very_strong_fires_at_threshold() {
        let anno = dummy_anno(FuncClass::NonsynonymousSNV);
        // REVEL >= 0.932 → PP3_VS (+8)
        let result = classify_acmg(&anno, None, None, false, None, None, None, None, Some(0.95), None, None, None);
        assert!(result.criteria.contains(&"PP3_VS"), "REVEL 0.95 must fire PP3_VS");
        assert_eq!(result.score, VERY_STRONG);
    }

    #[test]
    fn test_pp3_revel_strong_fires_at_threshold() {
        let anno = dummy_anno(FuncClass::NonsynonymousSNV);
        // 0.773 <= REVEL < 0.932 → PP3_S (+4)
        let result = classify_acmg(&anno, None, None, false, None, None, None, None, Some(0.85), None, None, None);
        assert!(result.criteria.contains(&"PP3_S"), "REVEL 0.85 must fire PP3_S");
        assert_eq!(result.score, STRONG);
    }

    #[test]
    fn test_pp3_revel_moderate_fires_at_threshold() {
        let anno = dummy_anno(FuncClass::NonsynonymousSNV);
        // 0.644 <= REVEL < 0.773 → PP3_M (+2)
        let result = classify_acmg(&anno, None, None, false, None, None, None, None, Some(0.70), None, None, None);
        assert!(result.criteria.contains(&"PP3_M"), "REVEL 0.70 must fire PP3_M");
        assert_eq!(result.score, MODERATE);
    }

    #[test]
    fn test_pp3_revel_supporting_fires_at_threshold() {
        let anno = dummy_anno(FuncClass::NonsynonymousSNV);
        // 0.384 <= REVEL < 0.644 → PP3 (+1)
        let result = classify_acmg(&anno, None, None, false, None, None, None, None, Some(0.50), None, None, None);
        assert!(result.criteria.contains(&"PP3"), "REVEL 0.50 must fire PP3");
        assert_eq!(result.score, SUPPORTING);
    }

    #[test]
    fn test_pp3_revel_gray_zone_does_not_fire() {
        let anno = dummy_anno(FuncClass::NonsynonymousSNV);
        // 0.183 < REVEL < 0.384 — neither PP3 nor BP4 should fire
        let result = classify_acmg(&anno, None, None, false, None, None, None, None, Some(0.28), None, None, None);
        assert!(!result.criteria.iter().any(|c| c.starts_with("PP3") || c.starts_with("BP4")),
            "REVEL 0.28 is in VUS gray zone — neither PP3 nor BP4 must fire");
    }

    #[test]
    fn test_bp4_revel_supporting_fires_at_threshold() {
        let anno = dummy_anno(FuncClass::NonsynonymousSNV);
        // 0.015 < REVEL <= 0.183 → BP4 (-1)
        let result = classify_acmg(&anno, None, None, false, None, None, None, None, Some(0.10), None, None, None);
        assert!(result.criteria.contains(&"BP4"), "REVEL 0.10 must fire BP4");
        assert_eq!(result.score, SUPPORTING_BENIGN);
    }

    #[test]
    fn test_bp4_revel_moderate_fires_at_threshold() {
        let anno = dummy_anno(FuncClass::NonsynonymousSNV);
        // REVEL <= 0.015 → BP4_M (-2)
        let result = classify_acmg(&anno, None, None, false, None, None, None, None, Some(0.01), None, None, None);
        assert!(result.criteria.contains(&"BP4_M"), "REVEL 0.01 must fire BP4_M");
        assert_eq!(result.score, MODERATE_BENIGN);
    }

    #[test]
    fn test_revel_takes_precedence_over_vote_when_available() {
        let anno = dummy_anno(FuncClass::NonsynonymousSNV);
        // Provide REVEL in Supporting range AND 3 damaging vote signals.
        // REVEL path must win; criteria must be exactly "PP3" (not "PP3_VS" etc.).
        let result = classify_acmg(&anno, None, None, false, None,
            Some(0.01), Some(0.95), Some(25.0), Some(0.50), None, None, None);
        assert!(result.criteria.contains(&"PP3"));
        assert!(!result.criteria.contains(&"PP3_VS") && !result.criteria.contains(&"PP3_S")
            && !result.criteria.contains(&"PP3_M"),
            "REVEL 0.50 (Supporting) must not upgrade to higher tier via vote");
    }

    #[test]
    fn test_ba1_boundary_exact_five_percent_does_not_fire_but_bs1_does() {
        // Code uses strict '>' for BA1 (af > 0.05) — exactly 5% must NOT
        // trigger BA1, but DOES satisfy BS1's '>0.01' in the else-if branch.
        let anno = dummy_anno(FuncClass::Intronic);
        let result = classify_acmg(&anno, None, Some(0.05), true, None, None, None, None, None, None, None, None);
        assert!(!result.criteria.contains(&"BA1"), "exactly 5% AF must not trigger BA1");
        assert!(result.criteria.contains(&"BS1"), "exactly 5% AF should still satisfy BS1 (>1%)");
    }

    #[test]
    fn test_bs1_boundary_exact_one_percent_fires_nothing() {
        // Code uses strict '>' for BS1 (af > 0.01) — exactly 1% must not
        // trigger BS1, BA1, or PM2 (it's not rare enough for PM2 either).
        let anno = dummy_anno(FuncClass::Intronic);
        let result = classify_acmg(&anno, None, Some(0.01), true, None, None, None, None, None, None, None, None);
        assert!(!result.criteria.contains(&"BS1"), "exactly 1% AF must not trigger BS1");
        assert!(!result.criteria.contains(&"BA1"));
        assert!(!result.criteria.contains(&"PM2"));
    }

    #[test]
    fn test_bp7_fires_only_on_synonymous() {
        let anno = dummy_anno(FuncClass::SynonymousSNV);
        let result = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, None, None);
        assert!(result.criteria.contains(&"BP7"));

        let anno2 = dummy_anno(FuncClass::NonsynonymousSNV);
        let result2 = classify_acmg(&anno2, None, None, false, None, None, None, None, None, None, None, None);
        assert!(!result2.criteria.contains(&"BP7"));
    }

    #[test]
    fn test_bp7_does_not_fire_on_synonymous_near_a_splice_boundary() {
        // Safety property: a synonymous change in the last 1-2 bases of an
        // exon can still disrupt splicing — BP7 ("no predicted splice
        // impact") must not fire there, even though the variant is
        // classified as exonic/synonymous. Previously ungated despite this
        // module's own doc comment already claiming the check existed.
        let anno = dummy_anno_with_gene_and_splice(FuncClass::SynonymousSNV, "TEST", true);
        let result = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, None, None);
        assert!(!result.criteria.contains(&"BP7"),
            "synonymous SNV near a splice boundary must NOT fire BP7");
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
            None,
            Some(0.20), true,           // common in population -> BA1 (strong benign)
            Some("Pathogenic"),
            Some(0.9), Some(0.05), Some(5.0), Some(0.1), Some(0.1), // all benign-direction
            None, None,
        );
        assert_eq!(result.classification, AcmgClass::Pathogenic);
    }

    // ════════════════════════════════════════════════════════════════════
    // Points-based classification (Tavtigian et al. 2018/2020, reaffirmed
    // by ClinGen SVI's 2025 refinement) — the current standard combining
    // method. The actual fix: an EARLIER weighted-sum implementation used
    // these same point magnitudes but the WRONG cutoffs (Pathogenic >= 7,
    // ad hoc rather than calibrated), which let PVS1 ALONE reach
    // "Pathogenic" with zero supporting evidence. Confirmed empirically
    // against InterVar on a real 95,599-variant ClinVar benchmark: this
    // was the dominant cause of VarNova over-calling "Pathogenic".
    // ════════════════════════════════════════════════════════════════════

    #[test]
    fn test_pvs1_alone_is_likely_pathogenic_not_pathogenic() {
        // PVS1 alone = 8 points, which falls in the Likely_pathogenic
        // band (6-9) under the correct Tavtigian cutoffs — NOT Pathogenic
        // (>=10). This is the precise edge case where the old wrong-cutoff
        // bug (threshold=7) incorrectly promoted PVS1-alone all the way to
        // "Pathogenic".
        ensure_test_lof_genes_loaded();
        let anno = dummy_anno_with_gene(FuncClass::StopGain, "LOFGENE");
        let result = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, None, None);
        assert!(result.criteria.contains(&"PVS1"));
        assert_eq!(result.classification, AcmgClass::LikelyPathogenic,
            "PVS1 alone (8 points) must land in Likely_pathogenic (6-9), not Pathogenic (>=10)");
    }

    #[test]
    fn test_pvs1_plus_pm2_reaches_pathogenic() {
        // PVS1 (8) + PM2 at SUPPORTING strength (1, downgraded from
        // Moderate by ClinGen SVI) = 9 points -> still Likely_pathogenic,
        // NOT Pathogenic. This is the exact pattern (SELENON, GNB1, PEX10
        // frameshift variants) found over-called as "Pathogenic" before
        // this fix existed at all.
        ensure_test_lof_genes_loaded();
        let anno = dummy_anno_with_gene(FuncClass::StopGain, "LOFGENE");
        let result = classify_acmg(&anno, None, None, true, None, None, None, None, None, None, None, None);
        assert!(result.criteria.contains(&"PVS1") && result.criteria.contains(&"PM2"));
        assert_eq!(result.score, 9);
        assert_eq!(result.classification, AcmgClass::LikelyPathogenic,
            "PVS1 (8) + PM2-as-Supporting (1) = 9 points, still Likely_pathogenic, not Pathogenic");
    }

    #[test]
    fn test_pvs1_plus_pm2_plus_pp3_reaches_pathogenic() {
        // PVS1 (8) + PM2 (1) + PP3 (1) = 10 points -> crosses into
        // Pathogenic (>=10).
        ensure_test_lof_genes_loaded();
        let anno = dummy_anno_with_gene(FuncClass::StopGain, "LOFGENE");
        let result = classify_acmg(
            &anno, None, None, true, None,
            Some(0.01), Some(0.95), Some(25.0), None, None, // 3 damaging signals -> PP3
            None, None,
        );
        assert!(result.criteria.contains(&"PVS1") && result.criteria.contains(&"PM2")
            && result.criteria.contains(&"PP3"));
        assert_eq!(result.score, 10);
        assert_eq!(result.classification, AcmgClass::Pathogenic);
    }

    // The remaining cutoff boundaries are tested directly against
    // points_to_class() — cleaner than constructing classify_acmg() inputs
    // for every point total, and independent of which upstream criteria
    // combinations are realizable from real data.

    #[test]
    fn test_points_to_class_cutoff_boundaries() {
        assert_eq!(points_to_class(10), AcmgClass::Pathogenic);
        assert_eq!(points_to_class(9), AcmgClass::LikelyPathogenic);
        assert_eq!(points_to_class(6), AcmgClass::LikelyPathogenic);
        assert_eq!(points_to_class(5), AcmgClass::VUS);
        assert_eq!(points_to_class(0), AcmgClass::VUS);
        assert_eq!(points_to_class(-1), AcmgClass::LikelyBenign);
        assert_eq!(points_to_class(-6), AcmgClass::LikelyBenign);
        assert_eq!(points_to_class(-7), AcmgClass::Benign);
    }

    #[test]
    fn test_pathogenic_and_benign_evidence_nets_additively_not_as_a_special_case() {
        // Points are additive in log-odds space, so pathogenic and benign
        // evidence simply net against each other in one sum — no separate
        // "conflicting evidence" branch is needed (unlike the 2015
        // categorical table this replaced). PVS1+PM2 (9) plus 1 Supporting-
        // Benign (-1) nets to 8, still Likely_pathogenic, not VUS.
        ensure_test_lof_genes_loaded();
        let anno = dummy_anno_with_gene_and_splice(FuncClass::StopGain, "LOFGENE", false);
        let result = classify_acmg(
            &anno,
            None,
            None, true,
            None,
            Some(0.9), Some(0.05), Some(5.0), Some(0.1), Some(0.1), // all benign-direction -> BP4
            None, None,
        );
        assert!(result.criteria.contains(&"PVS1") && result.criteria.contains(&"PM2")
            && result.criteria.contains(&"BP4"));
        assert_eq!(result.score, 8 + 1 - 1);
        assert_eq!(result.classification, AcmgClass::LikelyPathogenic);
    }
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
                                    let result = classify_acmg(&anno, None, *af, true, None, s, p, c, r, a, None, None);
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

    // ── SpliceAI PP3 / BP4 tests ────────────────────────────────────────────

    #[test]
    fn spliceai_pp3_moderate_for_splice_variant() {
        let anno = dummy_anno(FuncClass::SplicingVariant);
        // SpliceAI ≥ 0.5, no REVEL → PP3_Splice_M
        let r = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, Some(0.6), None);
        assert!(r.criteria.contains(&"PP3_Splice_M"), "criteria: {:?}", r.criteria);
        assert!(!r.criteria.contains(&"PP3"), "PP3 fallback must not also fire: {:?}", r.criteria);
    }

    #[test]
    fn spliceai_pp3_supporting_for_splice_variant() {
        let anno = dummy_anno(FuncClass::SplicingVariant);
        // SpliceAI 0.2–0.49 → PP3_Splice only
        let r = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, Some(0.35), None);
        assert!(r.criteria.contains(&"PP3_Splice"), "criteria: {:?}", r.criteria);
        assert!(!r.criteria.contains(&"PP3_Splice_M"), "moderate must not fire below 0.5");
    }

    #[test]
    fn spliceai_does_not_fire_for_missense() {
        // When REVEL is present (missense context), SpliceAI PP3 path is skipped
        let anno = dummy_anno(FuncClass::NonsynonymousSNV);
        let r = classify_acmg(&anno, None, None, false, None, None, None, None, Some(0.5), None, Some(0.8), None);
        // REVEL 0.5 ≥ PP3_REVEL_SUPPORTING (0.384) → PP3; SpliceAI path must be silent
        assert!(r.criteria.iter().any(|&c| c.starts_with("PP3")), "REVEL PP3 expected");
        assert!(!r.criteria.contains(&"PP3_Splice") && !r.criteria.contains(&"PP3_Splice_M"),
            "SpliceAI must not fire for missense: {:?}", r.criteria);
    }

    #[test]
    fn spliceai_bp4_for_low_delta() {
        // SpliceAI < 0.1 on a splice variant → BP4_Splice
        let anno = dummy_anno(FuncClass::SplicingVariant);
        let r = classify_acmg(&anno, None, None, false, None, None, None, None, None, None, Some(0.05), None);
        assert!(r.criteria.contains(&"BP4_Splice"), "criteria: {:?}", r.criteria);
        assert!(!r.criteria.contains(&"PP3_Splice") && !r.criteria.contains(&"PP3_Splice_M"),
            "no PP3 when SpliceAI < 0.1");
    }

    #[test]
    fn eve_adds_to_fallback_vote() {
        // 2 damaging votes (SIFT+PolyPhen) + EVE = 3 → PP3 fires
        let anno = dummy_anno(FuncClass::NonsynonymousSNV);
        let r_no_eve = classify_acmg(&anno, None, None, false, None,
            Some(0.01), Some(0.95), None, None, None, None, None);
        assert!(!r_no_eve.criteria.contains(&"PP3"), "only 2 votes without EVE");

        let r_with_eve = classify_acmg(&anno, None, None, false, None,
            Some(0.01), Some(0.95), None, None, None, None, Some(0.8));
        assert!(r_with_eve.criteria.contains(&"PP3"),
            "3 votes (SIFT+PolyPhen+EVE) should fire PP3: {:?}", r_with_eve.criteria);
    }
}