//! MT annotation module.
//!
//! MT SNVs already flow through the SNV gene engine (chrM genes are present in
//! hg38_refGene.txt).  This module wraps the gene annotation result and adds:
//!   - Heteroplasmy level from VCF AF INFO field
//!   - Heteroplasmy classification (homoplasmic / heteroplasmic / low-level)
//!   - MT locus category (tRNA / rRNA / protein-coding gene / control-region)
//!   - gnomAD-MT AF + max heteroplasmy level
//!   - MITOMAP disease classification
//!   - MitoTip tRNA pathogenicity score (tRNA positions only)
//!   - PON-mt-tRNA score (tRNA positions only)

use varnova_core::types::{Annotation, Variant};
use varnova_io::MtDb;

/// Database bundle for MT annotation.  All fields are optional — absent databases
/// produce "." in the corresponding output columns.
pub struct MtDbs<'a> {
    pub gnomad_mt:    Option<&'a MtDb>,
    pub mitomap:      Option<&'a MtDb>,
    pub mitomap_freq: Option<&'a MtDb>,
    pub mitotip:      Option<&'a MtDb>,
    pub pon_mtrna:    Option<&'a MtDb>,
}

// ── Public output struct ─────────────────────────────────────────────────────

pub struct MtAnnotation {
    /// Full gene/HGVS/ACMG annotation from the SNV engine — unchanged.
    pub gene_anno:    Annotation,
    /// Allele frequency from VCF INFO AF field ("." when absent).
    pub heteroplasmy: String,
    /// homoplasmic / heteroplasmic / low-level / "."
    pub hl_class:     String,
    /// MT locus name: MT-ND1 / 12S-rRNA / tRNA-Phe / control-region / etc.
    pub mt_locus:     String,
    pub mitomap_class:  String,
    pub mitomap_disease: String,
    pub gnomad_mt_af:   String,
    pub gnomad_mt_max_hl: String,
    pub mitotip_score:  String,
    pub mitotip_pred:   String,
    pub pon_mt_trna_score: String,
    pub pon_mt_trna_pred:  String,
    // MITOMAP population frequency (Marker Finder dataset)
    pub mitomap_freq_af:  String,
    pub mitomap_freq_af_l: String,
    pub mitomap_freq_af_m: String,
    pub mitomap_freq_af_n: String,
}

// ── Header and TSV formatting ────────────────────────────────────────────────

/// Build MT TSV header by appending MT-specific columns after the SNV base header.
pub fn mt_tsv_header(snv_base_header: &str) -> String {
    format!(
        "{snv_base_header}\
         \tHeteroplasmy_Level\tHL_Class\tMT_Locus\
         \tMITOMAP_Class\tMITOMAP_Disease\
         \tgnomAD_MT_AF\tgnomAD_MT_MaxHL\
         \tMitoTip_Score\tMitoTip_Pred\
         \tPON_mtRNA_Score\tPON_mtRNA_Pred\
         \tMITOMAP_Freq_AF\tMITOMAP_Freq_AF_L\tMITOMAP_Freq_AF_M\tMITOMAP_Freq_AF_N"
    )
}

/// Append MT-specific columns to an already-formatted SNV line.
pub fn mt_to_tsv_line(snv_line: &str, anno: &MtAnnotation) -> String {
    format!(
        "{snv_line}\
         \t{}\t{}\t{}\
         \t{}\t{}\
         \t{}\t{}\
         \t{}\t{}\
         \t{}\t{}\
         \t{}\t{}\t{}\t{}",
        anno.heteroplasmy, anno.hl_class, anno.mt_locus,
        anno.mitomap_class, anno.mitomap_disease,
        anno.gnomad_mt_af, anno.gnomad_mt_max_hl,
        anno.mitotip_score, anno.mitotip_pred,
        anno.pon_mt_trna_score, anno.pon_mt_trna_pred,
        anno.mitomap_freq_af, anno.mitomap_freq_af_l,
        anno.mitomap_freq_af_m, anno.mitomap_freq_af_n,
    )
}

// ── Core annotation function ─────────────────────────────────────────────────

/// Wrap a completed gene Annotation with MT-specific fields.
/// `dbs` holds optional references to the four MT databases — pass
/// `&MtDbs::empty()` when no databases are loaded.
pub fn annotate_mt(variant: &Variant, gene_anno: Annotation, dbs: &MtDbs) -> MtAnnotation {
    let heteroplasmy = extract_af_from_info(variant.info.as_deref());
    let hl_class     = classify_hl(&heteroplasmy);
    let mt_locus     = classify_mt_locus(variant.start);

    let pos    = variant.start;
    let ref_al = variant.ref_al.as_str();
    let alt_al = variant.alt_al.as_str();

    // gnomAD-MT: col 0 = AF, col 1 = max heteroplasmy level
    let gnomad_mt_af = dbs.gnomad_mt
        .map(|db| db.get(pos, ref_al, alt_al, 0).to_string())
        .unwrap_or_else(|| ".".to_string());
    let gnomad_mt_max_hl = dbs.gnomad_mt
        .map(|db| db.get(pos, ref_al, alt_al, 1).to_string())
        .unwrap_or_else(|| ".".to_string());

    // MITOMAP: col 0 = status/class, col 1 = disease name
    let mitomap_class = dbs.mitomap
        .map(|db| db.get(pos, ref_al, alt_al, 0).to_string())
        .unwrap_or_else(|| ".".to_string());
    let mitomap_disease = dbs.mitomap
        .map(|db| db.get(pos, ref_al, alt_al, 1).to_string())
        .unwrap_or_else(|| ".".to_string());

    // MitoTip: col 0 = score, col 1 = prediction
    // Only scores tRNA positions — returns "." for all other loci.
    let (mitotip_score, mitotip_pred) = if is_trna_locus(&mt_locus) {
        (
            dbs.mitotip.map(|db| db.get(pos, ref_al, alt_al, 0).to_string())
               .unwrap_or_else(|| ".".to_string()),
            dbs.mitotip.map(|db| db.get(pos, ref_al, alt_al, 1).to_string())
               .unwrap_or_else(|| ".".to_string()),
        )
    } else {
        (".".to_string(), ".".to_string())
    };

    // PON-mt-tRNA: col 0 = score, col 1 = prediction
    // Only applies to tRNA positions.
    let (pon_mt_trna_score, pon_mt_trna_pred) = if is_trna_locus(&mt_locus) {
        (
            dbs.pon_mtrna.map(|db| db.get(pos, ref_al, alt_al, 0).to_string())
               .unwrap_or_else(|| ".".to_string()),
            dbs.pon_mtrna.map(|db| db.get(pos, ref_al, alt_al, 1).to_string())
               .unwrap_or_else(|| ".".to_string()),
        )
    } else {
        (".".to_string(), ".".to_string())
    };

    // MITOMAP Marker Finder: col 0=AF, 1=AF_L, 2=AF_M, 3=AF_N
    let mitomap_freq_af   = dbs.mitomap_freq
        .map(|db| db.get(pos, ref_al, alt_al, 0).to_string())
        .unwrap_or_else(|| ".".to_string());
    let mitomap_freq_af_l = dbs.mitomap_freq
        .map(|db| db.get(pos, ref_al, alt_al, 1).to_string())
        .unwrap_or_else(|| ".".to_string());
    let mitomap_freq_af_m = dbs.mitomap_freq
        .map(|db| db.get(pos, ref_al, alt_al, 2).to_string())
        .unwrap_or_else(|| ".".to_string());
    let mitomap_freq_af_n = dbs.mitomap_freq
        .map(|db| db.get(pos, ref_al, alt_al, 3).to_string())
        .unwrap_or_else(|| ".".to_string());

    MtAnnotation {
        gene_anno,
        heteroplasmy,
        hl_class,
        mt_locus,
        mitomap_class,
        mitomap_disease,
        gnomad_mt_af,
        gnomad_mt_max_hl,
        mitotip_score,
        mitotip_pred,
        pon_mt_trna_score,
        pon_mt_trna_pred,
        mitomap_freq_af,
        mitomap_freq_af_l,
        mitomap_freq_af_m,
        mitomap_freq_af_n,
    }
}

impl<'a> MtDbs<'a> {
    pub const fn empty() -> Self {
        Self { gnomad_mt: None, mitomap: None, mitomap_freq: None, mitotip: None, pon_mtrna: None }
    }
}

// ── Internal helpers ─────────────────────────────────────────────────────────

/// Extract the first AF value from an INFO string (`AF=0.312;...` → "0.312").
fn extract_af_from_info(info: Option<&str>) -> String {
    info.and_then(|i| {
        i.split(';')
            .find(|f| f.starts_with("AF="))
            .map(|f| f[3..].split(',').next().unwrap_or("."))
    })
    .unwrap_or(".")
    .to_string()
}

fn is_trna_locus(locus: &str) -> bool {
    locus.starts_with("tRNA-")
}

fn classify_hl(af: &str) -> String {
    match af.parse::<f64>().ok() {
        None                  => ".".to_string(),
        Some(v) if v >= 0.95  => "homoplasmic".to_string(),
        Some(v) if v >= 0.01  => "heteroplasmic".to_string(),
        _                     => "low-level".to_string(),
    }
}

/// Classify an MT position by locus based on the revised Cambridge Reference
/// Sequence (rCRS, NC_012920.1).  Ranges are 1-based inclusive.
pub fn classify_mt_locus(pos: u32) -> String {
    match pos {
        // Control region / D-loop
        1..=576 | 16024..=16569 => "control-region",
        // tRNAs
        577..=647   => "tRNA-Phe",
        1602..=1670 => "tRNA-Val",
        3230..=3304 => "tRNA-Leu(UUR)",
        4263..=4331 => "tRNA-Ile",
        4329..=4400 => "tRNA-Gln",
        4402..=4469 => "tRNA-Met",
        5512..=5579 => "tRNA-Trp",
        5587..=5655 => "tRNA-Ala",
        5657..=5729 => "tRNA-Asn",
        5761..=5825 => "tRNA-Cys",
        5826..=5891 => "tRNA-Tyr",
        7446..=7514 => "tRNA-Ser(UCN)",
        7518..=7585 => "tRNA-Asp",
        8294..=8364 => "tRNA-Lys",
        9991..=10058 => "tRNA-Gly",
        10405..=10469 => "tRNA-Arg",
        12138..=12206 => "tRNA-His",
        12207..=12265 => "tRNA-Ser(AGY)",
        12266..=12336 => "tRNA-Leu(CUN)",
        14674..=14742 => "tRNA-Glu",
        15888..=15953 => "tRNA-Thr",
        15956..=16023 => "tRNA-Pro",
        // rRNAs
        648..=1601   => "12S-rRNA",
        1671..=3229  => "16S-rRNA",
        // Protein-coding genes
        3307..=4262  => "MT-ND1",
        4470..=5511  => "MT-ND2",
        5904..=7445  => "MT-CO1",
        7586..=8269  => "MT-CO2",
        8366..=8572  => "MT-ATP8",
        8527..=9206  => "MT-ATP6",
        9207..=9990  => "MT-CO3",
        10059..=10404 => "MT-ND3",
        10470..=10766 => "MT-ND4L",
        10760..=12137 => "MT-ND4",
        12337..=14148 => "MT-ND5",
        14149..=14673 => "MT-ND6",
        14747..=15887 => "MT-CYB",
        _            => "other",
    }
    .to_string()
}
