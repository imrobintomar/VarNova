use serde::{Deserialize, Serialize};
use thiserror::Error;

#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Strand {
    Plus,
    Minus,
}

/// Normalize a chromosome name: strip "chr" prefix and unify mito naming.
/// Different DB sources alternate between "M" and "MT" for the mitochondrial
/// chromosome — without unifying them, gene/filter DB lookups for mito
/// variants silently return zero hits whenever the two sources disagree.
pub fn normalize_chrom(s: &str) -> String {
    let stripped = s.trim_start_matches("chr").trim_start_matches("Chr");
    if stripped.eq_ignore_ascii_case("MT") {
        "M".to_string()
    } else {
        stripped.to_string()
    }
}

/// Structural variant type parsed from VCF symbolic ALT or INFO SVTYPE field.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum SvType {
    Del,
    Dup,
    Inv,
    Ins,
    Bnd,
    Cnv,
    Cpx,
    Other(String),
}

impl SvType {
    pub fn from_info(info: &str) -> Option<Self> {
        info.split(';')
            .find(|f| f.starts_with("SVTYPE="))
            .map(|f| match &f[7..] {
                "DEL" => SvType::Del,
                "DUP" => SvType::Dup,
                "INV" => SvType::Inv,
                "INS" => SvType::Ins,
                "BND" => SvType::Bnd,
                "CNV" => SvType::Cnv,
                "CPX" => SvType::Cpx,
                other => SvType::Other(other.to_string()),
            })
    }

    pub fn as_str(&self) -> &str {
        match self {
            SvType::Del        => "DEL",
            SvType::Dup        => "DUP",
            SvType::Inv        => "INV",
            SvType::Ins        => "INS",
            SvType::Bnd        => "BND",
            SvType::Cnv        => "CNV",
            SvType::Cpx        => "CPX",
            SvType::Other(s)   => s,
        }
    }
}

/// High-level variant class — used by the dispatcher to route to the
/// correct annotation engine (SNV, SV, or mitochondrial).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum VariantClass {
    /// Autosomal/sex-chromosome SNVs, indels, MNVs
    Snv,
    /// Structural variants carried as symbolic ALT alleles
    Sv,
    /// chrM / MT variants (SNV path + heteroplasmy + MT-specific DBs)
    Mitochondrial,
}

impl TryFrom<&str> for Strand {
    type Error = CoreError;
    fn try_from(s: &str) -> Result<Self, Self::Error> {
        match s {
            "+" => Ok(Strand::Plus),
            "-" => Ok(Strand::Minus),
            other => Err(CoreError::InvalidStrand(other.to_string())),
        }
    }
}

/// A genomic variant in 1-based coordinates (ANNOVAR convention)
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Variant {
    pub chrom:   String,
    pub start:   u32,
    pub end:     u32,
    pub ref_al:  String,
    pub alt_al:  String,
    pub info:    Option<String>,
    /// Tumor variant allele fraction parsed from VCF FORMAT field.
    /// Populated in somatic mode from AF/AD/VAF/FREQ FORMAT keys.
    /// None in germline mode or when FORMAT is absent.
    pub tumor_vaf: Option<f32>,
    /// Original VCF columns 3–N (ID QUAL FILTER INFO FORMAT sample…) tab-joined.
    /// Populated only when --passthrough is active; None otherwise.
    pub vcf_original: Option<String>,
    // ── SV fields — None for all SNV/indel variants ──────────────────────────
    /// SVTYPE parsed from INFO field (DEL/DUP/INV/INS/BND/CNV/CPX).
    /// Presence of this field is the canonical signal that this is an SV.
    pub sv_type: Option<SvType>,
    /// END coordinate parsed from INFO END= field (1-based inclusive).
    pub sv_end:  Option<u64>,
    /// SVLEN from INFO (signed; negative for DEL by VCF convention).
    pub sv_len:  Option<i64>,
}

impl Variant {
    pub fn is_snv(&self) -> bool {
        self.ref_al.len() == 1 && self.alt_al.len() == 1
            && self.ref_al != "-" && self.alt_al != "-"
    }

    pub fn is_insertion(&self) -> bool {
        self.ref_al == "-"
    }

    pub fn is_deletion(&self) -> bool {
        self.alt_al == "-"
    }

    pub fn is_indel(&self) -> bool {
        self.is_insertion() || self.is_deletion()
    }

    pub fn is_sv(&self) -> bool {
        self.sv_type.is_some()
    }

    pub fn is_mito(&self) -> bool {
        self.chrom == "M"
    }

    /// Route this variant to the correct annotation engine.
    /// normalize_chrom() is called by VcfReader before Variant construction,
    /// so chrom is already "M" for all mitochondrial variants.
    pub fn variant_class(&self) -> VariantClass {
        if self.sv_type.is_some() {
            VariantClass::Sv
        } else if self.chrom == "M" {
            VariantClass::Mitochondrial
        } else {
            VariantClass::Snv
        }
    }
}

/// A gene transcript loaded from refGene / knownGene / ensGene
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Transcript {
    pub name:      String,
    pub gene:      String,
    pub chrom:     String,
    pub strand:    Strand,
    pub tx_start:  u32,
    pub tx_end:    u32,
    pub cds_start: u32,
    pub cds_end:   u32,
    pub exons:     Vec<(u32, u32)>, // (start, end), 1-based inclusive
    pub cds_len:   u32,
    pub mrna_len:  u32,
}

impl Transcript {
    pub fn is_coding(&self) -> bool {
        self.cds_start != self.cds_end + 1
    }

    /// Number of exons
    pub fn exon_count(&self) -> usize {
        self.exons.len()
    }
}

/// Functional consequence of a variant
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum FuncClass {
    // ordered by severity (highest first for sorting)
    FrameshiftInsertion,
    FrameshiftDeletion,
    FrameshiftBlockSubstitution,
    StopGain,
    StopLoss,
    StartLoss,
    NonsynonymousSNV,
    NonframeshiftInsertion,
    NonframeshiftDeletion,
    NonframeshiftBlockSubstitution,
    SplicingVariant,
    SynonymousSNV,
    UTR5,
    UTR3,
    Intronic,
    // NOTE: tried ranking NcRNA/NcRNAIntronic above UTR/Intronic globally to
    // match ANNOVAR's cross-gene tie-break (e.g. MTOR coding-intronic vs.
    // MTOR-AS1 ncRNA-intronic, where ANNOVAR picks the ncRNA one) — but
    // ANNOVAR's real behavior is gene-aware: for the SAME gene's own
    // coding + non-coding transcript isoforms (e.g. SCNN1D), it prefers the
    // coding transcript's classification instead. A flat severity order
    // can't represent both rules at once (verified: doing so traded a
    // 1,942-case win for an 8,807-case regression). Fixing this properly
    // needs two-level precedence — per-gene representative classification
    // first (prefer coding isoform), then cross-gene tie-break (prefer
    // ncRNA) — not implemented here; see gene.rs annotate_gene_thresh.
    NcRNA,
    NcRNAIntronic,
    Upstream,
    Downstream,
    Intergenic,
    Unknown,
    // A variant that genuinely sits in an exon, but whose transcript's CDS
    // failed integrity validation (doesn't start with ATG and/or doesn't end
    // in a stop codon — e.g. a malformed refGene entry). ANNOVAR defers to
    // "unknown" in this situation; Func.refGene still reports "exonic" (it
    // really is exonic), but ExonicFunc.refGene/AAChange.refGene report
    // "unknown"/"UNKNOWN".
    //
    // Deliberately placed LAST (lowest severity of all) — this must never
    // win the most-severe-wins tie-break across overlapping transcripts.
    // Originally placed near the top (with the other exonic categories),
    // which caused one isoform's invalid-CDS result to override a
    // DIFFERENT, perfectly valid isoform's confident synonymous/
    // nonsynonymous call for the same gene (verified: AGRN NM_198576's CDS
    // is valid ATG...TGA, but NM_001305275 sharing the same locus apparently
    // isn't, and UnknownExonic's high rank let it win regardless). It should
    // only "win" when it's the only classification available for a variant.
    UnknownExonic,
}

impl FuncClass {
    /// ANNOVAR Func.refGene value (broad category)
    pub fn as_func_str(&self) -> &'static str {
        match self {
            FuncClass::FrameshiftInsertion         => "exonic",
            FuncClass::FrameshiftDeletion          => "exonic",
            FuncClass::FrameshiftBlockSubstitution => "exonic",
            FuncClass::StopGain                    => "exonic",
            FuncClass::StopLoss                    => "exonic",
            FuncClass::StartLoss                   => "exonic",
            FuncClass::NonsynonymousSNV            => "exonic",
            FuncClass::NonframeshiftInsertion       => "exonic",
            FuncClass::NonframeshiftDeletion        => "exonic",
            FuncClass::NonframeshiftBlockSubstitution => "exonic",
            FuncClass::UnknownExonic                => "exonic",
            FuncClass::SynonymousSNV               => "exonic",
            FuncClass::SplicingVariant             => "splicing",
            FuncClass::UTR5                        => "UTR5",
            FuncClass::UTR3                        => "UTR3",
            FuncClass::Intronic                    => "intronic",
            FuncClass::NcRNA                       => "ncRNA_exonic",
            FuncClass::NcRNAIntronic               => "ncRNA_intronic",
            FuncClass::Upstream                    => "upstream",
            FuncClass::Downstream                  => "downstream",
            FuncClass::Intergenic                  => "intergenic",
            FuncClass::Unknown                     => "unknown",
        }
    }

    /// ANNOVAR ExonicFunc.refGene value (specific exonic consequence)
    pub fn as_exonic_str(&self) -> &'static str {
        match self {
            FuncClass::FrameshiftInsertion         => "frameshift insertion",
            FuncClass::FrameshiftDeletion          => "frameshift deletion",
            FuncClass::FrameshiftBlockSubstitution => "frameshift substitution",
            FuncClass::StopGain                    => "stopgain",
            FuncClass::StopLoss                    => "stoploss",
            FuncClass::StartLoss                   => "startloss",
            FuncClass::NonsynonymousSNV            => "nonsynonymous SNV",
            FuncClass::NonframeshiftInsertion       => "nonframeshift insertion",
            FuncClass::NonframeshiftDeletion        => "nonframeshift deletion",
            FuncClass::NonframeshiftBlockSubstitution => "nonframeshift substitution",
            FuncClass::SynonymousSNV               => "synonymous SNV",
            FuncClass::UnknownExonic               => "unknown",
            _ => ".",
        }
    }

    /// Internal tag (kept for backward compat)
    pub fn as_str(&self) -> &'static str { self.as_func_str() }
}

/// Full annotation result for one variant — matches ANNOVAR multianno format
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Annotation {
    pub variant:    Variant,
    pub func:       FuncClass,

    // ── ANNOVAR-compatible gene columns ──────────────────────────────────────
    /// Func.refGene: "exonic", "intronic", "splicing", "UTR5", "UTR3", etc.
    pub func_str:   String,
    /// Gene.refGene: gene symbol(s), comma-separated for multi-gene overlap
    pub gene:       String,
    /// GeneDetail.refGene: transcript:dist for intronic/splicing, empty for exonic
    pub gene_detail: String,
    /// ExonicFunc.refGene: "nonsynonymous SNV", "synonymous SNV", "stopgain", etc.
    pub exonic_func: String,
    /// AAChange.refGene: GENE:NM_xxx:exon1:c.421A>G:p.Thr141Ala (all transcripts, comma-sep)
    pub aa_change_full: String,
    /// True if this position is within the splicing-detection threshold of
    /// an exon/intron boundary, even though it's still fully exonic (e.g.
    /// the last base of an exon). Used to gate ACMG BP7 — a synonymous
    /// change right at a splice junction can still disrupt splicing, so
    /// BP7 ("no predicted splice impact") must not fire there even though
    /// the variant is classified as exonic/synonymous.
    pub near_splice_boundary: bool,
    /// True if the variant falls in the final (most 3') exon of the transcript.
    /// Used by ACMG PVS1: stop-gains/frameshifts in the last exon often escape
    /// NMD, so PVS1 is reduced to Moderate per ClinGen SVI 2019 guidance.
    pub is_last_exon: bool,

    // ── Legacy fields ─────────────────────────────────────────────────────────
    pub transcript: String,
    pub extra:      Vec<(String, String)>,
}

#[derive(Debug, Error)]
pub enum CoreError {
    #[error("invalid strand: {0}")]
    InvalidStrand(String),

    #[error("invalid variant record: {0}")]
    InvalidVariant(String),

    #[error("invalid transcript record: {0}")]
    InvalidTranscript(String),
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_normalize_chrom_strips_prefix_and_unifies_mito() {
        assert_eq!(normalize_chrom("chr1"), "1");
        assert_eq!(normalize_chrom("1"), "1");
        assert_eq!(normalize_chrom("chrM"), "M");
        assert_eq!(normalize_chrom("chrMT"), "M");
        assert_eq!(normalize_chrom("MT"), "M");
        assert_eq!(normalize_chrom("M"), "M");
        assert_eq!(normalize_chrom("chrX"), "X");
    }
}
