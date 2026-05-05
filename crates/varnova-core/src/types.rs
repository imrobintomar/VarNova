use serde::{Deserialize, Serialize};
use thiserror::Error;

#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Strand {
    Plus,
    Minus,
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
    SplicingVariant,
    SynonymousSNV,
    UTR5,
    UTR3,
    Intronic,
    NcRNA,
    Upstream,
    Downstream,
    Intergenic,
    Unknown,
}

impl FuncClass {
    pub fn as_str(&self) -> &'static str {
        match self {
            FuncClass::FrameshiftInsertion      => "frameshift_insertion",
            FuncClass::FrameshiftDeletion       => "frameshift_deletion",
            FuncClass::FrameshiftBlockSubstitution => "frameshift_block_substitution",
            FuncClass::StopGain                 => "stopgain",
            FuncClass::StopLoss                 => "stoploss",
            FuncClass::StartLoss                => "startloss",
            FuncClass::NonsynonymousSNV         => "nonsynonymous_SNV",
            FuncClass::SplicingVariant          => "splicing",
            FuncClass::SynonymousSNV            => "synonymous_SNV",
            FuncClass::UTR5                     => "UTR5",
            FuncClass::UTR3                     => "UTR3",
            FuncClass::Intronic                 => "intronic",
            FuncClass::NcRNA                    => "ncRNA",
            FuncClass::Upstream                 => "upstream",
            FuncClass::Downstream               => "downstream",
            FuncClass::Intergenic               => "intergenic",
            FuncClass::Unknown                  => "unknown",
        }
    }
}

/// Full annotation result for one variant
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Annotation {
    pub variant:    Variant,
    pub func:       FuncClass,
    pub gene:       String,
    pub detail:     String,  // e.g. "NM_007294:c.5266dupC:p.Q1756Pfs*74"
    pub extra:      Vec<(String, String)>, // additional DB columns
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
