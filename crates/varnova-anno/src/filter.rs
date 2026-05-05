use varnova_core::types::Variant;
use varnova_io::db::{DbLookup, DbRecord};

pub struct FilterResult {
    pub variant: Variant,
    pub matched: bool,
    pub score:   String,
    pub extra:   Vec<String>,
}

/// Look up a variant in a filter database (gnomAD, ClinVar, dbSNP, etc.)
pub fn annotate_filter(variant: &Variant, db: &DbLookup) -> FilterResult {
    let records = db.lookup(&variant.chrom, variant.start);

    for record in records {
        if alleles_match(variant, &record) {
            return FilterResult {
                variant: variant.clone(),
                matched: true,
                score:   record.score,
                extra:   record.extra,
            };
        }
    }

    FilterResult {
        variant: variant.clone(),
        matched: false,
        score:   ".".to_string(),
        extra:   vec![],
    }
}

fn alleles_match(variant: &Variant, record: &DbRecord) -> bool {
    record.start == variant.start
        && record.end == variant.end
        && record.ref_al.eq_ignore_ascii_case(&variant.ref_al)
        && record.alt_al.eq_ignore_ascii_case(&variant.alt_al)
}
