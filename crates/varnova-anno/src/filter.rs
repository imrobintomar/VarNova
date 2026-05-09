use varnova_core::types::Variant;
use varnova_io::db::{DbLookup, DbRecord};

pub struct FilterResult {
    pub variant: Variant,
    pub matched: bool,
    /// Selected column values in the order requested.
    /// If no column spec given, contains just [score].
    pub values:  Vec<String>,
}

/// Look up a variant in a filter database.
///
/// `col_indices` — 0-based source indices to extract (0=score, 1=extra[0], …).
/// Pass `&[0]` for the default single-score behaviour (backward compatible).
/// Pass an empty slice to get all columns: score + all extra.
pub fn annotate_filter(
    variant:     &Variant,
    db:          &mut DbLookup,
    col_indices: &[usize],
) -> FilterResult {
    let records = db.lookup(&variant.chrom, variant.start);

    for record in records {
        if alleles_match(variant, &record) {
            let values = extract(db, &record, col_indices);
            return FilterResult {
                variant: variant.clone(),
                matched: true,
                values,
            };
        }
    }

    // not found — emit "." for every requested column
    let n = if col_indices.is_empty() { 1 } else { col_indices.len() };
    FilterResult {
        variant: variant.clone(),
        matched: false,
        values:  vec![".".to_string(); n],
    }
}

fn extract(db: &DbLookup, record: &DbRecord, col_indices: &[usize]) -> Vec<String> {
    db.extract_columns(record, col_indices)
        .into_iter()
        .map(str::to_string)
        .collect()
}

fn alleles_match(variant: &Variant, record: &DbRecord) -> bool {
    record.start == variant.start
        && record.end   == variant.end
        && record.ref_al.eq_ignore_ascii_case(&variant.ref_al)
        && record.alt_al.eq_ignore_ascii_case(&variant.alt_al)
}
