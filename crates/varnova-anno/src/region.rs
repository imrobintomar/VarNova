use varnova_core::types::Variant;
use varnova_io::db::DbLookup;

pub struct RegionResult {
    pub variant: Variant,
    pub region:  Option<String>,
    pub score:   String,
}

/// Look up variant against a region-based DB (BED, cytoBand, phastCons, etc.)
/// Returns the overlapping region annotation if found.
pub fn annotate_region(variant: &Variant, db: &mut DbLookup) -> RegionResult {
    let records = db.lookup(&variant.chrom, variant.start);

    for record in records {
        // region overlap: record spans [start, end], variant must overlap
        if record.start <= variant.end && record.end >= variant.start {
            return RegionResult {
                variant: variant.clone(),
                region:  Some(record.score.clone()),
                score:   record.score,
            };
        }
    }

    RegionResult {
        variant: variant.clone(),
        region:  None,
        score:   ".".to_string(),
    }
}
