use varnova_core::types::{Annotation, FuncClass, Strand, Transcript, Variant};
use varnova_core::GenomeIndex;

const SPLICING_THRESHOLD: u32 = 2;  // within 2 bp of exon boundary = splicing
const UPSTREAM_THRESHOLD: u32 = 1_000;
const DOWNSTREAM_THRESHOLD: u32 = 300;

/// Annotate a single variant against the gene index.
/// Returns one Annotation — the highest-priority consequence across all
/// overlapping transcripts.
pub fn annotate_gene(variant: &Variant, index: &GenomeIndex) -> Annotation {
    let transcripts = index.query(&variant.chrom, variant.start, variant.end);

    if transcripts.is_empty() {
        return intergenic(variant, index);
    }

    // collect per-transcript consequences, pick highest priority
    let mut best: Option<(FuncClass, String, String)> = None;

    for tx in &transcripts {
        if let Some((func, gene, detail)) = classify(variant, tx) {
            let replace = match &best {
                None => true,
                Some((prev_func, _, _)) => func < *prev_func, // lower enum = higher severity
            };
            if replace {
                best = Some((func, gene, detail));
            }
        }
    }

    match best {
        Some((func, gene, detail)) => Annotation {
            variant: variant.clone(),
            func,
            gene,
            detail,
            extra: vec![],
        },
        None => intergenic(variant, index),
    }
}

fn classify(variant: &Variant, tx: &Transcript) -> Option<(FuncClass, String, String)> {
    let v_start = variant.start;
    let v_end   = variant.end;
    let gene    = tx.gene.clone();

    // upstream / downstream (before checking overlap proper)
    if v_end < tx.tx_start {
        let dist = tx.tx_start - v_end;
        if dist <= UPSTREAM_THRESHOLD {
            let detail = format!("dist={dist}");
            return Some((FuncClass::Upstream, gene, detail));
        }
        return None;
    }
    if v_start > tx.tx_end {
        let dist = v_start - tx.tx_end;
        if dist <= DOWNSTREAM_THRESHOLD {
            let detail = format!("dist={dist}");
            return Some((FuncClass::Downstream, gene, detail));
        }
        return None;
    }

    // variant overlaps the transcript span
    let coding = tx.is_coding();

    // check UTR / exonic / intronic / splicing
    let mut in_exon = false;
    let mut splicing = false;

    for &(ex_start, ex_end) in &tx.exons {
        // splicing check: within SPLICING_THRESHOLD of exon boundary
        let near_start = v_start <= ex_start + SPLICING_THRESHOLD
            && v_end   >= ex_start.saturating_sub(SPLICING_THRESHOLD);
        let near_end   = v_start <= ex_end   + SPLICING_THRESHOLD
            && v_end   >= ex_end  .saturating_sub(SPLICING_THRESHOLD);

        if (near_start || near_end)
            && !(v_start >= ex_start && v_end <= ex_end)  // not fully inside exon
        {
            splicing = true;
        }

        if v_start >= ex_start && v_end <= ex_end {
            in_exon = true;

            if !coding {
                return Some((FuncClass::NcRNA, gene, tx.name.clone()));
            }

            // UTR check
            if v_end < tx.cds_start {
                let utr = if tx.strand == Strand::Plus { FuncClass::UTR5 } else { FuncClass::UTR3 };
                return Some((utr, gene, tx.name.clone()));
            }
            if v_start > tx.cds_end {
                let utr = if tx.strand == Strand::Plus { FuncClass::UTR3 } else { FuncClass::UTR5 };
                return Some((utr, gene, tx.name.clone()));
            }

            // coding exon → classify by variant type
            return Some(classify_coding(variant, tx));
        }
    }

    if splicing {
        let detail = format!("{}:splicing", tx.name);
        return Some((FuncClass::SplicingVariant, gene, detail));
    }

    if in_exon {
        return None; // already handled above
    }

    // intronic
    if coding {
        Some((FuncClass::Intronic, gene, tx.name.clone()))
    } else {
        Some((FuncClass::NcRNA, gene, tx.name.clone()))
    }
}

fn classify_coding(variant: &Variant, tx: &Transcript) -> (FuncClass, String, String) {
    let gene   = tx.gene.clone();
    let detail = tx.name.clone();

    if variant.is_insertion() {
        let ins_len = variant.alt_al.len() as u32;
        if ins_len % 3 == 0 {
            return (FuncClass::NonsynonymousSNV, gene, detail); // in-frame insertion
        } else {
            return (FuncClass::FrameshiftInsertion, gene, detail);
        }
    }

    if variant.is_deletion() {
        let del_len = variant.end - variant.start + 1;
        if del_len % 3 == 0 {
            return (FuncClass::NonsynonymousSNV, gene, detail); // in-frame deletion
        } else {
            return (FuncClass::FrameshiftDeletion, gene, detail);
        }
    }

    if variant.ref_al.len() != 1 || variant.alt_al.len() != 1 {
        // block substitution
        let len = variant.ref_al.len() as u32;
        if len % 3 == 0 {
            return (FuncClass::NonsynonymousSNV, gene, detail);
        } else {
            return (FuncClass::FrameshiftBlockSubstitution, gene, detail);
        }
    }

    // SNV — need codon context for synonymous vs nonsynonymous vs stop
    // Without mRNA FASTA loaded here we return NonsynonymousSNV as placeholder.
    // Full codon-aware annotation is done in the exonic sub-annotator with FASTA.
    (FuncClass::NonsynonymousSNV, gene, detail)
}

fn intergenic(variant: &Variant, _index: &GenomeIndex) -> Annotation {
    Annotation {
        variant: variant.clone(),
        func:    FuncClass::Intergenic,
        gene:    "NONE".to_string(),
        detail:  String::new(),
        extra:   vec![],
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use varnova_core::types::{Strand, Transcript};
    use varnova_core::GenomeIndex;

    fn make_index() -> GenomeIndex {
        let tx = Transcript {
            name:      "NM_001#1#1000".to_string(),
            gene:      "BRCA1".to_string(),
            chrom:     "17".to_string(),
            strand:    Strand::Plus,
            tx_start:  1000,
            tx_end:    5000,
            cds_start: 1200,
            cds_end:   4800,
            exons:     vec![(1000, 1500), (2000, 2500), (3000, 3500), (4000, 5000)],
            cds_len:   2003,
            mrna_len:  3003,
        };
        GenomeIndex::build(vec![tx])
    }

    fn snv(chrom: &str, pos: u32, ref_al: &str, alt_al: &str) -> Variant {
        Variant {
            chrom:  chrom.to_string(),
            start:  pos,
            end:    pos,
            ref_al: ref_al.to_string(),
            alt_al: alt_al.to_string(),
            info:   None,
        }
    }

    #[test]
    fn test_intronic() {
        let index = make_index();
        let v = snv("17", 1600, "A", "T");
        let anno = annotate_gene(&v, &index);
        assert_eq!(anno.func, FuncClass::Intronic);
        assert_eq!(anno.gene, "BRCA1");
    }

    #[test]
    fn test_utr5() {
        let index = make_index();
        let v = snv("17", 1100, "A", "T"); // in exon1, before cds_start=1200
        let anno = annotate_gene(&v, &index);
        assert_eq!(anno.func, FuncClass::UTR5);
    }

    #[test]
    fn test_intergenic() {
        let index = make_index();
        let v = snv("17", 9000, "A", "T");
        let anno = annotate_gene(&v, &index);
        assert_eq!(anno.func, FuncClass::Intergenic);
    }

    #[test]
    fn test_coding_snv() {
        let index = make_index();
        let v = snv("17", 2200, "A", "T"); // inside exon2, within CDS
        let anno = annotate_gene(&v, &index);
        assert_eq!(anno.func, FuncClass::NonsynonymousSNV);
    }
}
