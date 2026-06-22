use varnova_core::types::{Annotation, FuncClass, Strand, Transcript, Variant};
use varnova_core::GenomeIndex;
use varnova_io::mrna::MrnaDb;
use crate::exonic::{classify_coding_snv, classify_coding_indel};

pub const SPLICING_THRESHOLD_DEFAULT: u32 = 2;
const UPSTREAM_THRESHOLD:   u32 = 1_000;
const DOWNSTREAM_THRESHOLD: u32 = 300;

// ── Per-transcript annotation result ─────────────────────────────────────────

struct TxAnno {
    func:        FuncClass,
    gene_detail: String,   // GeneDetail.refGene content for this transcript
    exonic_func: String,   // ExonicFunc.refGene for this transcript
    aa_change:   String,   // full GENE:NM_xxx:exonN:c.xxx:p.xxx for this transcript
}

// ── Public entry point ────────────────────────────────────────────────────────

/// MANE Select transcript IDs loaded from NCBI MANE list.
/// When loaded, MANE Select transcripts get highest priority (score 0).
static MANE_SELECT: std::sync::OnceLock<std::collections::HashSet<String>> =
    std::sync::OnceLock::new();

/// Load MANE Select transcript list from file.
/// Called once at startup when the file exists.
pub fn load_mane_select(path: &std::path::Path) {
    if !path.exists() { return; }
    let mut set = std::collections::HashSet::new();
    if let Ok(f) = std::fs::File::open(path) {
        use std::io::BufRead;
        let mut header = true;
        for line in std::io::BufReader::new(f).lines().flatten() {
            if header { header = false; continue; }
            // Format: Ensembl_Gene\tHGNC\tSymbol\tNCBI_Gene\tRefSeq_nuc\tRefSeq_prot\tEnsembl_nuc\tMANE_status
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.len() >= 8 && cols[7].contains("MANE Select") {
                if let Some(nm) = cols.get(4) {
                    // Strip version: NM_007294.4 → NM_007294
                    let base = nm.split('.').next().unwrap_or(nm);
                    set.insert(base.to_string());
                }
            }
        }
    }
    log::info!("MANE Select: {} canonical transcripts loaded", set.len());
    let _ = MANE_SELECT.set(set);
}

/// Transcript priority for canonical selection (lower = higher priority).
/// MANE Select > NM_ (RefSeq curated) > XM_ (predicted coding) > NR_ > XR_
fn tx_priority(name: &str) -> u8 {
    let base = name.split('#').next().unwrap_or(name);
    let nm_base = base.split('.').next().unwrap_or(base);
    // Check MANE Select first
    if let Some(mane) = MANE_SELECT.get() {
        if mane.contains(nm_base) { return 0; } // MANE Select — highest priority
    }
    if base.starts_with("NM_")      { 1 }
    else if base.starts_with("XM_") { 2 }
    else if base.starts_with("NR_") { 3 }
    else                            { 4 }
}

pub fn annotate_gene(
    variant:           &Variant,
    index:             &GenomeIndex,
    mrna_db:           Option<&MrnaDb>,
) -> Annotation {
    annotate_gene_thresh(variant, index, mrna_db, SPLICING_THRESHOLD_DEFAULT)
}

pub fn annotate_gene_thresh(
    variant:           &Variant,
    index:             &GenomeIndex,
    mrna_db:           Option<&MrnaDb>,
    splicing_threshold: u32,
) -> Annotation {
    // Widen the query window by the up/downstream thresholds — GenomeIndex
    // only returns transcripts whose interval overlaps the query range, so
    // without this widening, a variant merely *near* a gene (not inside it)
    // would never even be considered, and the upstream/downstream distance
    // checks in classify_tx below could never fire (always falling through
    // to "intergenic" instead).
    let flank = UPSTREAM_THRESHOLD.max(DOWNSTREAM_THRESHOLD);
    let mut transcripts = index.query(
        &variant.chrom,
        variant.start.saturating_sub(flank),
        variant.end + flank,
    );

    // Sort: NM_ first, then by CDS length descending (MANE Select proxy)
    transcripts.sort_by(|a, b| {
        tx_priority(&a.name).cmp(&tx_priority(&b.name))
            .then_with(|| b.cds_len.cmp(&a.cds_len))
    });

    if transcripts.is_empty() {
        return intergenic(variant);
    }

    // Annotate every overlapping transcript. mRNA (codon-aware classification)
    // runs for every coding transcript — a previous "only the first coding
    // transcript per gene" shortcut left other transcripts with a placeholder
    // NonsynonymousSNV classification that then won the most-severe-wins
    // aggregation below even when truly synonymous, silently corrupting
    // ExonicFunc.refGene for any gene with 2+ coding transcripts.
    //
    // Two passes: first classify everything and find the single most severe
    // func (matches ANNOVAR's Func.refGene/ExonicFunc.refGene semantics).
    // Second pass only aggregates Gene/GeneDetail/AAChange from transcripts
    // that share that same best func — otherwise widening the query window
    // for upstream/downstream detection (above) would pull in unrelated
    // flanking genes' names into Gene.refGene for what's really an exonic
    // variant in a completely different gene.
    let mut classified: Vec<(String, String, TxAnno)> = Vec::new(); // (gene, tx_id, anno)

    for tx in &transcripts {
        let use_mrna = tx.is_coding();
        if let Some(anno) = classify_tx(variant, tx, if use_mrna { mrna_db } else { None }, splicing_threshold) {
            let tx_id = tx.name.split('#').next().unwrap_or("").to_string();
            classified.push((tx.gene.clone(), tx_id, anno));
        }
    }

    if classified.is_empty() {
        return intergenic(variant);
    }

    let best_func = classified.iter().map(|(_, _, a)| a.func.clone()).min().unwrap();

    let mut gene_set = std::collections::BTreeSet::new();
    let mut gene_detail_parts: Vec<String> = Vec::new();
    let mut aa_parts: Vec<String> = Vec::new();
    let mut best_exonic_func = ".".to_string();
    let mut first_tx = String::new();

    for (gene, tx_id, anno) in &classified {
        if anno.func != best_func {
            continue;
        }
        gene_set.insert(gene.clone());
        if first_tx.is_empty() { first_tx = tx_id.clone(); }
        if best_exonic_func == "." && anno.exonic_func != "." {
            best_exonic_func = anno.exonic_func.clone();
        }
        if !anno.gene_detail.is_empty() {
            gene_detail_parts.push(anno.gene_detail.clone());
        }
        if !anno.aa_change.is_empty() {
            aa_parts.push(anno.aa_change.clone());
        }
    }

    let gene_str    = gene_set.into_iter().collect::<Vec<_>>().join(",");
    let gene_detail = gene_detail_parts.join(",");
    let exonic_func = best_exonic_func;
    let aa_change_full = aa_parts.join(",");
    let func_str    = best_func.as_func_str().to_string();

    Annotation {
        variant:        variant.clone(),
        func:           best_func,
        func_str,
        gene:           gene_str,
        gene_detail,
        exonic_func,
        aa_change_full,
        transcript:     first_tx,
        extra:          vec![],
    }
}

// ── Per-transcript classifier ─────────────────────────────────────────────────

fn classify_tx(
    variant:            &Variant,
    tx:                 &Transcript,
    mrna_db:            Option<&MrnaDb>,
    splicing_threshold: u32,
) -> Option<TxAnno> {
    let v_start = variant.start;
    let v_end   = variant.end;
    let tx_id   = tx.name.split('#').next().unwrap_or(&tx.name).to_string();
    let gene    = &tx.gene;

    // upstream / downstream — strand-aware: on a minus-strand transcript,
    // transcription runs right-to-left in genomic coordinates, so the side
    // with the lower genomic position is actually downstream (3'), and the
    // higher-position side is upstream (5'). Swap labels and thresholds
    // accordingly instead of always treating "genomically before" as upstream.
    let left_func  = if tx.strand == Strand::Plus { FuncClass::Upstream } else { FuncClass::Downstream };
    let right_func = if tx.strand == Strand::Plus { FuncClass::Downstream } else { FuncClass::Upstream };
    let left_threshold  = if tx.strand == Strand::Plus { UPSTREAM_THRESHOLD } else { DOWNSTREAM_THRESHOLD };
    let right_threshold = if tx.strand == Strand::Plus { DOWNSTREAM_THRESHOLD } else { UPSTREAM_THRESHOLD };

    if v_end < tx.tx_start {
        let dist = tx.tx_start - v_end;
        if dist <= left_threshold {
            return Some(TxAnno {
                func:        left_func,
                gene_detail: format!("{tx_id}(dist={dist})"),
                exonic_func: ".".into(),
                aa_change:   String::new(),
            });
        }
        return None;
    }
    if v_start > tx.tx_end {
        let dist = v_start - tx.tx_end;
        if dist <= right_threshold {
            return Some(TxAnno {
                func:        right_func,
                gene_detail: format!("{tx_id}(dist={dist})"),
                exonic_func: ".".into(),
                aa_change:   String::new(),
            });
        }
        return None;
    }

    let coding   = tx.is_coding();
    let mut exon_no   = 0u32;
    let mut in_exon   = false;
    let mut splicing  = false;
    let mut splice_detail = String::new();

    for (ei, &(ex_start, ex_end)) in tx.exons.iter().enumerate() {
        let exon_num = if tx.strand == Strand::Plus {
            (ei + 1) as u32
        } else {
            (tx.exons.len() - ei) as u32
        };

        // splicing check
        let near_start = v_start <= ex_start + splicing_threshold
            && v_end >= ex_start.saturating_sub(splicing_threshold);
        let near_end = v_start <= ex_end + splicing_threshold
            && v_end >= ex_end.saturating_sub(splicing_threshold);

        if (near_start || near_end) && !(v_start >= ex_start && v_end <= ex_end) {
            splicing = true;
            splice_detail = format!("{gene}:{tx_id}:exon{exon_num}:splicing");
        }

        if v_start >= ex_start && v_end <= ex_end {
            in_exon  = true;
            exon_no  = exon_num;

            if !coding {
                return Some(TxAnno {
                    func:        FuncClass::NcRNA,
                    gene_detail: format!("{tx_id}"),
                    exonic_func: ".".into(),
                    aa_change:   String::new(),
                });
            }

            // UTR
            if v_end < tx.cds_start {
                let utr = if tx.strand == Strand::Plus { FuncClass::UTR5 } else { FuncClass::UTR3 };
                return Some(TxAnno {
                    func:        utr,
                    gene_detail: tx_id.clone(),
                    exonic_func: ".".into(),
                    aa_change:   String::new(),
                });
            }
            if v_start > tx.cds_end {
                let utr = if tx.strand == Strand::Plus { FuncClass::UTR3 } else { FuncClass::UTR5 };
                return Some(TxAnno {
                    func:        utr,
                    gene_detail: tx_id.clone(),
                    exonic_func: ".".into(),
                    aa_change:   String::new(),
                });
            }

            // coding exon
            return Some(classify_coding_tx(variant, tx, &tx_id, gene, exon_no, mrna_db));
        }
    }

    if splicing {
        return Some(TxAnno {
            func:        FuncClass::SplicingVariant,
            gene_detail: splice_detail,
            exonic_func: ".".into(),
            aa_change:   String::new(),
        });
    }

    if in_exon { return None; }

    // intronic
    let func = if coding { FuncClass::Intronic } else { FuncClass::NcRNAIntronic };
    Some(TxAnno {
        func,
        gene_detail: tx_id.clone(),
        exonic_func: ".".into(),
        aa_change:   String::new(),
    })
}

// ── Coding exon classification ────────────────────────────────────────────────

fn classify_coding_tx(
    variant: &Variant,
    tx:      &Transcript,
    tx_id:   &str,
    gene:    &str,
    exon_no: u32,
    mrna_db: Option<&MrnaDb>,
) -> TxAnno {

    // Indels — try full HGVS from mRNA first
    if variant.is_insertion() || variant.is_deletion() {
        if let Some(db) = mrna_db {
            if let Some(exonic) = classify_coding_indel(variant, tx, db, exon_no) {
                if exonic.func == FuncClass::UnknownExonic {
                    return TxAnno {
                        func: exonic.func, gene_detail: String::new(),
                        exonic_func: "unknown".into(), aa_change: "UNKNOWN".into(),
                    };
                }
                let hgvs = exonic.detail.splitn(2, ':')
                    .nth(1).unwrap_or("").replace(';', ":");
                let exonic_func = exonic.func.as_exonic_str().to_string();
                return TxAnno {
                    func:        exonic.func,
                    gene_detail: String::new(),
                    exonic_func,
                    aa_change:   format!("{gene}:{tx_id}:exon{exon_no}:{hgvs}"),
                };
            }
        }
        // fallback without mRNA
        let (func, exonic_func) = if variant.is_insertion() {
            let ins_len = variant.alt_al.len() as u32;
            let f = if ins_len % 3 == 0 { FuncClass::NonframeshiftInsertion } else { FuncClass::FrameshiftInsertion };
            let ef = f.as_exonic_str().to_string();
            (f, ef)
        } else {
            let del_len = variant.end - variant.start + 1;
            let f = if del_len % 3 == 0 { FuncClass::NonframeshiftDeletion } else { FuncClass::FrameshiftDeletion };
            let ef = f.as_exonic_str().to_string();
            (f, ef)
        };
        return TxAnno { func, gene_detail: String::new(), exonic_func,
            aa_change: format!("{gene}:{tx_id}:exon{exon_no}:.:.") };
    }

    if variant.ref_al.len() != 1 || variant.alt_al.len() != 1 {
        let len = variant.ref_al.len() as u32;
        let func = if len % 3 == 0 { FuncClass::NonframeshiftBlockSubstitution }
                   else             { FuncClass::FrameshiftBlockSubstitution };
        let exonic_func = func.as_exonic_str().to_string();
        return TxAnno { func, gene_detail: String::new(), exonic_func,
            aa_change: format!("{gene}:{tx_id}:exon{exon_no}:.:.")  };
    }

    // SNV — use mRNA for codon-aware annotation
    if let Some(db) = mrna_db {
        if let Some(exonic) = classify_coding_snv(variant, tx, db) {
            if exonic.func == FuncClass::UnknownExonic {
                return TxAnno {
                    func: exonic.func, gene_detail: String::new(),
                    exonic_func: "unknown".into(), aa_change: "UNKNOWN".into(),
                };
            }
            // exonic.detail = "NM_xxx:c.421A>G;p.Thr141Ala"
            let hgvs = exonic.detail.splitn(2, ':')
                .nth(1).unwrap_or("").replace(';', ":");
            let exonic_func = exonic.func.as_exonic_str().to_string();
            let aa_change = format!("{gene}:{tx_id}:exon{exon_no}:{hgvs}");
            return TxAnno {
                func:        exonic.func,
                gene_detail: String::new(),
                exonic_func,
                aa_change,
            };
        }
    }

    // fallback (no mRNA)
    TxAnno {
        func:        FuncClass::NonsynonymousSNV,
        gene_detail: String::new(),
        exonic_func: "nonsynonymous SNV".into(),
        aa_change:   format!("{gene}:{tx_id}:exon{exon_no}:.:."),
    }
}

// ── Intergenic ────────────────────────────────────────────────────────────────

fn intergenic(variant: &Variant) -> Annotation {
    Annotation {
        variant:        variant.clone(),
        func:           FuncClass::Intergenic,
        func_str:       "intergenic".into(),
        gene:           "NONE".into(),
        gene_detail:    String::new(),
        exonic_func:    ".".into(),
        aa_change_full: String::new(),
        transcript:     String::new(),
        extra:          vec![],
    }
}

// ── Tests ─────────────────────────────────────────────────────────────────────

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
        Variant { chrom: chrom.to_string(), start: pos, end: pos,
                  ref_al: ref_al.to_string(), alt_al: alt_al.to_string(),
                  info: None, tumor_vaf: None, vcf_original: None }
    }

    #[test]
    fn test_unknown_exonic_does_not_override_other_transcripts_valid_call() {
        use rustc_hash::FxHashMap;
        use varnova_io::mrna::MrnaDb;

        // Two transcripts of the same gene overlapping the same position:
        // NM_A has a valid CDS (ATG...stop), NM_B's CDS doesn't end in a
        // stop codon (malformed, like NM_017940/NBPF1 in a real refGene
        // file). The gene-level call must use NM_A's confident classification,
        // not silently fall back to "unknown" just because NM_B is invalid.
        let tx_a = Transcript {
            name: "NM_A#1#99".to_string(), gene: "TESTGENE".to_string(),
            chrom: "1".to_string(), strand: Strand::Plus,
            tx_start: 100, tx_end: 200, cds_start: 110, cds_end: 121,
            exons: vec![(100, 200)], cds_len: 12, mrna_len: 101,
        };
        let tx_b = Transcript {
            name: "NM_B#1#99".to_string(), gene: "TESTGENE".to_string(),
            chrom: "1".to_string(), strand: Strand::Plus,
            tx_start: 100, tx_end: 200, cds_start: 110, cds_end: 121,
            exons: vec![(100, 200)], cds_len: 12, mrna_len: 101,
        };
        let index = GenomeIndex::build(vec![tx_a, tx_b]);

        let mut mrna_a = vec![b'A'; 10];
        mrna_a.extend_from_slice(b"ATGCCCGGGTAA"); // valid ORF
        let mut mrna_b = vec![b'A'; 10];
        mrna_b.extend_from_slice(b"ATGCCCGGGAAG"); // invalid: no stop codon

        let mut map = FxHashMap::default();
        map.insert("NM_A".to_string(), mrna_a);
        map.insert("NM_B".to_string(), mrna_b);
        let db = MrnaDb::from_map(map);

        let anno = annotate_gene(&snv("1", 113, "C", "T"), &index, Some(&db));
        assert_ne!(anno.func, FuncClass::UnknownExonic, "exonic_func={}", anno.exonic_func);
        assert_ne!(anno.exonic_func, "unknown");
    }

    #[test]
    fn test_intronic() {
        let index = make_index();
        let anno = annotate_gene(&snv("17", 1600, "A", "T"), &index, None);
        assert_eq!(anno.func, FuncClass::Intronic);
        assert_eq!(anno.func_str, "intronic");
        assert_eq!(anno.gene, "BRCA1");
    }

    #[test]
    fn test_utr5() {
        let index = make_index();
        let anno = annotate_gene(&snv("17", 1100, "A", "T"), &index, None);
        assert_eq!(anno.func, FuncClass::UTR5);
        assert_eq!(anno.func_str, "UTR5");
    }

    #[test]
    fn test_intergenic() {
        let index = make_index();
        let anno = annotate_gene(&snv("17", 9000, "A", "T"), &index, None);
        assert_eq!(anno.func, FuncClass::Intergenic);
    }

    #[test]
    fn test_coding_snv() {
        let index = make_index();
        let anno = annotate_gene(&snv("17", 2200, "A", "T"), &index, None);
        assert_eq!(anno.func, FuncClass::NonsynonymousSNV);
        assert_eq!(anno.func_str, "exonic");
        assert_eq!(anno.exonic_func, "nonsynonymous SNV");
        assert!(anno.aa_change_full.contains("BRCA1:NM_001:exon2"));
    }
}
