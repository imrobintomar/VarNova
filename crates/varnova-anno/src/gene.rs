use varnova_core::types::{Annotation, FuncClass, Strand, Transcript, Variant};
use varnova_core::GenomeIndex;
use varnova_io::mrna::MrnaDb;
use crate::exonic::{classify_coding_snv, classify_coding_indel, classify_coding_delins,
                     intron_relative_cds_pos, intron_relative_range, intron_relative_pair_ordered};

pub const SPLICING_THRESHOLD_DEFAULT: u32 = 2;
const UPSTREAM_THRESHOLD:   u32 = 1_000;
// ANNOVAR's annotate_variation.pl uses a single --neargene window (default
// 1000) for both directions, not an asymmetric upstream/downstream split.
// Verified against real disagreements: UTS2, ALDH9A1 and others sit
// 570-760bp from a gene's downstream end, which ANNOVAR calls "downstream"
// but a 300bp threshold here was missing entirely (falling through to
// "intergenic").
const DOWNSTREAM_THRESHOLD: u32 = 1_000;

// ── Per-transcript annotation result ─────────────────────────────────────────

struct TxAnno {
    func:        FuncClass,
    gene_detail: String,   // GeneDetail.refGene content for this transcript
    exonic_func: String,   // ExonicFunc.refGene for this transcript
    aa_change:   String,   // full GENE:NM_xxx:exonN:c.xxx:p.xxx for this transcript
    near_splice_boundary: bool, // see Annotation::near_splice_boundary
}

// ── Public entry point ────────────────────────────────────────────────────────

/// MANE Select transcript IDs loaded from NCBI MANE list.
/// When loaded, MANE Select transcripts get highest priority (score 0).
static MANE_SELECT: std::sync::OnceLock<std::collections::HashSet<String>> =
    std::sync::OnceLock::new();

/// Load MANE Select transcript list from file.
/// Called once at startup when the file exists.
///
/// Looks up the `RefSeq_nuc` and `MANE_status` columns BY NAME from the
/// header row rather than hardcoding indices — the real NCBI
/// MANE.GRCh38.vX.X.summary.txt format (#NCBI_GeneID, Ensembl_Gene,
/// HGNC_ID, symbol, name, RefSeq_nuc, RefSeq_prot, Ensembl_nuc,
/// Ensembl_prot, MANE_status, ...) has RefSeq_nuc at column 6 and
/// MANE_status at column 10 (1-based) — neither matches the previously
/// hardcoded indices 5/8, so this was silently loading zero transcripts
/// from any real MANE file. Verified against the actual v1.5 file.
pub fn load_mane_select(path: &std::path::Path) {
    if !path.exists() { return; }
    let mut set = std::collections::HashSet::new();
    if let Ok(f) = std::fs::File::open(path) {
        use std::io::BufRead;
        let mut lines = std::io::BufReader::new(f).lines().flatten();
        let Some(header_line) = lines.next() else { return };
        let header: Vec<&str> = header_line.trim_start_matches('#').split('\t').collect();
        let refseq_idx = header.iter().position(|c| *c == "RefSeq_nuc");
        let status_idx = header.iter().position(|c| *c == "MANE_status");
        let (Some(refseq_idx), Some(status_idx)) = (refseq_idx, status_idx) else {
            log::warn!("MANE file missing RefSeq_nuc/MANE_status columns — skipping");
            return;
        };
        for line in lines {
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.len() > refseq_idx && cols.len() > status_idx
                && cols[status_idx].contains("MANE Select")
            {
                // Strip version: NM_007294.4 → NM_007294
                let base = cols[refseq_idx].split('.').next().unwrap_or(cols[refseq_idx]);
                set.insert(base.to_string());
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

/// Cross-gene tie-break rank — used only to compare DIFFERENT genes' own
/// best classifications against each other, never to compare transcripts
/// of the SAME gene (that still uses FuncClass's normal Ord, where Intronic
/// correctly beats NcRNA/NcRNAIntronic — verified against SCNN1D's own
/// coding+noncoding isoforms).
///
/// ANNOVAR's real behavior is gene-aware: for the SAME gene's own multiple
/// transcripts, the coding isoform wins; but ACROSS different genes (e.g. a
/// coding gene MTOR overlapped by a separate antisense ncRNA gene MTOR-AS1),
/// ANNOVAR ranks the ncRNA call above plain intronic/UTR. A single flat
/// FuncClass::Ord can't express both rules at once — confirmed by testing:
/// moving NcRNA/NcRNAIntronic above Intronic/UTR globally traded a 1,942-row
/// win (cross-gene cases like MTOR/MTOR-AS1) for an 8,807-row regression
/// (same-gene cases like SCNN1D). This rank is the cross-gene-only half of
/// that fix; same-gene resolution still happens first via gene_best below,
/// using the unmodified FuncClass::Ord.
fn cross_gene_rank(func: &FuncClass) -> u8 {
    match func {
        FuncClass::FrameshiftInsertion | FuncClass::FrameshiftDeletion
        | FuncClass::FrameshiftBlockSubstitution | FuncClass::StopGain
        | FuncClass::StopLoss | FuncClass::StartLoss | FuncClass::NonsynonymousSNV
        | FuncClass::NonframeshiftInsertion | FuncClass::NonframeshiftDeletion
        | FuncClass::NonframeshiftBlockSubstitution | FuncClass::UnknownExonic => 0,
        FuncClass::SplicingVariant => 1,
        FuncClass::SynonymousSNV => 2,
        FuncClass::NcRNA | FuncClass::NcRNAIntronic => 3,
        FuncClass::UTR5 | FuncClass::UTR3 => 4,
        FuncClass::Intronic => 5,
        FuncClass::Upstream | FuncClass::Downstream => 6,
        FuncClass::Intergenic => 7,
        FuncClass::Unknown => 8,
    }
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
        return intergenic(variant, index);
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
        return intergenic(variant, index);
    }

    // Level 1: each gene's OWN best classification, using FuncClass's normal
    // severity Ord — this is what correctly resolves same-gene ties (e.g.
    // SCNN1D's own coding + noncoding transcript isoforms: coding wins).
    let mut gene_best: std::collections::HashMap<&str, FuncClass> = std::collections::HashMap::new();
    for (gene, _, anno) in &classified {
        gene_best.entry(gene.as_str())
            .and_modify(|f| if anno.func < *f { *f = anno.func.clone() })
            .or_insert_with(|| anno.func.clone());
    }

    // Level 2: pick the winning gene(s) by comparing each gene's own best
    // classification against every OTHER gene's, using the cross-gene rank
    // (this is what correctly resolves cross-gene ties, e.g. MTOR vs.
    // MTOR-AS1: the ncRNA call wins there, the opposite preference from
    // level 1's same-gene rule).
    let best_cross_rank = gene_best.values().map(cross_gene_rank).min().unwrap();
    let winning_genes_all: std::collections::HashSet<&str> = gene_best.iter()
        .filter(|(_, f)| cross_gene_rank(f) == best_cross_rank)
        .map(|(g, _)| *g)
        .collect();

    // One representative FuncClass PER winning gene (gene_best already
    // resolved that internally — never re-opened here, so a gene's own
    // multiple isoforms still single-winner exactly as before, e.g.
    // SCNN1D-style coding-vs-own-ncRNA-isoform).
    let mut distinct_funcs: std::collections::BTreeSet<FuncClass> = std::collections::BTreeSet::new();
    for gene in &winning_genes_all {
        distinct_funcs.insert(gene_best[gene].clone());
    }

    // Composite Func.refGene only applies to bucket pairs that are genuinely
    // orthogonal/directional facts about DIFFERENT genes, not a severity
    // gradient: Upstream/Downstream (rank 6) and UTR5/UTR3 (rank 4). A
    // variant really can be upstream of one flanking gene *and* downstream
    // of another (MIR200A/MIR200B, ADPRS/TEKT2 — verified non-overlapping
    // against real refGene coords), or UTR5 of one overlapping gene *and*
    // UTR3 of another (ADIRF/AGAP11) — ANNOVAR reports both, not a winner.
    // Every OTHER tied bucket (e.g. NcRNA vs NcRNAIntronic, rank 3) is still
    // a real severity gradient even across genes — ANNOVAR picks one
    // winner there too, confirmed against GJA9-MYCBP/LOC105378663
    // (ncRNA_exonic wins over ncRNA_intronic, not joined).
    let composite_eligible = matches!(best_cross_rank, 4 | 6) && distinct_funcs.len() > 1;

    let (final_funcs, winning_genes): (std::collections::BTreeSet<FuncClass>, std::collections::HashSet<&str>) =
        if composite_eligible {
            (distinct_funcs, winning_genes_all)
        } else {
            let single_best = distinct_funcs.into_iter().min().unwrap();
            let genes = winning_genes_all.into_iter()
                .filter(|g| gene_best[g] == single_best)
                .collect();
            let mut s = std::collections::BTreeSet::new();
            s.insert(single_best);
            (s, genes)
        };

    // BTreeSet iterates in ascending FuncClass::Ord order = most severe first.
    let best_func = final_funcs.iter().next().cloned().unwrap();
    let mut func_strs: Vec<&'static str> = final_funcs.iter().map(|f| f.as_func_str()).collect();
    func_strs.dedup();
    let func_str = func_strs.join(";");

    // Transcript-level inclusion stays a per-gene exact match against that
    // gene's OWN best (so multiple same-gene transcripts agreeing on the
    // winning call still all contribute to GeneDetail/AAChange joining, as
    // before) — only the set of WINNING GENES was widened above.
    let included: Vec<&(String, String, TxAnno)> = classified.iter()
        .filter(|(gene, _, anno)| {
            winning_genes.contains(gene.as_str()) && anno.func == gene_best[gene.as_str()]
        })
        .collect();

    let mut gene_set = std::collections::BTreeSet::new();
    let mut gene_detail_parts: Vec<String> = Vec::new();
    let mut aa_parts: Vec<String> = Vec::new();
    let mut best_exonic_func = ".".to_string();
    let mut first_tx = String::new();
    // Conservative OR-reduction: if ANY contributing transcript places this
    // position near a splice boundary, treat the whole call as near-
    // boundary — this only ever SUPPRESSES ACMG BP7 (never escalates
    // anything toward Pathogenic), so erring toward "true" here is the
    // safe direction, not an overcautious one.
    let mut near_splice_boundary = false;

    for (gene, tx_id, anno) in &included {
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
        near_splice_boundary |= anno.near_splice_boundary;
    }

    let gene_str    = gene_set.into_iter().collect::<Vec<_>>().join(",");
    let gene_detail = gene_detail_parts.join(",");
    let exonic_func = best_exonic_func;
    let aa_change_full = aa_parts.join(",");

    // Detect whether the variant falls in the last exon of the best transcript.
    // Parsed from the "exonN" token in aa_change_full; total exon count looked
    // up from the transcripts vector. Used for ACMG PVS1 NMD-escape reduction.
    let is_last_exon = {
        let exon_num = aa_change_full.split(':')
            .find(|s| s.starts_with("exon"))
            .and_then(|s| s.strip_prefix("exon"))
            .and_then(|n| n.parse::<u32>().ok());
        let total_exons = if !first_tx.is_empty() {
            transcripts.iter()
                .find(|t| t.name.split('#').next().unwrap_or("") == first_tx)
                .map(|t| t.exons.len() as u32)
        } else {
            None
        };
        matches!((exon_num, total_exons), (Some(n), Some(t)) if n == t)
    };

    Annotation {
        variant:        variant.clone(),
        func:           best_func,
        func_str,
        gene:           gene_str,
        gene_detail,
        exonic_func,
        aa_change_full,
        near_splice_boundary,
        is_last_exon,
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
                near_splice_boundary: false,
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
                near_splice_boundary: false,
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
                    near_splice_boundary: false,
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
                    near_splice_boundary: false,
                });
            }
            if v_start > tx.cds_end {
                let utr = if tx.strand == Strand::Plus { FuncClass::UTR3 } else { FuncClass::UTR5 };
                return Some(TxAnno {
                    func:        utr,
                    gene_detail: tx_id.clone(),
                    exonic_func: ".".into(),
                    aa_change:   String::new(),
                    near_splice_boundary: false,
                });
            }

            // coding exon — patch in whether this position is within the
            // splicing-detection threshold of an exon boundary even though
            // it's fully exonic (e.g. last base of an exon), so ACMG BP7
            // can refuse to fire on a synonymous change right at a splice
            // junction (see Annotation::near_splice_boundary doc comment).
            let mut result = classify_coding_tx(variant, tx, &tx_id, gene, exon_no, mrna_db);
            result.near_splice_boundary = near_start || near_end;
            return Some(result);
        }
    }

    // Intron-relative HGVS.c (e.g. "1653+1", "1177-2") for coding
    // transcripts — this is the single largest category of HGVS.c
    // mismatches found against a real 95,599-variant ClinVar gold-standard
    // benchmark (splicing + intronic together were 98.9% of the "no c.
    // notation at all" gap). ClinVar's own curated Name field always
    // includes this for splice/intronic positions; VarNova previously
    // emitted nothing. No protein-level (p.) portion — these don't have a
    // direct protein consequence to report.
    let intron_aa_change = if !coding {
        String::new()
    } else if variant.ref_al.len() == 1 && variant.alt_al.len() == 1
        && variant.ref_al != "-" && variant.alt_al != "-"
    {
        // plain SNV — append the base-change suffix (90% of splicing/
        // intronic ClinVar variants in the gold-standard benchmark) to
        // match ClinVar's full HGVSc string (e.g. "c.4-1G>A").
        intron_relative_cds_pos(variant.start, tx).map(|pos| {
            let comp = |b: u8| -> u8 {
                match b.to_ascii_uppercase() {
                    b'A' => b'T', b'T' => b'A', b'C' => b'G', b'G' => b'C', other => other,
                }
            };
            let r = variant.ref_al.as_bytes()[0];
            let a = variant.alt_al.as_bytes()[0];
            let (rc, ac) = if tx.strand == Strand::Minus {
                (comp(r) as char, comp(a) as char)
            } else {
                (r.to_ascii_uppercase() as char, a.to_ascii_uppercase() as char)
            };
            format!("{gene}:{tx_id}:intron:c.{pos}{rc}>{ac}")
        }).unwrap_or_default()
    } else if variant.alt_al == "-" {
        // deletion entirely within the intron.
        intron_relative_range(variant.start, variant.end, tx).map(|(lo, hi)| {
            if lo == hi {
                format!("{gene}:{tx_id}:intron:c.{lo}del")
            } else {
                format!("{gene}:{tx_id}:intron:c.{lo}_{hi}del")
            }
        }).unwrap_or_default()
    } else if variant.ref_al == "-" {
        // insertion: variant.start is the anchor (base immediately before
        // the insertion); the next adjacent base in TRANSCRIPT direction
        // is +1 genomically on the plus strand, -1 on the minus strand.
        let next_genomic = if tx.strand == Strand::Minus {
            variant.start.saturating_sub(1)
        } else {
            variant.start + 1
        };
        intron_relative_pair_ordered(variant.start, next_genomic, tx).map(|(lo, hi)| {
            let ins_owned: Vec<u8> = if tx.strand == Strand::Minus {
                variant.alt_al.as_bytes().iter().rev().map(|&b| {
                    match b.to_ascii_uppercase() {
                        b'A' => b'T', b'T' => b'A', b'C' => b'G', b'G' => b'C', other => other,
                    }
                }).collect()
            } else {
                variant.alt_al.as_bytes().to_vec()
            };
            let seq = std::str::from_utf8(&ins_owned).unwrap_or("N");
            format!("{gene}:{tx_id}:intron:c.{lo}_{hi}ins{seq}")
        }).unwrap_or_default()
    } else {
        String::new()
    };

    if splicing {
        return Some(TxAnno {
            func:        FuncClass::SplicingVariant,
            gene_detail: splice_detail,
            exonic_func: ".".into(),
            aa_change:   intron_aa_change,
            near_splice_boundary: true,
        });
    }

    if in_exon { return None; }

    // intronic
    let func = if coding { FuncClass::Intronic } else { FuncClass::NcRNAIntronic };
    Some(TxAnno {
        func,
        gene_detail: tx_id.clone(),
        exonic_func: ".".into(),
        aa_change:   intron_aa_change,
        near_splice_boundary: false,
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
                        near_splice_boundary: false,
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
                    near_splice_boundary: false,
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
            aa_change: format!("{gene}:{tx_id}:exon{exon_no}:.:."), near_splice_boundary: false };
    }

    if variant.ref_al.len() != 1 || variant.alt_al.len() != 1 {
        // Try full HGVS delins notation (c.X_YdelinsABC) from mRNA first.
        if let Some(db) = mrna_db {
            if let Some(exonic) = classify_coding_delins(variant, tx, db, exon_no) {
                if exonic.func != FuncClass::UnknownExonic {
                    let hgvs = exonic.detail.splitn(2, ':')
                        .nth(1).unwrap_or("").replace(';', ":");
                    let exonic_func = exonic.func.as_exonic_str().to_string();
                    return TxAnno {
                        func:        exonic.func,
                        gene_detail: String::new(),
                        exonic_func,
                        aa_change:   format!("{gene}:{tx_id}:exon{exon_no}:{hgvs}"),
                        near_splice_boundary: false,
                    };
                }
            }
        }
        // Fallback (no mRNA db or position outside CDS): length-based frame call only.
        let net  = variant.alt_al.len() as i32 - variant.ref_al.len() as i32;
        let func = if net % 3 == 0 { FuncClass::NonframeshiftBlockSubstitution }
                   else             { FuncClass::FrameshiftBlockSubstitution };
        let exonic_func = func.as_exonic_str().to_string();
        return TxAnno { func, gene_detail: String::new(), exonic_func,
            aa_change: format!("{gene}:{tx_id}:exon{exon_no}:.:."), near_splice_boundary: false };
    }

    // SNV — use mRNA for codon-aware annotation
    if let Some(db) = mrna_db {
        if let Some(exonic) = classify_coding_snv(variant, tx, db) {
            if exonic.func == FuncClass::UnknownExonic {
                return TxAnno {
                    func: exonic.func, gene_detail: String::new(),
                    exonic_func: "unknown".into(), aa_change: "UNKNOWN".into(),
                    near_splice_boundary: false,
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
                near_splice_boundary: false,
            };
        }
    }

    // fallback (no mRNA)
    TxAnno {
        func:        FuncClass::NonsynonymousSNV,
        gene_detail: String::new(),
        exonic_func: "nonsynonymous SNV".into(),
        aa_change:   format!("{gene}:{tx_id}:exon{exon_no}:.:."),
        near_splice_boundary: false,
    }
}

// ── Intergenic ────────────────────────────────────────────────────────────────

fn intergenic(variant: &Variant, index: &GenomeIndex) -> Annotation {
    let (left, right) = index.nearest_flanking(&variant.chrom, variant.start);
    let mut genes = Vec::new();
    let mut dists = Vec::new();
    if let Some(tx) = left {
        genes.push(tx.gene.clone());
        dists.push(format!("dist={}", variant.start - tx.tx_end));
    }
    if let Some(tx) = right {
        genes.push(tx.gene.clone());
        dists.push(format!("dist={}", tx.tx_start - variant.start));
    }
    let gene = if genes.is_empty() { "NONE".to_string() } else { genes.join(",") };
    let gene_detail = dists.join(";");

    Annotation {
        variant:        variant.clone(),
        func:           FuncClass::Intergenic,
        func_str:       "intergenic".into(),
        gene,
        gene_detail,
        exonic_func:    ".".into(),
        aa_change_full: String::new(),
        near_splice_boundary: false,
        is_last_exon:   false,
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
                  info: None, tumor_vaf: None, vcf_original: None,
                  sv_type: None, sv_end: None, sv_len: None }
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
    fn test_cross_gene_ncrna_intronic_beats_coding_intronic() {
        // Two DIFFERENT genes overlapping the same intronic position — one
        // coding (GENEA, like MTOR), one non-coding (GENEB, like MTOR-AS1).
        // ANNOVAR's real behavior picks the ncRNA call here (verified
        // empirically against a real ANNOVAR run: MTOR/MTOR-AS1 and several
        // other coding/antisense-ncRNA gene pairs).
        let tx_coding = Transcript {
            name: "NM_A#1#99".to_string(), gene: "GENEA".to_string(),
            chrom: "1".to_string(), strand: Strand::Plus,
            tx_start: 100, tx_end: 250, cds_start: 100, cds_end: 250,
            exons: vec![(100, 150), (200, 250)], cds_len: 100, mrna_len: 100,
        };
        let tx_ncrna = Transcript {
            name: "NR_B#1#99".to_string(), gene: "GENEB".to_string(),
            chrom: "1".to_string(), strand: Strand::Plus,
            tx_start: 100, tx_end: 250, cds_start: 251, cds_end: 250, // non-coding
            exons: vec![(100, 150), (200, 250)], cds_len: 0, mrna_len: 100,
        };
        let index = GenomeIndex::build(vec![tx_coding, tx_ncrna]);

        let anno = annotate_gene(&snv("1", 175, "A", "T"), &index, None);
        assert_eq!(anno.func, FuncClass::NcRNAIntronic);
        assert_eq!(anno.gene, "GENEB");
    }

    #[test]
    fn test_same_gene_coding_beats_own_ncrna_isoform() {
        // The SAME gene's own coding + non-coding transcript isoforms (like
        // SCNN1D) — here the CODING isoform must win, the opposite
        // preference from the cross-gene case above. Verified empirically:
        // forcing ncRNA to win in this same-gene case regressed 8,807 real
        // rows against a single 1,942-row cross-gene win.
        let tx_coding = Transcript {
            name: "NM_A#1#99".to_string(), gene: "SAMEGENE".to_string(),
            chrom: "1".to_string(), strand: Strand::Plus,
            tx_start: 100, tx_end: 250, cds_start: 100, cds_end: 250,
            exons: vec![(100, 150), (200, 250)], cds_len: 100, mrna_len: 100,
        };
        let tx_ncrna = Transcript {
            name: "NR_A#1#99".to_string(), gene: "SAMEGENE".to_string(),
            chrom: "1".to_string(), strand: Strand::Plus,
            tx_start: 100, tx_end: 250, cds_start: 251, cds_end: 250,
            exons: vec![(100, 150), (200, 250)], cds_len: 0, mrna_len: 100,
        };
        let index = GenomeIndex::build(vec![tx_coding, tx_ncrna]);

        let anno = annotate_gene(&snv("1", 175, "A", "T"), &index, None);
        assert_eq!(anno.func, FuncClass::Intronic);
        assert_eq!(anno.gene, "SAMEGENE");
    }

    #[test]
    fn test_upstream_downstream_composite_from_two_flanking_genes() {
        // GENEA starts at 1000 (variant 900 is 100bp upstream of it).
        // GENEB ends at 800 (variant 900 is 100bp downstream of it).
        // Neither gene overlaps the other or the variant itself — this is
        // the MIR200A/MIR200B and ADPRS/TEKT2 case: ANNOVAR reports both
        // flanking genes joined, not a single winner.
        let tx_a = Transcript {
            name: "NM_A#1#99".to_string(), gene: "GENEA".to_string(),
            chrom: "1".to_string(), strand: Strand::Plus,
            tx_start: 1000, tx_end: 2000, cds_start: 1000, cds_end: 2000,
            exons: vec![(1000, 2000)], cds_len: 1000, mrna_len: 1000,
        };
        let tx_b = Transcript {
            name: "NM_B#1#99".to_string(), gene: "GENEB".to_string(),
            chrom: "1".to_string(), strand: Strand::Plus,
            tx_start: 0, tx_end: 800, cds_start: 0, cds_end: 800,
            exons: vec![(0, 800)], cds_len: 800, mrna_len: 800,
        };
        let index = GenomeIndex::build(vec![tx_a, tx_b]);

        let anno = annotate_gene(&snv("1", 900, "A", "T"), &index, None);
        assert_eq!(anno.func_str, "upstream;downstream");
        assert_eq!(anno.gene, "GENEA,GENEB");
    }

    #[test]
    fn test_utr5_utr3_composite_from_two_overlapping_genes() {
        // GENEA's UTR3 (after its CDS) overlaps GENEB's UTR5 (before its
        // CDS) at the same position — the ADIRF/AGAP11 case: two distinct
        // genes, genuinely different UTR sides, both true simultaneously.
        let tx_a = Transcript {
            name: "NM_A#1#99".to_string(), gene: "GENEA".to_string(),
            chrom: "1".to_string(), strand: Strand::Plus,
            tx_start: 100, tx_end: 500, cds_start: 100, cds_end: 300,
            exons: vec![(100, 500)], cds_len: 200, mrna_len: 400,
        };
        let tx_b = Transcript {
            name: "NM_B#1#99".to_string(), gene: "GENEB".to_string(),
            chrom: "1".to_string(), strand: Strand::Plus,
            tx_start: 350, tx_end: 700, cds_start: 600, cds_end: 700,
            exons: vec![(350, 700)], cds_len: 100, mrna_len: 350,
        };
        let index = GenomeIndex::build(vec![tx_a, tx_b]);

        let anno = annotate_gene(&snv("1", 400, "A", "T"), &index, None);
        assert_eq!(anno.func_str, "UTR5;UTR3");
        assert_eq!(anno.gene, "GENEA,GENEB");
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
    fn test_intergenic_reports_nearest_flanking_genes_not_none() {
        // ANNOVAR always reports the two nearest flanking genes for a truly
        // intergenic variant, however far away — verified against real
        // output: chr1:783006, ~4.4kb/34kb from LOC100288069/FAM87B, gets
        // "LOC100288069,FAM87B" with "dist=4372;dist=34365", not "NONE".
        // Without this, Gene.refGene concordance on WGS data (lots of
        // far-intergenic variants) crashes to ~46% even though Func/
        // ExonicFunc stay >99% — confirmed on real GIAB HG001/HG002 runs.
        let tx_left = Transcript {
            name: "NM_LEFT#1#99".to_string(), gene: "LEFTGENE".to_string(),
            chrom: "1".to_string(), strand: Strand::Plus,
            tx_start: 1000, tx_end: 2000, cds_start: 1000, cds_end: 2000,
            exons: vec![(1000, 2000)], cds_len: 1000, mrna_len: 1000,
        };
        let tx_right = Transcript {
            name: "NM_RIGHT#1#99".to_string(), gene: "RIGHTGENE".to_string(),
            chrom: "1".to_string(), strand: Strand::Plus,
            tx_start: 50_000, tx_end: 51_000, cds_start: 50_000, cds_end: 51_000,
            exons: vec![(50_000, 51_000)], cds_len: 1000, mrna_len: 1000,
        };
        let index = GenomeIndex::build(vec![tx_left, tx_right]);

        // Position 20000 — 18kb right of LEFTGENE's end, 30kb left of
        // RIGHTGENE's start, far beyond the 1000bp upstream/downstream
        // threshold on either side, so this must fall through to intergenic.
        let anno = annotate_gene(&snv("1", 20_000, "A", "T"), &index, None);
        assert_eq!(anno.func, FuncClass::Intergenic);
        assert_eq!(anno.gene, "LEFTGENE,RIGHTGENE");
        assert_eq!(anno.gene_detail, "dist=18000;dist=30000");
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
