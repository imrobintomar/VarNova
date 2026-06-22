use varnova_core::codon::{translate, translate_seq, rev_comp};
use varnova_core::types::{FuncClass, Strand, Transcript, Variant};
use varnova_io::mrna::MrnaDb;

/// Full codon-aware annotation for a coding variant (SNV or indel).
pub struct ExonicAnnotation {
    pub func:    FuncClass,
    /// HGVS-like detail: NM_007294:c.5266A>G:p.Lys1756Arg
    pub detail:  String,
}

/// Classify a coding SNV using the mRNA sequence.
/// Returns None if:
///   - variant is not a single-base substitution
///   - transcript not found in mRNA DB
///   - position cannot be mapped to a codon
pub fn classify_coding_snv(
    variant: &Variant,
    tx: &Transcript,
    mrna_db: &MrnaDb,
) -> Option<ExonicAnnotation> {
    // only single-base substitutions
    if variant.ref_al.len() != 1
        || variant.alt_al.len() != 1
        || variant.ref_al == "-"
        || variant.alt_al == "-"
    {
        return None;
    }

    let mrna = mrna_db.get(&tx.name)?;

    if !cds_is_valid(tx, mrna) {
        let tx_id = tx.name.split('#').next().unwrap_or(&tx.name);
        return Some(ExonicAnnotation { func: FuncClass::UnknownExonic, detail: format!("{tx_id}:?:?") });
    }

    let (mrna_pos, cds_mrna_start) = calc_positions(variant.start, tx)?;

    // variant is in UTR — not a coding SNV
    if mrna_pos < cds_mrna_start {
        return None;
    }

    let cds_pos   = mrna_pos - cds_mrna_start + 1; // 1-based position in CDS
    let codon_idx = (cds_pos - 1) / 3;             // 0-based codon index
    let frame     = (cds_pos - 1) % 3;             // 0-based position within codon

    // extract reference codon from mRNA
    let codon_start = (cds_mrna_start - 1) + codon_idx * 3;
    if codon_start as usize + 2 >= mrna.len() {
        return None;
    }
    let ref_codon: [u8; 3] = [
        mrna[codon_start as usize],
        mrna[codon_start as usize + 1],
        mrna[codon_start as usize + 2],
    ];

    // build alternate codon — complement on minus strand
    let alt_base = {
        let b = variant.alt_al.as_bytes()[0].to_ascii_uppercase();
        if tx.strand == Strand::Minus { complement(b) } else { b }
    };
    let mut alt_codon = ref_codon;
    alt_codon[frame as usize] = alt_base;

    let mito  = tx.chrom == "M" || tx.chrom == "MT";
    let aa_ref = translate(&ref_codon, mito);
    let aa_alt = translate(&alt_codon, mito);
    let aa_pos = codon_idx + 1; // 1-based

    let func = if codon_idx == 0 && aa_ref == b'M' && aa_alt != b'M' {
        FuncClass::StartLoss
    } else if aa_ref != b'*' && aa_alt == b'*' {
        FuncClass::StopGain
    } else if aa_ref == b'*' && aa_alt != b'*' {
        FuncClass::StopLoss
    } else if aa_ref == aa_alt {
        FuncClass::SynonymousSNV
    } else {
        FuncClass::NonsynonymousSNV
    };

    let tx_id = tx.name.split('#').next().unwrap_or(&tx.name);

    // HGVS-like detail string
    // DNA: c.123A>G  (position in CDS, ref base on coding strand, alt base)
    // Protein: p.Lys41Arg
    let ref_base_coding = if tx.strand == Strand::Minus {
        complement(variant.ref_al.as_bytes()[0].to_ascii_uppercase()) as char
    } else {
        variant.ref_al.as_bytes()[0].to_ascii_uppercase() as char
    };
    let alt_base_coding = if tx.strand == Strand::Minus {
        complement(variant.alt_al.as_bytes()[0].to_ascii_uppercase()) as char
    } else {
        variant.alt_al.as_bytes()[0].to_ascii_uppercase() as char
    };

    let detail = format!(
        "{}:c.{}{}>{};p.{}{}{}",
        tx_id,
        cds_pos,
        ref_base_coding,
        alt_base_coding,
        aa3(aa_ref),
        aa_pos,
        aa3(aa_alt),
    );

    Some(ExonicAnnotation { func, detail })
}

// ── helpers ───────────────────────────────────────────────────────────────────

/// Returns (mrna_pos, cds_mrna_start) — both 1-based positions in the mRNA.
///
/// mrna_pos      = position of the genomic variant in the mRNA sequence
/// cds_mrna_start = position where the CDS starts in the mRNA sequence
fn calc_positions(genomic_pos: u32, tx: &Transcript) -> Option<(u32, u32)> {
    match tx.strand {
        Strand::Plus => {
            let mrna_pos = genomic_to_mrna_plus(genomic_pos, &tx.exons)?;
            let cds_start = genomic_to_mrna_plus(tx.cds_start, &tx.exons)?;
            Some((mrna_pos, cds_start))
        }
        Strand::Minus => {
            let mrna_pos   = genomic_to_mrna_minus(genomic_pos, &tx.exons)?;
            // for minus strand, CDS "start" in mRNA coords = cds_end in genomic
            let cds_start  = genomic_to_mrna_minus(tx.cds_end, &tx.exons)?;
            Some((mrna_pos, cds_start))
        }
    }
}

/// Convert a genomic position to a 1-based mRNA position on the + strand.
fn genomic_to_mrna_plus(pos: u32, exons: &[(u32, u32)]) -> Option<u32> {
    let mut offset = 0u32;
    for &(es, ee) in exons {
        if pos >= es && pos <= ee {
            return Some(offset + (pos - es) + 1);
        }
        offset += ee - es + 1;
    }
    None
}

/// Convert a genomic position to a 1-based mRNA position on the − strand.
/// On the minus strand the mRNA runs right→left in genomic coords.
fn genomic_to_mrna_minus(pos: u32, exons: &[(u32, u32)]) -> Option<u32> {
    let mut offset = 0u32;
    for &(es, ee) in exons.iter().rev() {
        if pos >= es && pos <= ee {
            return Some(offset + (ee - pos) + 1);
        }
        offset += ee - es + 1;
    }
    None
}

/// Validate that a transcript's CDS, as recorded in the gene DB, actually
/// starts with ATG and ends in a stop codon. ANNOVAR defers to "unknown"
/// for any transcript that fails this check rather than trust a CDS/reading
/// frame it can't validate (seen empirically: NM_017940/NBPF1 in hg38
/// refGene has a CDS ending "AAG", not a stop codon — a malformed database
/// entry, not a real biological frameshift in this specific variant).
fn cds_is_valid(tx: &Transcript, mrna: &[u8]) -> bool {
    let (cds_mrna_start, cds_mrna_end) = match tx.strand {
        Strand::Plus => (
            genomic_to_mrna_plus(tx.cds_start, &tx.exons),
            genomic_to_mrna_plus(tx.cds_end, &tx.exons),
        ),
        Strand::Minus => (
            genomic_to_mrna_minus(tx.cds_end, &tx.exons),
            genomic_to_mrna_minus(tx.cds_start, &tx.exons),
        ),
    };
    let (Some(s), Some(e)) = (cds_mrna_start, cds_mrna_end) else { return false };
    if s == 0 || s > e || e as usize > mrna.len() {
        return false;
    }
    let cds = &mrna[(s - 1) as usize..e as usize];
    if cds.len() < 6 || cds.len() % 3 != 0 {
        return false;
    }
    let mito = tx.chrom == "M" || tx.chrom == "MT";
    let starts_with_atg = &cds[0..3] == b"ATG";
    let stop_codon = [cds[cds.len() - 3], cds[cds.len() - 2], cds[cds.len() - 1]];
    let ends_with_stop = translate(&stop_codon, mito) == b'*';
    starts_with_atg && ends_with_stop
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T', b'T' => b'A', b'G' => b'C', b'C' => b'G', _ => b'N',
    }
}

fn aa3(aa: u8) -> &'static str {
    match aa {
        b'A' => "Ala", b'R' => "Arg", b'N' => "Asn", b'D' => "Asp",
        b'C' => "Cys", b'E' => "Glu", b'Q' => "Gln", b'G' => "Gly",
        b'H' => "His", b'I' => "Ile", b'L' => "Leu", b'K' => "Lys",
        b'M' => "Met", b'F' => "Phe", b'P' => "Pro", b'S' => "Ser",
        b'T' => "Thr", b'W' => "Trp", b'Y' => "Tyr", b'V' => "Val",
        b'*' => "Ter", _   => "???",
    }
}

// ── Coding indel HGVS ─────────────────────────────────────────────────────────

/// Classify a coding insertion or deletion with full HGVS notation.
/// Returns None if the transcript is not in the mRNA DB.
pub fn classify_coding_indel(
    variant: &Variant,
    tx:      &Transcript,
    mrna_db: &MrnaDb,
    exon_no: u32,
) -> Option<ExonicAnnotation> {
    let mrna = mrna_db.get(&tx.name)?;
    let tx_id = tx.name.split('#').next().unwrap_or(&tx.name);
    let mito  = tx.chrom == "M" || tx.chrom == "MT";

    if !cds_is_valid(tx, mrna) {
        return Some(ExonicAnnotation { func: FuncClass::UnknownExonic, detail: format!("{tx_id}:?:?") });
    }

    let (mrna_pos, cds_mrna_start) = calc_positions(variant.start, tx)?;
    if mrna_pos < cds_mrna_start { return None; }
    let cds_pos = mrna_pos - cds_mrna_start + 1; // 1-based CDS position

    if variant.is_insertion() {
        // insertion: ref="-", alt=bases (given on the genomic/plus strand by VCF
        // convention). On a minus-strand transcript the coding-strand sequence
        // is the reverse complement of those bases.
        let ins_owned: Vec<u8> = if tx.strand == Strand::Minus {
            variant.alt_al.as_bytes().iter().rev().map(|&b| complement(b)).collect()
        } else {
            variant.alt_al.as_bytes().to_vec()
        };
        let ins = ins_owned.as_slice();
        let ins_len = ins.len() as u32;

        // check for duplication (HGVS: c.5266dup vs c.5266_5267ins)
        let prev_start = (cds_mrna_start as usize - 1) + (cds_pos as usize) - ins.len();
        let is_dup = if prev_start + ins.len() <= mrna.len() {
            &mrna[prev_start..prev_start + ins.len()] == ins
        } else { false };

        let cdna = if is_dup && ins_len == 1 {
            format!("c.{}dup{}", cds_pos - 1, ins[0] as char)
        } else if is_dup {
            format!("c.{}_{}dup", cds_pos - ins_len, cds_pos - 1)
        } else {
            format!("c.{}_{}ins{}", cds_pos - 1, cds_pos,
                    std::str::from_utf8(ins).unwrap_or("N"))
        };

        let func = if ins_len % 3 == 0 {
            FuncClass::NonframeshiftInsertion
        } else {
            FuncClass::FrameshiftInsertion
        };

        // protein-level annotation
        let aa_pos = (cds_pos - 1) / 3 + 1;
        let prot = if func == FuncClass::FrameshiftInsertion {
            let codon_start = (cds_mrna_start as usize - 1) + ((cds_pos as usize - 1) / 3) * 3;
            if codon_start + 2 < mrna.len() {
                let wt_codon = [mrna[codon_start], mrna[codon_start+1], mrna[codon_start+2]];
                let wt_aa = translate(&wt_codon, mito);
                format!("p.{}{}fs", aa3(wt_aa), aa_pos)
            } else { "p.?".into() }
        } else { "p.?".into() };

        return Some(ExonicAnnotation {
            func,
            detail: format!("{tx_id}:{cdna}:{prot}"),
        });
    }

    if variant.is_deletion() {
        let del_len = variant.end - variant.start + 1;

        // cds_pos comes from variant.start; on a minus-strand transcript,
        // variant.start maps to the HIGHER cds coordinate than variant.end
        // (mRNA runs opposite to genomic direction), so the raw pair can come
        // back reversed. Always resolve to (lower, higher) explicitly.
        let (cds_del_start, cds_del_end) = if del_len == 1 {
            (cds_pos, cds_pos)
        } else {
            let (mrna_end, _) = calc_positions(variant.end, tx)?;
            let raw_cds_end = mrna_end - cds_mrna_start + 1;
            (cds_pos.min(raw_cds_end), cds_pos.max(raw_cds_end))
        };

        let cdna = if del_len == 1 {
            format!("c.{}del", cds_del_start)
        } else {
            format!("c.{}_{}del", cds_del_start, cds_del_end)
        };

        let func = if del_len % 3 == 0 {
            FuncClass::NonframeshiftDeletion
        } else {
            FuncClass::FrameshiftDeletion
        };

        let aa_pos = (cds_del_start - 1) / 3 + 1;
        let prot = if func == FuncClass::FrameshiftDeletion {
            let codon_start = (cds_mrna_start as usize - 1) + ((cds_del_start as usize - 1) / 3) * 3;
            if codon_start + 2 < mrna.len() {
                let wt_codon = [mrna[codon_start], mrna[codon_start+1], mrna[codon_start+2]];
                let wt_aa = translate(&wt_codon, mito);
                format!("p.{}{}fs", aa3(wt_aa), aa_pos)
            } else { "p.?".into() }
        } else {
            // in-frame deletion: p.Lys41del or p.Lys41_Arg43del
            let aa_end = (cds_del_end - 1) / 3 + 1;
            let codon_s = (cds_mrna_start as usize - 1) + ((cds_del_start as usize - 1) / 3) * 3;
            let wt_aa_s = if codon_s + 2 < mrna.len() {
                let c = [mrna[codon_s], mrna[codon_s+1], mrna[codon_s+2]];
                aa3(translate(&c, mito)).to_string()
            } else { "?".into() };
            if aa_end == aa_pos {
                format!("p.{}{}del", wt_aa_s, aa_pos)
            } else {
                format!("p.{}{}_{}{}del", wt_aa_s, aa_pos, wt_aa_s, aa_end)
            }
        };

        return Some(ExonicAnnotation {
            func,
            detail: format!("{tx_id}:{cdna}:{prot}"),
        });
    }

    None
}

// ── tests ─────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use varnova_core::types::{Strand, Transcript};

    fn make_tx(strand: Strand, exons: Vec<(u32, u32)>, cds_start: u32, cds_end: u32) -> Transcript {
        Transcript {
            name:      "NM_TEST#1#100".to_string(),
            gene:      "TEST".to_string(),
            chrom:     "1".to_string(),
            strand,
            tx_start:  exons[0].0,
            tx_end:    exons.last().unwrap().1,
            cds_start,
            cds_end,
            cds_len:   0,
            mrna_len:  0,
            exons,
        }
    }

    struct FakeMrna(Vec<u8>);
    impl FakeMrna {
        // Build mRNA with given sequence accessible via get("NM_TEST")
        fn db(seq: &[u8]) -> MrnaDbMock { MrnaDbMock(seq.to_vec()) }
    }

    struct MrnaDbMock(Vec<u8>);
    impl MrnaDbMock {
        fn get(&self, _name: &str) -> Option<&[u8]> { Some(&self.0) }
    }

    #[test]
    fn test_mrna_pos_plus_strand() {
        // exon 1: 100-200, exon 2: 300-400
        let exons = vec![(100u32, 200u32), (300u32, 400u32)];
        // genomic 150 → mrna position 51 (0+50+1)
        let pos = genomic_to_mrna_plus(150, &exons).unwrap();
        assert_eq!(pos, 51);
        // genomic 305 → mrna position 107 (101 from exon1 + 6)
        let pos = genomic_to_mrna_plus(305, &exons).unwrap();
        assert_eq!(pos, 107);
    }

    #[test]
    fn test_mrna_pos_minus_strand() {
        let exons = vec![(100u32, 200u32), (300u32, 400u32)];
        // minus strand: mRNA runs from 400 downward
        // genomic 395 → mrna pos 1+0+5+1 = wrong, let me think
        // exons.rev() = [(300,400), (100,200)]
        // pos=395 in (300,400): offset=0, mrna = 0 + (400-395) + 1 = 6
        let pos = genomic_to_mrna_minus(395, &exons).unwrap();
        assert_eq!(pos, 6);
    }

    #[test]
    fn test_synonymous_detection() {
        // ATG (Met) → ATG is impossible with one base change
        // Test: TTT (Phe) codon, change pos 3: TTT→TTC = still Phe = synonymous
        // mRNA: [UTR 10 bases] [CDS starts] TTT...
        // UTR: AAAAAAAAAA (10) then TTT = positions 11,12,13 in mRNA
        // CDS starts at mRNA pos 11 → genomic pos 111 in plus-strand exon (100,200)
        // cds_start=111 genomically, variant at 111 = first base of first codon
        // exon: genomic 100-200
        // CDS starts at genomic 110 → mRNA position 11 (1-based) → index 10 (0-based)
        // mRNA layout: 10 A's (UTR, indices 0-9) + TTT + AAA + GGG (CDS, indices 10-18)
        let exons     = vec![(100u32, 200u32)];
        let cds_start = 110u32;
        let tx = make_tx(Strand::Plus, exons, cds_start, 199);

        let mut mrna = vec![b'A'; 10]; // 10-base UTR
        mrna.extend_from_slice(b"TTTAAAGGG"); // TTT=Phe, AAA=Lys, GGG=Gly
        let db = MrnaDbMock(mrna);

        // variant: pos 112 (3rd base of first codon), T→C
        // genomic 110=T, 111=T, 112=T  →  TTT→TTC = Phe→Phe = synonymous
        let variant = Variant {
            chrom:  "1".to_string(),
            start:  112,
            end:    112,
            ref_al: "T".to_string(),
            alt_al: "C".to_string(),
            info:   None,
            tumor_vaf: None,
            vcf_original: None,
        };

        // manual verification:
        // mrna_pos(112) = 112-100+1 = 13
        // cds_mrna_start = 110-100+1 = 11
        // cds_pos = 13-11+1 = 3  (3rd base of CDS)
        // codon_idx=0, frame=2
        // codon_start(0-based) = (11-1) + 0*3 = 10
        // ref_codon = mrna[10..13] = T,T,T = TTT = Phe
        // alt_codon[2]=C → TTC = Phe  → synonymous
        let mrna_pos = genomic_to_mrna_plus(112, &tx.exons).unwrap();
        let cds_mrna = genomic_to_mrna_plus(tx.cds_start, &tx.exons).unwrap();
        assert_eq!(mrna_pos, 13);
        assert_eq!(cds_mrna, 11);
        let cds_pos   = mrna_pos - cds_mrna + 1;
        let codon_idx = (cds_pos - 1) / 3;
        let frame     = (cds_pos - 1) % 3;
        assert_eq!(cds_pos,   3);
        assert_eq!(codon_idx, 0);
        assert_eq!(frame,     2);

        let codon_start = (cds_mrna as usize - 1) + codon_idx as usize * 3;
        let ref_codon = [db.0[codon_start], db.0[codon_start+1], db.0[codon_start+2]];
        let mut alt_codon = ref_codon;
        alt_codon[frame as usize] = b'C';
        assert_eq!(translate(&ref_codon, false), b'F'); // Phe
        assert_eq!(translate(&alt_codon, false), b'F'); // Phe → synonymous ✓
    }

    #[test]
    fn test_inframe_indel_is_nonframeshift_not_nonsynonymous() {
        use rustc_hash::FxHashMap;
        use varnova_io::mrna::MrnaDb;

        // exon: genomic 100-200, CDS starts at 110, UTR = 10 A's then CDS
        // CDS must be a valid ORF (ATG...stop) to pass cds_is_valid().
        let exons     = vec![(100u32, 200u32)];
        let cds_start = 110u32;
        let tx = make_tx(Strand::Plus, exons, cds_start, 121);

        let mut mrna = vec![b'A'; 10]; // UTR
        mrna.extend_from_slice(b"ATGCCCGGGTAA"); // Met-Pro-Gly-Stop, valid ORF
        let mut map = FxHashMap::default();
        map.insert("NM_TEST".to_string(), mrna);
        let db = MrnaDb::from_map(map);

        // 3-base in-frame insertion at first CDS position (genomic 110)
        let ins = Variant {
            chrom: "1".to_string(),
            start: 110,
            end:   110,
            ref_al: "-".to_string(),
            alt_al: "GGG".to_string(),
            info: None,
            tumor_vaf: None,
            vcf_original: None,
        };
        let result = classify_coding_indel(&ins, &tx, &db, 1).unwrap();
        assert_eq!(result.func, FuncClass::NonframeshiftInsertion);
        assert_ne!(result.func, FuncClass::NonsynonymousSNV);

        // 3-base in-frame deletion spanning genomic 110-112
        let del = Variant {
            chrom: "1".to_string(),
            start: 110,
            end:   112,
            ref_al: "AAA".to_string(),
            alt_al: "-".to_string(),
            info: None,
            tumor_vaf: None,
            vcf_original: None,
        };
        let result = classify_coding_indel(&del, &tx, &db, 1).unwrap();
        assert_eq!(result.func, FuncClass::NonframeshiftDeletion);
        assert_ne!(result.func, FuncClass::NonsynonymousSNV);
    }

    #[test]
    fn test_minus_strand_insertion_reverse_complements_bases() {
        use rustc_hash::FxHashMap;
        use varnova_io::mrna::MrnaDb;

        // single exon 100-200, minus strand. CDS spans mRNA positions 1-60
        // (genomic 141-200) — must be a valid ORF (ATG...stop) for cds_is_valid().
        let exons = vec![(100u32, 200u32)];
        let tx = make_tx(Strand::Minus, exons, 141, 200);

        let mut mrna = b"ATG".to_vec();
        mrna.extend(std::iter::repeat(b'T').take(54)); // no duplication match anywhere
        mrna.extend_from_slice(b"TAA");
        let mut map = FxHashMap::default();
        map.insert("NM_TEST".to_string(), mrna);
        let db = MrnaDb::from_map(map);

        // insertion of "AGG" (genomic/VCF ALT orientation) at genomic 150
        let ins = Variant {
            chrom: "1".to_string(), start: 150, end: 150,
            ref_al: "-".to_string(), alt_al: "AGG".to_string(),
            info: None, tumor_vaf: None, vcf_original: None,
        };
        let result = classify_coding_indel(&ins, &tx, &db, 1).unwrap();
        // coding-strand bases must be the reverse complement of genomic ALT "AGG" → "CCT"
        assert!(result.detail.contains("insCCT"), "detail was: {}", result.detail);
        assert!(!result.detail.contains("insAGG"), "detail was: {}", result.detail);
    }

    #[test]
    fn test_minus_strand_deletion_range_ascending() {
        use rustc_hash::FxHashMap;
        use varnova_io::mrna::MrnaDb;

        // CDS spans mRNA positions 1-60 (genomic 141-200) — must be a valid
        // ORF (ATG...stop) for cds_is_valid().
        let exons = vec![(100u32, 200u32)];
        let tx = make_tx(Strand::Minus, exons, 141, 200);

        let mut mrna = b"ATG".to_vec();
        mrna.extend(std::iter::repeat(b'T').take(54));
        mrna.extend_from_slice(b"TAA");
        let mut map = FxHashMap::default();
        map.insert("NM_TEST".to_string(), mrna);
        let db = MrnaDb::from_map(map);

        // 3-base deletion at genomic 148-150
        let del = Variant {
            chrom: "1".to_string(), start: 148, end: 150,
            ref_al: "AAA".to_string(), alt_al: "-".to_string(),
            info: None, tumor_vaf: None, vcf_original: None,
        };
        let result = classify_coding_indel(&del, &tx, &db, 1).unwrap();
        // HGVS ranges must be ascending (lower cds position first)
        assert!(result.detail.contains("c.51_53del"), "detail was: {}", result.detail);
    }

    #[test]
    fn test_malformed_cds_defers_to_unknown_exonic() {
        use rustc_hash::FxHashMap;
        use varnova_io::mrna::MrnaDb;

        // exon 100-200, plus strand, CDS = "ATGCCCGGGAAG" — starts with ATG
        // but does NOT end in a stop codon (AAG = Lys), same defect found in
        // NM_017940 (NBPF1) in a real hg38 refGene database.
        let exons = vec![(100u32, 200u32)];
        let tx = make_tx(Strand::Plus, exons, 110, 121);

        let mut mrna = vec![b'A'; 10];
        mrna.extend_from_slice(b"ATGCCCGGGAAG");
        let mut map = FxHashMap::default();
        map.insert("NM_TEST".to_string(), mrna);
        let db = MrnaDb::from_map(map);

        // SNV inside the CDS — should defer to unknown, not confidently translate
        let snv = Variant {
            chrom: "1".to_string(), start: 113, end: 113,
            ref_al: "C".to_string(), alt_al: "T".to_string(),
            info: None, tumor_vaf: None, vcf_original: None,
        };
        let result = classify_coding_snv(&snv, &tx, &db);
        assert_eq!(result.unwrap().func, FuncClass::UnknownExonic);
    }
}
