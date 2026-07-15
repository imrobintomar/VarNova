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

    // HGVS uses 'p.Lys510=' for a synonymous change (no protein-level
    // change), not the literal 'p.Lys510Lys' repetition — verified against
    // real ClinVar Name-field notation, which always uses '='. Matching
    // this directly avoids spurious HGVS.p mismatches for every synonymous
    // SNV when comparing against ClinVar's own curated notation.
    let prot = if func == FuncClass::SynonymousSNV {
        format!("p.{}{}=", aa3(aa_ref), aa_pos)
    } else {
        format!("p.{}{}{}", aa3(aa_ref), aa_pos, aa3(aa_alt))
    };

    let detail = format!(
        "{}:c.{}{}>{};{}",
        tx_id,
        cds_pos,
        ref_base_coding,
        alt_base_coding,
        prot,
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

/// HGVS intron-relative cDNA position for a genomic position that falls
/// strictly inside an intron of `tx` (not inside any exon) — e.g.
/// "1653+1" or "1177-2". Convention: offset from whichever flanking exon
/// boundary is closer — '+' from the upstream (5') exon's last base when
/// in the intron's first half, '-' from the downstream (3') exon's first
/// base when in the second half. This is responsible for the single
/// largest category of HGVS.c mismatches found against a real 95,599-
/// variant ClinVar gold-standard benchmark (splicing 88.7% + intronic
/// 10.2% of the gap) — VarNova previously emitted no c. notation at all
/// for non-exonic positions. Returns None for non-coding transcripts, a
/// position not genuinely between two exons of this transcript, or an
/// anchor exon boundary outside the CDS (5'/3' UTR-adjacent introns —
/// HGVS uses a different c.-10/c.*5 convention there, not handled here).
pub fn intron_relative_cds_pos(genomic_pos: u32, tx: &Transcript) -> Option<String> {
    let (cds_pos, sign, offset) = intron_relative_cds_pos_raw(genomic_pos, tx)?;
    Some(format!("{cds_pos}{sign}{offset}"))
}

/// Same computation as `intron_relative_cds_pos`, but returns the raw
/// (anchor cds position, sign, offset) instead of a formatted string —
/// lets callers combine two intronic positions into a range (e.g. for a
/// deletion/insertion spanning multiple intronic bases) when they share
/// the same anchor and sign, rather than re-parsing a formatted string.
fn intron_relative_cds_pos_raw(genomic_pos: u32, tx: &Transcript) -> Option<(u32, char, u32)> {
    if tx.exons.len() < 2 || !tx.is_coding() {
        return None;
    }
    // exons in 5'->3' transcript-direction order
    let ordered: Vec<(u32, u32)> = if tx.strand == Strand::Minus {
        tx.exons.iter().rev().cloned().collect()
    } else {
        tx.exons.clone()
    };
    for i in 0..ordered.len() - 1 {
        let (cur_s, cur_e) = ordered[i];
        let (next_s, next_e) = ordered[i + 1];
        let (intron_lo, intron_hi, upstream_exon_end, downstream_exon_start) = if tx.strand == Strand::Plus {
            (cur_e + 1, next_s.saturating_sub(1), cur_e, next_s)
        } else {
            (next_e + 1, cur_s.saturating_sub(1), cur_s, next_e)
        };
        if intron_lo > intron_hi || genomic_pos < intron_lo || genomic_pos > intron_hi {
            continue;
        }
        let dist_upstream = if tx.strand == Strand::Plus {
            genomic_pos - upstream_exon_end
        } else {
            upstream_exon_end - genomic_pos
        };
        let dist_downstream = if tx.strand == Strand::Plus {
            downstream_exon_start - genomic_pos
        } else {
            genomic_pos - downstream_exon_start
        };
        let (anchor_genomic, offset, sign) = if dist_upstream <= dist_downstream {
            (upstream_exon_end, dist_upstream, '+')
        } else {
            (downstream_exon_start, dist_downstream, '-')
        };
        let (mrna_pos, cds_mrna_start) = calc_positions(anchor_genomic, tx)?;
        if mrna_pos < cds_mrna_start {
            return None; // anchor exon boundary is in the 5' UTR
        }
        let cds_end_mrna = calc_positions(
            if tx.strand == Strand::Plus { tx.cds_end } else { tx.cds_start },
            tx,
        )?.0;
        if mrna_pos > cds_end_mrna {
            return None; // anchor exon boundary is in the 3' UTR
        }
        let cds_pos = mrna_pos - cds_mrna_start + 1;
        return Some((cds_pos, sign, offset));
    }
    None
}

/// Intron-relative HGVS.c range for an indel spanning two intronic genomic
/// positions (e.g. "1653+1_1653+3del") — only handles the common case
/// where both endpoints fall in the same intron on the same side of the
/// donor/acceptor midpoint (same anchor cds position and sign); anything
/// crossing the midpoint or an exon boundary returns None and falls back
/// to no c. notation, same as before this function existed.
pub fn intron_relative_range(start: u32, end: u32, tx: &Transcript) -> Option<(String, String)> {
    let (cds1, sign1, off1) = intron_relative_cds_pos_raw(start, tx)?;
    let (cds2, sign2, off2) = intron_relative_cds_pos_raw(end, tx)?;
    if cds1 != cds2 || sign1 != sign2 {
        return None;
    }
    let (lo, hi) = if off1 <= off2 { (off1, off2) } else { (off2, off1) };
    Some((format!("{cds1}{sign1}{lo}"), format!("{cds1}{sign1}{hi}")))
}

/// Like `intron_relative_range`, but preserves input order instead of
/// sorting by offset — needed for insertion notation ("c.X_Yins..."),
/// where X must be the anchor (immediately before the insertion) and Y
/// the next adjacent base in transcript direction, regardless of which
/// has the numerically larger offset (on the '-' side of an intron,
/// moving toward the downstream exon DECREASES the offset, so anchor-then-
/// next is not always ascending).
pub fn intron_relative_pair_ordered(first: u32, second: u32, tx: &Transcript) -> Option<(String, String)> {
    let (cds1, sign1, off1) = intron_relative_cds_pos_raw(first, tx)?;
    let (cds2, sign2, off2) = intron_relative_cds_pos_raw(second, tx)?;
    if cds1 != cds2 || sign1 != sign2 {
        return None;
    }
    Some((format!("{cds1}{sign1}{off1}"), format!("{cds1}{sign1}{off2}")))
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

/// Build the altered mRNA (splicing in `extra` bases or removing `removed` bases
/// starting at `shift_pos`), then translate codon-by-codon from the first
/// affected codon.  Returns (alt_aa_at_first_affected_codon, Some(codons_to_stop))
/// where the count is inclusive of the stop codon itself (Ter1 = stop is the very
/// first new codon).  Returns None for the distance when the altered mRNA runs off
/// the end before a stop is encountered (reads through into UTR/intron sequence).
fn stop_distance(
    mrna:      &[u8],
    cds_start: usize,  // 0-based index of first CDS base in mrna
    shift_pos: usize,  // 0-based position of first altered base in original mrna
    extra:     &[u8],  // bases to insert (empty for deletions)
    removed:   usize,  // bases to remove (0 for insertions)
    mito:      bool,
) -> (u8, Option<u32>) {
    let split = shift_pos.min(mrna.len());
    let after = (shift_pos + removed).min(mrna.len());
    let altered: Vec<u8> = mrna[..split].iter()
        .chain(extra)
        .chain(&mrna[after..])
        .copied().collect();
    let codon_idx = split.saturating_sub(cds_start) / 3;
    let scan_from = cds_start + codon_idx * 3;
    let alt_aa = if scan_from + 2 < altered.len() {
        translate(&[altered[scan_from], altered[scan_from+1], altered[scan_from+2]], mito)
    } else { b'?' };
    let mut pos = scan_from;
    let mut dist = 0u32;
    loop {
        if pos + 2 >= altered.len() { return (alt_aa, None); }
        let aa = translate(&[altered[pos], altered[pos+1], altered[pos+2]], mito);
        dist += 1;
        if aa == b'*' { return (alt_aa, Some(dist)); }
        pos += 3;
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
        let ins_len = ins_owned.len() as u32;

        // HGVS 3'-rule via single-base rotation — the textbook indel-
        // normalization algorithm (the same one bcftools norm/vt normalize/
        // Mutalyzer/VEP's --hgvs mode use): an insertion of `ins` right
        // after position p is equivalent to inserting the 1-base-rotated
        // sequence right after p+1, as long as the base entering the
        // window (mrna[p+1]) equals the base leaving it (ins[0]). Repeating
        // single-base steps (rather than whole-block shifts of ins.len() at
        // a time) finds the true rightmost (most 3') equivalent position
        // for ANY repeat period, not just ones that evenly divide the
        // insertion length — verified against real ClinVar gold-standard
        // mismatches where a whole-block shift stopped short (e.g.
        // c.570_574dup vs ClinVar's correct c.574_578dup for the same
        // GGGCC insertion, whose underlying repeat period is shorter than
        // the 5-base insertion length).
        let mut ins_rot = ins_owned;
        let mut ins_point = cds_mrna_start as usize + cds_pos as usize - 2; // 0-based; insert right after this index
        loop {
            let next = ins_point + 1;
            if next >= mrna.len() || mrna[next] != ins_rot[0] {
                break;
            }
            ins_rot.remove(0);
            ins_rot.push(mrna[next]);
            ins_point += 1;
        }
        let ins = ins_rot.as_slice();
        let cds_pos = (ins_point as u32) + 2 - cds_mrna_start;

        // check for duplication (HGVS: c.5266dup vs c.5266_5267ins) at the
        // now-canonical (rightmost) position.
        let is_dup = (ins_point + 1) >= ins.len()
            && &mrna[ins_point + 1 - ins.len()..ins_point + 1] == ins;

        // NOTE: cds_pos here is the cds position of the base AT ins_point
        // itself (the last base before the insertion gap) — for a true
        // duplication that IS the duplicated base, so the dup range must
        // END at cds_pos (not cds_pos-1). Pre-existing off-by-one, only
        // surfaced now because the 3'-rule shift above made it possible to
        // write a test with a concrete, hand-verifiable expected position.
        let cdna = if is_dup && ins_len == 1 {
            format!("c.{}dup{}", cds_pos, ins[0] as char)
        } else if is_dup {
            format!("c.{}_{}dup", cds_pos - ins_len + 1, cds_pos)
        } else {
            // Same off-by-one as the dup case above: cds_pos is the anchor
            // (last base before the gap), so the flanking pair for a plain
            // insertion is (cds_pos, cds_pos+1), not (cds_pos-1, cds_pos) —
            // confirmed systematic via real ClinVar data: 506 cases where
            // VarNova and ClinVar reported the identical inserted content
            // but VarNova's position was exactly 1 lower, vs only 6 cases
            // with any other offset.
            format!("c.{}_{}ins{}", cds_pos, cds_pos + 1,
                    std::str::from_utf8(ins).unwrap_or("N"))
        };

        let func = if ins_len % 3 == 0 {
            FuncClass::NonframeshiftInsertion
        } else {
            FuncClass::FrameshiftInsertion
        };

        // protein-level annotation — derived from the SAME canonical
        // (shifted) position, matching HGVS/ClinVar convention.
        let aa_pos = (cds_pos - 1) / 3 + 1;
        let prot = if func == FuncClass::FrameshiftInsertion {
            let codon_start = (cds_mrna_start as usize - 1) + ((cds_pos as usize - 1) / 3) * 3;
            if codon_start + 2 < mrna.len() {
                let wt_codon = [mrna[codon_start], mrna[codon_start+1], mrna[codon_start+2]];
                let wt_aa = translate(&wt_codon, mito);
                let (alt_aa, stop_d) = stop_distance(mrna, cds_mrna_start as usize - 1,
                                                     ins_point + 1, ins, 0, mito);
                match stop_d {
                    Some(d) => format!("p.{}{}{}fs*{}", aa3(wt_aa), aa_pos, aa3(alt_aa), d),
                    None    => format!("p.{}{}{}fs*?", aa3(wt_aa), aa_pos, aa3(alt_aa)),
                }
            } else { "p.?".into() }
        } else {
            // NonframeshiftInsertion: HGVS.p in-frame insertion notation
            let c0 = (cds_mrna_start as usize - 1) + ((cds_pos as usize - 1) / 3) * 3;
            let c1 = c0 + 3;
            let aa_before = if c0 + 2 < mrna.len() {
                aa3(translate(&[mrna[c0], mrna[c0+1], mrna[c0+2]], mito))
            } else { "?" };
            let aa_after = if c1 + 2 < mrna.len() {
                aa3(translate(&[mrna[c1], mrna[c1+1], mrna[c1+2]], mito))
            } else { "?" };
            let n_ins_aa = ins.len() / 3;
            let inserted: String = (0..n_ins_aa)
                .map(|i| aa3(translate(&[ins[i*3], ins[i*3+1], ins[i*3+2]], mito)))
                .collect::<Vec<_>>().join("");
            format!("p.{}{}_{}{}ins{}", aa_before, aa_pos, aa_after, aa_pos + 1, inserted)
        };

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

        // HGVS 3'-rule via single-base rotation, same principle and same
        // reason as the insertion case above: shifting the deletion window
        // one base at a time (rather than in whole-del_len blocks) finds
        // the true rightmost equivalent position for any repeat period —
        // a deletion of mrna[s..s+L) is equivalent to mrna[s+1..s+1+L) iff
        // the base leaving the window (mrna[s]) equals the base entering it
        // (mrna[s+L]); no need to track deleted content itself, only the
        // window's start index, since the deletion's c. notation is
        // position-only (no base letters).
        let del_len_usize = del_len as usize;
        let mut del_start_abs = cds_mrna_start as usize + cds_del_start as usize - 2;
        loop {
            let after = del_start_abs + del_len_usize;
            if after >= mrna.len() || mrna[after] != mrna[del_start_abs] {
                break;
            }
            del_start_abs += 1;
        }
        let cds_del_start = (del_start_abs as u32) + 2 - cds_mrna_start;
        let cds_del_end = cds_del_start + del_len - 1;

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
                let (alt_aa, stop_d) = stop_distance(mrna, cds_mrna_start as usize - 1,
                                                     del_start_abs, &[], del_len_usize, mito);
                match stop_d {
                    Some(d) => format!("p.{}{}{}fs*{}", aa3(wt_aa), aa_pos, aa3(alt_aa), d),
                    None    => format!("p.{}{}{}fs*?", aa3(wt_aa), aa_pos, aa3(alt_aa)),
                }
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

/// HGVS c. notation for a coding block-substitution (delins). Called from
/// gene.rs only when both ref_al and alt_al are non-"-" and at least one
/// has length > 1 (SNVs are handled by `classify_coding_snv`).
/// Produces `c.X_YdelinsABC` notation per HGVS 2.0, section 3.5.
pub fn classify_coding_delins(
    variant: &Variant,
    tx:      &Transcript,
    mrna_db: &MrnaDb,
    exon_no: u32,
) -> Option<ExonicAnnotation> {
    let mrna   = mrna_db.get(&tx.name)?;
    let tx_id  = tx.name.split('#').next().unwrap_or(&tx.name);
    let mito   = tx.chrom == "M" || tx.chrom == "MT";
    if !cds_is_valid(tx, mrna) {
        return Some(ExonicAnnotation {
            func:   FuncClass::UnknownExonic,
            detail: format!("{tx_id}:?:?"),
        });
    }

    // Map both genomic endpoints to mRNA positions.
    let (mrna_s, cds_mrna_start) = calc_positions(variant.start, tx)?;
    let (mrna_e, _)              = calc_positions(variant.end,   tx)?;
    if mrna_s < cds_mrna_start || mrna_e < cds_mrna_start { return None; }

    // Convert to CDS positions (1-based) and sort — on minus strand the
    // mRNA positions of start/end are swapped relative to genomic order.
    let raw_s   = mrna_s - cds_mrna_start + 1;
    let raw_e   = mrna_e - cds_mrna_start + 1;
    let cds_lo  = raw_s.min(raw_e);
    let cds_hi  = raw_s.max(raw_e);

    // Alt sequence on the coding (5'→3') strand.
    let alt_coding: String = if tx.strand == Strand::Minus {
        variant.alt_al.as_bytes().iter().rev()
            .map(|&b| complement(b) as char).collect()
    } else {
        variant.alt_al.clone()
    };

    let ref_len = (cds_hi - cds_lo + 1) as i32;
    let alt_len = alt_coding.len() as i32;
    let net     = alt_len - ref_len;

    let func = if net % 3 == 0 {
        FuncClass::NonframeshiftBlockSubstitution
    } else {
        FuncClass::FrameshiftBlockSubstitution
    };

    let cdna = if cds_lo == cds_hi {
        format!("c.{}delins{}", cds_lo, alt_coding)
    } else {
        format!("c.{}_{}delins{}", cds_lo, cds_hi, alt_coding)
    };

    let aa_pos     = (cds_lo - 1) / 3 + 1;
    let codon_base = (cds_mrna_start as usize - 1) + ((cds_lo as usize - 1) / 3) * 3;
    let wt_aa      = if codon_base + 2 < mrna.len() {
        let c = [mrna[codon_base], mrna[codon_base+1], mrna[codon_base+2]];
        aa3(translate(&c, mito))
    } else { "?" };
    let prot = if func == FuncClass::FrameshiftBlockSubstitution {
        let shift_pos = (cds_mrna_start as usize - 1) + (cds_lo as usize - 1);
        let (alt_aa, stop_d) = stop_distance(mrna, cds_mrna_start as usize - 1,
                                             shift_pos, alt_coding.as_bytes(),
                                             ref_len as usize, mito);
        match stop_d {
            Some(d) => format!("p.{}{}{}fs*{}", wt_aa, aa_pos, aa3(alt_aa), d),
            None    => format!("p.{}{}{}fs*?", wt_aa, aa_pos, aa3(alt_aa)),
        }
    } else {
        format!("p.{}{}delins?", wt_aa, aa_pos)
    };

    Some(ExonicAnnotation {
        func,
        detail: format!("{tx_id}:{cdna}:{prot}"),
    })
}

// ── tests ─────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use varnova_core::types::{Strand, Transcript};

    #[test]
    fn test_intron_relative_cds_pos_picks_nearest_boundary() {
        // Two exons, plus strand: exon1 100-150 (cds1-51), exon2 200-250
        // (cds52-102). Intron spans genomic 151-199.
        let exons = vec![(100u32, 150u32), (200u32, 250u32)];
        let tx = make_tx(Strand::Plus, exons, 100, 250);

        // genomic 152 is 2bp into the intron from exon1's end (150) and
        // 48bp from exon2's start (200) — closer to upstream, so "+".
        assert_eq!(intron_relative_cds_pos(152, &tx), Some("51+2".to_string()));

        // genomic 195 is 45bp from exon1's end and 5bp from exon2's start
        // (200) — closer to downstream, so "-".
        assert_eq!(intron_relative_cds_pos(195, &tx), Some("52-5".to_string()));
    }

    #[test]
    fn test_intron_relative_cds_pos_minus_strand() {
        // Minus strand: transcript direction runs genomically right-to-left,
        // so exon2 (200-250, lower genomic coords) is downstream of exon1
        // (300-350) in transcript order. cds_start/cds_end on a minus-strand
        // transcript are still genomic-min/genomic-max per this codebase's
        // convention (see calc_positions' Strand::Minus branch).
        let exons = vec![(200u32, 250u32), (300u32, 350u32)];
        let tx = make_tx(Strand::Minus, exons, 200, 350);

        // genomic 295 is 5bp (in transcript direction) from exon1's end
        // (300, the upstream/5' boundary for a minus-strand transcript) —
        // closer to upstream, so "+".
        assert_eq!(intron_relative_cds_pos(295, &tx), Some("51+5".to_string()));
    }

    #[test]
    fn test_intron_relative_range_for_deletion() {
        let exons = vec![(100u32, 150u32), (200u32, 250u32)];
        let tx = make_tx(Strand::Plus, exons, 100, 250);

        // delete genomic 152-154 (3bp), both close to the upstream boundary.
        let result = intron_relative_range(152, 154, &tx);
        assert_eq!(result, Some(("51+2".to_string(), "51+4".to_string())));
    }

    #[test]
    fn test_intron_relative_pair_ordered_for_insertion() {
        let exons = vec![(100u32, 150u32), (200u32, 250u32)];
        let tx = make_tx(Strand::Plus, exons, 100, 250);

        // insertion anchored at genomic 152, next base at 153 — both '+'
        // side, ordered (anchor, next) regardless of numeric offset.
        let result = intron_relative_pair_ordered(152, 153, &tx);
        assert_eq!(result, Some(("51+2".to_string(), "51+3".to_string())));
    }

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
            sv_type: None, sv_end: None, sv_len: None,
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
            sv_type: None, sv_end: None, sv_len: None,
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
            sv_type: None, sv_end: None, sv_len: None,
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
            sv_type: None, sv_end: None, sv_len: None,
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
            sv_type: None, sv_end: None, sv_len: None,
        };
        let result = classify_coding_indel(&del, &tx, &db, 1).unwrap();
        // HGVS ranges must be ascending (lower cds position first). The
        // deletion lands in a homopolymer T-run (cds 4-57) that — by raw
        // base identity alone — extends one further base into the stop
        // codon's leading T (cds 58), so the single-base-rotation 3'-rule
        // correctly right-shifts the originally-anchored c.51_53 all the
        // way to c.56_58, the true rightmost equivalent position (not a
        // bug — this is what bcftools norm/vt normalize/real HGVS tools
        // also do: shift by raw sequence identity, not codon awareness).
        assert!(result.detail.contains("c.56_58del"), "detail was: {}", result.detail);
    }

    #[test]
    fn test_plain_insertion_flanking_positions_are_anchor_and_next() {
        use rustc_hash::FxHashMap;
        use varnova_io::mrna::MrnaDb;

        // Valid ORF: ATG + AAA (Lys) + TAA, 9 bases, cds1-9.
        let exons = vec![(100u32, 108u32)];
        let tx = make_tx(Strand::Plus, exons, 100, 108);

        let mut mrna = b"ATG".to_vec();
        mrna.extend_from_slice(b"AAA");
        mrna.extend_from_slice(b"TAA");
        let mut map = FxHashMap::default();
        map.insert("NM_TEST".to_string(), mrna);
        let db = MrnaDb::from_map(map);

        // insert "G" right after cds4 (genomic 103) — 'G' doesn't match
        // either neighboring base, so no dup/rotation applies; this isolates
        // the plain-insertion flanking-position formula on its own.
        let ins = Variant {
            chrom: "1".to_string(), start: 103, end: 103,
            ref_al: "-".to_string(), alt_al: "G".to_string(),
            info: None, tumor_vaf: None, vcf_original: None,
            sv_type: None, sv_end: None, sv_len: None,
        };
        let result = classify_coding_indel(&ins, &tx, &db, 1).unwrap();
        // The anchor (last base before the gap) is cds4, so the flanking
        // pair must be (4,5) — confirmed systematic off-by-one on this
        // formula via real ClinVar data: 506 cases where VarNova and
        // ClinVar reported identical inserted content but VarNova's
        // position was exactly 1 lower than ClinVar's, vs only 6 cases
        // with any other offset.
        assert!(result.detail.contains("c.4_5insG"), "detail was: {}", result.detail);
    }

    #[test]
    fn test_insertion_3prime_rule_shifts_into_homopolymer_and_detects_dup() {
        use rustc_hash::FxHashMap;
        use varnova_io::mrna::MrnaDb;

        // exon/CDS 100-111 (12 bases): ATG + 6xC + TAA (valid ORF).
        // cds4-9 are the six C's.
        let exons = vec![(100u32, 111u32)];
        let tx = make_tx(Strand::Plus, exons, 100, 111);

        let mut mrna = b"ATG".to_vec();
        mrna.extend(std::iter::repeat(b'C').take(6));
        mrna.extend_from_slice(b"TAA");
        let mut map = FxHashMap::default();
        map.insert("NM_TEST".to_string(), mrna);
        let db = MrnaDb::from_map(map);

        // insert "C" right after the FIRST C (genomic 103 -> cds4) — VCF
        // anchors this at the leftmost position in the repeat, but HGVS
        // requires the rightmost equivalent: the last C (cds9), expressed
        // as a duplication, not an insertion at the original anchor point.
        let ins = Variant {
            chrom: "1".to_string(), start: 103, end: 103,
            ref_al: "-".to_string(), alt_al: "C".to_string(),
            info: None, tumor_vaf: None, vcf_original: None,
            sv_type: None, sv_end: None, sv_len: None,
        };
        let result = classify_coding_indel(&ins, &tx, &db, 1).unwrap();
        assert!(result.detail.contains("c.9dupC"), "detail was: {}", result.detail);
        assert!(!result.detail.contains("ins"), "detail was: {}", result.detail);
    }

    #[test]
    fn test_deletion_3prime_rule_shifts_into_homopolymer() {
        use rustc_hash::FxHashMap;
        use varnova_io::mrna::MrnaDb;

        // Same layout as above: ATG + 6xC (cds4-9) + TAA.
        let exons = vec![(100u32, 111u32)];
        let tx = make_tx(Strand::Plus, exons, 100, 111);

        let mut mrna = b"ATG".to_vec();
        mrna.extend(std::iter::repeat(b'C').take(6));
        mrna.extend_from_slice(b"TAA");
        let mut map = FxHashMap::default();
        map.insert("NM_TEST".to_string(), mrna);
        let db = MrnaDb::from_map(map);

        // delete the FIRST two C's (genomic 103-104 -> cds4-5) — VCF anchors
        // this at the leftmost window, but HGVS requires the rightmost
        // equivalent 2-base window still entirely within the repeat: cds8-9.
        let del = Variant {
            chrom: "1".to_string(), start: 103, end: 104,
            ref_al: "CC".to_string(), alt_al: "-".to_string(),
            info: None, tumor_vaf: None, vcf_original: None,
            sv_type: None, sv_end: None, sv_len: None,
        };
        let result = classify_coding_indel(&del, &tx, &db, 1).unwrap();
        assert!(result.detail.contains("c.8_9del"), "detail was: {}", result.detail);
    }

    #[test]
    fn test_synonymous_snv_uses_equals_notation() {
        use rustc_hash::FxHashMap;
        use varnova_io::mrna::MrnaDb;

        // Valid ORF: ATG (Met) + CTT (Leu, codon2) + TAA (stop). Leu has
        // 4-fold degeneracy at the 3rd codon position (CTT/CTC/CTA/CTG all
        // Leu), so T->C at cds6 is synonymous.
        let exons = vec![(100u32, 108u32)];
        let tx = make_tx(Strand::Plus, exons, 100, 108);

        let mut mrna = b"ATG".to_vec();
        mrna.extend_from_slice(b"CTT");
        mrna.extend_from_slice(b"TAA");
        let mut map = FxHashMap::default();
        map.insert("NM_TEST".to_string(), mrna);
        let db = MrnaDb::from_map(map);

        let variant = Variant {
            chrom: "1".to_string(), start: 105, end: 105,
            ref_al: "T".to_string(), alt_al: "C".to_string(),
            info: None, tumor_vaf: None, vcf_original: None,
            sv_type: None, sv_end: None, sv_len: None,
        };
        let result = classify_coding_snv(&variant, &tx, &db).unwrap();
        // ClinVar's own Name-field convention uses 'p.Leu2=' for a
        // synonymous change, not the literal 'p.Leu2Leu' repetition —
        // verified against real ClinVar gold-standard data.
        assert!(result.detail.contains("p.Leu2="), "detail was: {}", result.detail);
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
            sv_type: None, sv_end: None, sv_len: None,
        };
        let result = classify_coding_snv(&snv, &tx, &db);
        assert_eq!(result.unwrap().func, FuncClass::UnknownExonic);
    }
}
