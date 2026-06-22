use std::io::{BufRead, BufReader};
use std::fs::File;
use std::path::Path;

use anyhow::{Context, Result};
use log::warn;
use varnova_core::types::{Strand, Transcript};
use varnova_core::GenomeIndex;

/// Load a UCSC refGene / knownGene / ensGene text file into a GenomeIndex.
/// Converts 0-based UCSC coordinates to 1-based (ANNOVAR convention).
pub fn load_refgene(path: &Path) -> Result<GenomeIndex> {
    let file = File::open(path)
        .with_context(|| format!("cannot open gene DB: {}", path.display()))?;
    let reader = BufReader::new(file);

    let mut transcripts: Vec<Transcript> = Vec::with_capacity(100_000);
    let mut skipped = 0usize;

    for (lineno, line) in reader.lines().enumerate() {
        let line = line?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }

        let fields: Vec<&str> = line.split('\t').collect();

        // refGene/ensGene: 16 fields (first field is bin, index from 1)
        // knownGene:        12 fields (no bin column, index from 0)
        let (name, chrom, strand_s, tx_start_s, tx_end_s,
             cds_start_s, cds_end_s, exon_count_s, exon_starts_s, exon_ends_s, name2) =
            if fields.len() >= 16 {
                // refGene / ensGene layout (with bin column)
                (&fields[1], &fields[2], &fields[3], &fields[4], &fields[5],
                 &fields[6], &fields[7], &fields[8], &fields[9], &fields[10],
                 *fields.get(12).unwrap_or(&fields[1]))
            } else if fields.len() >= 11 {
                // knownGene layout (no bin column)
                (&fields[0], &fields[1], &fields[2], &fields[3], &fields[4],
                 &fields[5], &fields[6], &fields[7], &fields[8], &fields[9],
                 *fields.get(0).unwrap_or(&fields[0]))
            } else {
                warn!("line {lineno}: too few fields ({}), skipping", fields.len());
                skipped += 1;
                continue;
            };

        let chrom_clean = varnova_core::types::normalize_chrom(chrom);

        // Skip non-primary-assembly contigs (alt haplotypes, fix patches,
        // random/unplaced scaffolds — e.g. chr11_KI270903v1_alt). These
        // contigs often duplicate a RefSeq transcript ID that also exists on
        // the primary chromosome (e.g. NM_001170820 appears on both chr11
        // and chr11_KI270903v1_alt); since MrnaDb keys sequences by bare
        // transcript name only (not locus), loading both would let whichever
        // one is read last silently overwrite the other in the mRNA lookup,
        // corrupting codon-aware classification for the primary-chromosome
        // copy regardless of which locus is actually being annotated.
        let is_primary = matches!(chrom_clean.as_str(), "X" | "Y" | "M")
            || chrom_clean.parse::<u32>().map_or(false, |n| (1..=22).contains(&n));
        if !is_primary {
            continue;
        }

        let strand = match Strand::try_from(*strand_s) {
            Ok(s) => s,
            Err(_) => {
                warn!("line {lineno}: invalid strand '{strand_s}', skipping");
                skipped += 1;
                continue;
            }
        };

        let parse_u32 = |s: &str, field: &str| -> Result<u32> {
            s.parse::<u32>()
                .with_context(|| format!("line {lineno}: bad {field} '{s}'"))
        };

        let tx_start_0  = parse_u32(tx_start_s, "txStart")?;
        let tx_end      = parse_u32(tx_end_s, "txEnd")?;
        let cds_start_0 = parse_u32(cds_start_s, "cdsStart")?;
        let cds_end     = parse_u32(cds_end_s, "cdsEnd")?;
        let exon_count  = parse_u32(exon_count_s, "exonCount")? as usize;

        // convert 0-based half-open → 1-based inclusive (ANNOVAR convention)
        let tx_start  = tx_start_0 + 1;
        let cds_start = cds_start_0 + 1;

        let exon_starts_raw: Vec<u32> = exon_starts_s
            .split(',')
            .filter(|s| !s.is_empty())
            .map(|s| s.parse::<u32>().map(|v| v + 1)) // +1: 0→1 based
            .collect::<std::result::Result<_, _>>()
            .with_context(|| format!("line {lineno}: bad exonStarts"))?;

        let exon_ends_raw: Vec<u32> = exon_ends_s
            .split(',')
            .filter(|s| !s.is_empty())
            .map(|s| s.parse::<u32>())
            .collect::<std::result::Result<_, _>>()
            .with_context(|| format!("line {lineno}: bad exonEnds"))?;

        if exon_starts_raw.len() != exon_count || exon_ends_raw.len() != exon_count {
            warn!("line {lineno}: exon count mismatch, skipping");
            skipped += 1;
            continue;
        }

        let exons: Vec<(u32, u32)> = exon_starts_raw
            .into_iter()
            .zip(exon_ends_raw)
            .collect();

        // calculate mRNA and CDS length
        let mrna_len: u32 = exons.iter().map(|(s, e)| e - s + 1).sum();
        let cds_len = calc_cds_len(&exons, cds_start, cds_end);

        // unique transcript key (matches ANNOVAR multimap fix: name#chr#txstart)
        let unique_name = format!("{name}#{chrom_clean}#{tx_start_0}");

        transcripts.push(Transcript {
            name:      unique_name,
            gene:      name2.to_string(),
            chrom:     chrom_clean,
            strand,
            tx_start,
            tx_end,
            cds_start,
            cds_end,
            exons,
            cds_len,
            mrna_len,
        });
    }

    if skipped > 0 {
        warn!("skipped {skipped} malformed lines in gene DB");
    }

    log::info!("loaded {} transcripts", transcripts.len());
    Ok(GenomeIndex::build(transcripts))
}

fn calc_cds_len(exons: &[(u32, u32)], cds_start: u32, cds_end: u32) -> u32 {
    let mut len = 0u32;
    let mut in_cds = false;

    for &(es, ee) in exons {
        if !in_cds {
            if cds_start >= es && cds_start <= ee {
                in_cds = true;
                let actual_end = cds_end.min(ee);
                len += actual_end - cds_start + 1;
                if cds_end <= ee {
                    break;
                }
            }
        } else {
            if cds_end <= ee {
                len += cds_end - es + 1;
                break;
            } else {
                len += ee - es + 1;
            }
        }
    }
    len
}
