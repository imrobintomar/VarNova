/// Translate a DNA codon triplet to a single-letter amino acid.
/// Set `mito = true` for mitochondrial genetic code.
pub fn translate(codon: &[u8; 3], mito: bool) -> u8 {
    let c = [
        codon[0].to_ascii_uppercase(),
        codon[1].to_ascii_uppercase(),
        codon[2].to_ascii_uppercase(),
    ];
    if mito {
        translate_mito(&c)
    } else {
        translate_standard(&c)
    }
}

/// Translate a full DNA sequence (must be multiple of 3) to amino acids.
/// Returns b'?' for any unrecognized codon.
pub fn translate_seq(dna: &[u8], mito: bool) -> Vec<u8> {
    dna.chunks(3)
        .filter(|chunk| chunk.len() == 3)
        .map(|chunk| {
            let triplet = [chunk[0], chunk[1], chunk[2]];
            translate(&triplet, mito)
        })
        .collect()
}

/// Reverse complement of a DNA byte slice
pub fn rev_comp(dna: &[u8]) -> Vec<u8> {
    dna.iter()
        .rev()
        .map(|&b| complement(b))
        .collect()
}

pub fn complement(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'T' => b'A',
        b'G' => b'C',
        b'C' => b'G',
        b'N' => b'N',
        other => other,
    }
}

fn translate_standard(c: &[u8; 3]) -> u8 {
    match c {
        // Phe
        [b'T', b'T', b'T'] | [b'T', b'T', b'C'] => b'F',
        // Leu
        [b'T', b'T', b'A'] | [b'T', b'T', b'G']
        | [b'C', b'T', b'T'] | [b'C', b'T', b'C']
        | [b'C', b'T', b'A'] | [b'C', b'T', b'G'] => b'L',
        // Ile
        [b'A', b'T', b'T'] | [b'A', b'T', b'C'] | [b'A', b'T', b'A'] => b'I',
        // Met
        [b'A', b'T', b'G'] => b'M',
        // Val
        [b'G', b'T', b'T'] | [b'G', b'T', b'C']
        | [b'G', b'T', b'A'] | [b'G', b'T', b'G'] => b'V',
        // Ser
        [b'T', b'C', b'T'] | [b'T', b'C', b'C']
        | [b'T', b'C', b'A'] | [b'T', b'C', b'G']
        | [b'A', b'G', b'T'] | [b'A', b'G', b'C'] => b'S',
        // Pro
        [b'C', b'C', b'T'] | [b'C', b'C', b'C']
        | [b'C', b'C', b'A'] | [b'C', b'C', b'G'] => b'P',
        // Thr
        [b'A', b'C', b'T'] | [b'A', b'C', b'C']
        | [b'A', b'C', b'A'] | [b'A', b'C', b'G'] => b'T',
        // Ala
        [b'G', b'C', b'T'] | [b'G', b'C', b'C']
        | [b'G', b'C', b'A'] | [b'G', b'C', b'G'] => b'A',
        // Tyr
        [b'T', b'A', b'T'] | [b'T', b'A', b'C'] => b'Y',
        // Stop
        [b'T', b'A', b'A'] | [b'T', b'A', b'G'] | [b'T', b'G', b'A'] => b'*',
        // His
        [b'C', b'A', b'T'] | [b'C', b'A', b'C'] => b'H',
        // Gln
        [b'C', b'A', b'A'] | [b'C', b'A', b'G'] => b'Q',
        // Asn
        [b'A', b'A', b'T'] | [b'A', b'A', b'C'] => b'N',
        // Lys
        [b'A', b'A', b'A'] | [b'A', b'A', b'G'] => b'K',
        // Asp
        [b'G', b'A', b'T'] | [b'G', b'A', b'C'] => b'D',
        // Glu
        [b'G', b'A', b'A'] | [b'G', b'A', b'G'] => b'E',
        // Cys
        [b'T', b'G', b'T'] | [b'T', b'G', b'C'] => b'C',
        // Trp
        [b'T', b'G', b'G'] => b'W',
        // Arg
        [b'C', b'G', b'T'] | [b'C', b'G', b'C']
        | [b'C', b'G', b'A'] | [b'C', b'G', b'G']
        | [b'A', b'G', b'A'] | [b'A', b'G', b'G'] => b'R',
        // Gly
        [b'G', b'G', b'T'] | [b'G', b'G', b'C']
        | [b'G', b'G', b'A'] | [b'G', b'G', b'G'] => b'G',
        _ => b'?',
    }
}

fn translate_mito(c: &[u8; 3]) -> u8 {
    match c {
        // TGA = Trp in mito (not Stop)
        [b'T', b'G', b'A'] => b'W',
        // ATA = Met in mito (not Ile)
        [b'A', b'T', b'A'] => b'M',
        // AGA/AGG = Stop in mito (not Arg)
        [b'A', b'G', b'A'] | [b'A', b'G', b'G'] => b'*',
        other => translate_standard(other),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_standard_codons() {
        assert_eq!(translate(b"ATG", false), b'M');
        assert_eq!(translate(b"TAA", false), b'*');
        assert_eq!(translate(b"TGG", false), b'W');
        assert_eq!(translate(b"GGG", false), b'G');
    }

    #[test]
    fn test_mito_differences() {
        assert_eq!(translate(b"TGA", true),  b'W');  // mito: Trp
        assert_eq!(translate(b"TGA", false), b'*');  // std:  Stop
        assert_eq!(translate(b"ATA", true),  b'M');  // mito: Met
        assert_eq!(translate(b"ATA", false), b'I');  // std:  Ile
        assert_eq!(translate(b"AGA", true),  b'*');  // mito: Stop
        assert_eq!(translate(b"AGA", false), b'R');  // std:  Arg
    }

    #[test]
    fn test_rev_comp() {
        assert_eq!(rev_comp(b"ATGC"), b"GCAT");
        assert_eq!(rev_comp(b"AAAA"), b"TTTT");
    }
}
