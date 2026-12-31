//! The FASTA text: one header line with `>`, then the residues.

use crate::error::{Error, Result};

/// Accessions that start like this are decoys someone added: the search makes its own, and two kinds together would count errors twice.
const DECOYS: [&str; 7] = [
    "DECOY", "REV_", "XXX_", "##REV", "###REV", "REVERSED", "RANDOM_",
];

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Protein {
    /// The first word of the header.
    pub accession: String,
    pub description: String,
    /// Capitals. `*` is where the translation stops: no peptide crosses it.
    pub sequence: Vec<u8>,
}

/// The proteins of a file, and what was left out.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Fasta {
    pub proteins: Vec<Protein>,
    /// Entries left out because their accession is one of a decoy.
    pub decoys: usize,
    /// Accessions of the entries left out because they have no residue or a character that is not one.
    pub damaged: Vec<String>,
}

impl Fasta {
    pub fn read(bytes: &[u8]) -> Result<Fasta> {
        let text = String::from_utf8_lossy(bytes);
        let mut out = Fasta::default();
        let mut open: Option<(Protein, bool)> = None;
        for line in text.trim_start_matches('\u{feff}').lines() {
            let line = line.trim();
            if let Some(header) = line.strip_prefix('>') {
                out.close(open.take());
                let header = header.trim_start();
                let (name, rest) = header
                    .split_once(char::is_whitespace)
                    .unwrap_or((header, ""));
                let protein = Protein {
                    accession: name.to_string(),
                    description: rest.trim().to_string(),
                    sequence: vec![],
                };
                open = Some((protein, true));
            } else if line.starts_with(';') || line.is_empty() {
                continue; // a comment of the first FASTA files
            } else {
                let (protein, good) = open
                    .as_mut()
                    .ok_or_else(|| Error::new("err.pepsearch.fasta"))?;
                for b in line.bytes().filter(|b| !b.is_ascii_whitespace()) {
                    *good &= b.is_ascii_alphabetic() || b == b'*';
                    protein.sequence.push(b.to_ascii_uppercase());
                }
            }
        }
        out.close(open);
        if out.proteins.is_empty() {
            return Err(Error::new("err.pepsearch.fasta"));
        }
        Ok(out)
    }

    fn close(&mut self, open: Option<(Protein, bool)>) {
        let Some((protein, good)) = open else {
            return;
        };
        let name = protein.accession.to_ascii_uppercase();
        if DECOYS.iter().any(|d| name.starts_with(d)) {
            self.decoys += 1;
        } else if !good || protein.sequence.iter().all(|b| *b == b'*') {
            self.damaged.push(protein.accession);
        } else {
            self.proteins.push(protein);
        }
    }
}
