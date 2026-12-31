//! Where an enzyme cuts a protein, and the peptides that come out.

use std::ops::Range;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Enzyme {
    /// After K and R, not before P.
    Trypsin,
    /// After K and R, before P too.
    TrypsinP,
    /// After K.
    LysC,
    /// After R, not before P.
    ArgC,
    /// After D and E.
    GluC,
    /// Before D.
    AspN,
    /// After F, W, Y and L, not before P.
    Chymotrypsin,
}

impl Enzyme {
    pub const ALL: [Enzyme; 7] = [
        Enzyme::Trypsin,
        Enzyme::TrypsinP,
        Enzyme::LysC,
        Enzyme::ArgC,
        Enzyme::GluC,
        Enzyme::AspN,
        Enzyme::Chymotrypsin,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Enzyme::Trypsin => "trypsin",
            Enzyme::TrypsinP => "trypsin/p",
            Enzyme::LysC => "lys-c",
            Enzyme::ArgC => "arg-c",
            Enzyme::GluC => "glu-c",
            Enzyme::AspN => "asp-n",
            Enzyme::Chymotrypsin => "chymotrypsin",
        }
    }

    pub fn named(name: &str) -> Option<Enzyme> {
        Enzyme::ALL
            .into_iter()
            .find(|e| e.name().eq_ignore_ascii_case(name))
    }

    fn cuts(self, before: u8, after: u8) -> bool {
        match self {
            Enzyme::Trypsin => matches!(before, b'K' | b'R') && after != b'P',
            Enzyme::TrypsinP => matches!(before, b'K' | b'R'),
            Enzyme::LysC => before == b'K',
            Enzyme::ArgC => before == b'R' && after != b'P',
            Enzyme::GluC => matches!(before, b'D' | b'E'),
            Enzyme::AspN => after == b'D',
            Enzyme::Chymotrypsin => matches!(before, b'F' | b'W' | b'Y' | b'L') && after != b'P',
        }
    }

    /// Whether the residue that made the cut is the first one of the peptide.
    pub(super) fn cuts_before(self) -> bool {
        self == Enzyme::AspN
    }
}

/// The peptides of one protein with up to `missed` cuts not made, as positions. The first methionine may be gone: the cell often removes it.
pub(super) fn digest(
    sequence: &[u8],
    enzyme: Enzyme,
    missed: usize,
    length: (usize, usize),
) -> Vec<Range<usize>> {
    let mut out = vec![];
    let mut start = 0;
    for part in sequence.split(|b| *b == b'*') {
        let end = start + part.len();
        let mut ends: Vec<usize> = (start + 1..end)
            .filter(|i| enzyme.cuts(sequence[i - 1], sequence[*i]))
            .collect();
        ends.push(end);
        let mut from = start;
        for i in 0..ends.len() {
            let clipped = (from == 0 && part.first() == Some(&b'M')).then_some(1);
            for to in ends[i..].iter().take(missed + 1) {
                for a in std::iter::once(from).chain(clipped) {
                    if (length.0..=length.1).contains(&to.saturating_sub(a)) {
                        out.push(a..*to);
                    }
                }
            }
            from = ends[i];
        }
        start = end + 1;
    }
    out
}

/// Whether a peptide that starts here has the free end of the protein.
pub(super) fn at_start(sequence: &[u8], start: usize) -> bool {
    start == 0 || (start == 1 && sequence.first() == Some(&b'M'))
}
