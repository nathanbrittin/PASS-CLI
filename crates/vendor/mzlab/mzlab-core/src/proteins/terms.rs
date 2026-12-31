//! What mzIdentML and mzTab both say: the terms of the vocabulary, the ids of the spectra, the modifications of a match.

use super::label::{Kind, Label};
use super::study::{Run, Seen};
use super::Results;
use crate::pepsearch::{Enzyme, Hit, ModRule, SiteChance};
use crate::peptide::{Known, Site};

/// (accession, name) of the PSI-MS vocabulary.
pub(super) type Term = (&'static str, &'static str);

pub(super) const LABEL_FREE: Term = ("MS:1001834", "LC-MS label-free quantitation analysis");
pub(super) const NO_LABEL: Term = ("MS:1002038", "label free sample");
pub(super) const AREA: Term = ("MS:1001844", "MS1 feature area");
pub(super) const SPECTRUM_Q: Term = ("MS:1002354", "PSM-level q-value");
pub(super) const PEPTIDE_Q: Term = ("MS:1001868", "distinct peptide-level q-value");
pub(super) const PROTEIN_Q: Term = ("MS:1002373", "protein group-level q-value");
pub(super) const CHANCE: Term = ("MS:1001876", "modification probability");
pub(super) const SHA: Term = ("MS:1003151", "SHA-256");
pub(super) const FASTA: Term = ("MS:1001348", "FASTA format");

/// The start of the spectrum ids of each maker, and the name of their format.
const IDS: [(&str, Term); 6] = [
    ("controllerType=", ("MS:1000768", "Thermo nativeID format")),
    ("function=", ("MS:1000769", "Waters nativeID format")),
    ("sample=", ("MS:1000770", "WIFF nativeID format")),
    (
        "scanId=",
        ("MS:1001508", "Agilent MassHunter nativeID format"),
    ),
    ("frame=", ("MS:1002818", "Bruker TDF nativeID format")),
    ("scan=", ("MS:1000776", "scan number only nativeID format")),
];
/// Any other file: the place of the spectrum, from 0.
const PLACE: Term = ("MS:1000774", "multiple peak list nativeID format");

/// The formats the vocabulary has a term for, by the end of the name.
const FILES: [(&str, Term); 7] = [
    (".mzml", ("MS:1000584", "mzML format")),
    (".mzml.gz", ("MS:1000584", "mzML format")),
    (".mzxml", ("MS:1000566", "ISB mzXML format")),
    (".mgf", ("MS:1001062", "Mascot MGF format")),
    (".wiff", ("MS:1000562", "ABI WIFF format")),
    (".raw", ("MS:1000563", "Thermo RAW format")),
    (".baf", ("MS:1000815", "Bruker BAF format")),
];

/// A run of another format, or whose name has no ending.
const ANY_FILE: Term = ("MS:1000560", "mass spectrometer file format");

/// The format of the ids of a run. All its spectra must have it, or their places are given.
pub(super) fn id_format(spectra: &[Seen]) -> Term {
    let same = |start: &str| spectra.iter().all(|s| s.native.starts_with(start));
    let known = IDS
        .iter()
        .find(|(start, _)| !spectra.is_empty() && same(start));
    known.map_or(PLACE, |k| k.1)
}

impl Run {
    pub(super) fn spectrum_id(&self, s: &Seen) -> String {
        match self.ids == PLACE {
            true => format!("index={}", s.index),
            false => s.native.clone(),
        }
    }

    pub(super) fn file_format(&self) -> Term {
        let name = self.name.to_ascii_lowercase();
        let known = FILES.iter().find(|(end, _)| name.ends_with(end));
        // a Waters run is a `.raw` too
        match known.map_or(ANY_FILE, |k| k.1) {
            ("MS:1000563", _) if self.ids != IDS[0].1 => ("MS:1000526", "Waters raw format"),
            found => found,
        }
    }
}

pub(super) fn enzyme(e: Enzyme) -> Term {
    match e {
        Enzyme::Trypsin => ("MS:1001251", "Trypsin"),
        Enzyme::TrypsinP => ("MS:1001313", "Trypsin/P"),
        Enzyme::LysC => ("MS:1001309", "Lys-C"),
        Enzyme::ArgC => ("MS:1001303", "Arg-C"),
        Enzyme::GluC => ("MS:1001917", "glutamyl endopeptidase"),
        Enzyme::AspN => ("MS:1001304", "Asp-N"),
        Enzyme::Chymotrypsin => ("MS:1001306", "Chymotrypsin"),
    }
}

/// The Unimod entry of a rule; none for a modification written as a mass or a formula.
pub(super) fn unimod(r: &ModRule) -> Option<&'static Known> {
    r.modification.known
}

/// Place of a site, from 1: 0 is the start of the chain, one more than the last residue its end.
pub(super) use crate::pepsearch::route::place;

/// A file name as the path of a `file:///` location.
pub(super) fn location(name: &str) -> String {
    let mut out = String::from("file:///");
    for b in name.bytes() {
        match b {
            b'A'..=b'Z' | b'a'..=b'z' | b'0'..=b'9' | b'-' | b'_' | b'.' | b'~' => {
                out.push(b as char);
            }
            _ => out.push_str(&format!("%{b:02X}")),
        }
    }
    out
}

/// An accepted match with everything a file says of it.
pub(super) struct Match<'a> {
    pub hit: &'a Hit,
    pub run: usize,
    pub seen: &'a Seen,
    pub q: f64,
    /// Its place in `Results::peptides`.
    pub peptide: usize,
    /// ProForma: the same text is the same peptide.
    pub text: String,
}

impl Match<'_> {
    pub fn sites(&self) -> &[SiteChance] {
        &self.seen.sites
    }
}

impl Results {
    pub(super) fn all_matches(&self) -> Vec<Match<'_>> {
        let each = self.matches().into_iter();
        each.map(|(hit, (run, k), q, peptide)| Match {
            hit,
            run,
            seen: &self.study.runs[run].spectra[k],
            q,
            peptide,
            text: self.study.db.text(hit),
        })
        .collect()
    }

    /// The residue before and after a peptide in a protein, `-` at the ends of the chain.
    pub(super) fn beside(&self, protein: u32, start: usize, length: usize) -> [char; 2] {
        let s = &self.study.db.all_proteins()[protein as usize].sequence;
        let at = |i: Option<usize>| {
            let one = i.and_then(|i| s.get(i)).filter(|b| **b != b'*');
            one.map_or('-', |b| char::from(*b))
        };
        [at(start.checked_sub(1)), at(Some(start + length))]
    }

    /// Every modification of a match with its site, the fixed ones too.
    pub(super) fn modifications(&self, h: &Hit) -> Vec<(Site, &ModRule, bool)> {
        self.study.db.modifications(h)
    }
}

/// The reagents with a term of their own; the newer ones carry their name as the value of the family.
const REAGENTS: [Term; 22] = [
    ("MS:1002616", "TMT reagent 126"),
    ("MS:1002617", "TMT reagent 127"),
    ("MS:1002618", "TMT reagent 128"),
    ("MS:1002619", "TMT reagent 129"),
    ("MS:1002620", "TMT reagent 130"),
    ("MS:1002621", "TMT reagent 131"),
    ("MS:1002623", "iTRAQ reagent 113"),
    ("MS:1002624", "iTRAQ reagent 114"),
    ("MS:1002625", "iTRAQ reagent 115"),
    ("MS:1002626", "iTRAQ reagent 116"),
    ("MS:1002627", "iTRAQ reagent 117"),
    ("MS:1002628", "iTRAQ reagent 118"),
    ("MS:1002629", "iTRAQ reagent 119"),
    ("MS:1002630", "iTRAQ reagent 121"),
    ("MS:1002763", "TMT reagent 127N"),
    ("MS:1002764", "TMT reagent 127C"),
    ("MS:1002765", "TMT reagent 128N"),
    ("MS:1002766", "TMT reagent 128C"),
    ("MS:1002767", "TMT reagent 129N"),
    ("MS:1002768", "TMT reagent 129C"),
    ("MS:1002769", "TMT reagent 130N"),
    ("MS:1002770", "TMT reagent 130C"),
];

impl Label {
    /// The method and what the amounts are.
    pub(super) fn terms(&self) -> (Term, Term) {
        let method = match &self.kind {
            Kind::Silac(_) => return (("MS:1001835", "SILAC quantitation analysis"), AREA),
            _ if self.is_tmt() => ("MS:1002010", "TMT quantitation analysis"),
            _ => ("MS:1001837", "iTRAQ quantitation analysis"),
        };
        (method, ("MS:1001847", "reporter ion intensity"))
    }

    pub(super) fn reagent(&self, channel: usize) -> (Term, &str) {
        let names = self.channels();
        let name = names[channel];
        if let Kind::Silac(_) = self.kind {
            let term = match channel {
                0 => ("MS:1002614", "SILAC light reagent"),
                1 if names.len() > 2 => ("MS:1002613", "SILAC medium reagent"),
                _ => ("MS:1002612", "SILAC heavy reagent"),
            };
            return (term, name);
        }
        let (family, all) = match self.is_tmt() {
            true => ("TMT reagent", ("MS:1002615", "TMT reagent")),
            false => ("iTRAQ reagent", ("MS:1002622", "iTRAQ reagent")),
        };
        let own = |t: &&Term| t.1.strip_prefix(family).is_some_and(|n| n.trim() == name);
        match REAGENTS.iter().find(own) {
            Some(t) => (*t, ""),
            None => (all, name),
        }
    }
}
