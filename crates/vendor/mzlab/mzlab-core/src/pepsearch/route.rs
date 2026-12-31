//! `/api/pepsearch` and `mzlab-cli search peptides`: the peptides of a FASTA file in one run, as `peptide-search/1` or as a CSV. The site, the app and
//! the CLI answer with these bytes; the number of threads does not change them.

use std::borrow::Cow;
use std::collections::BTreeMap;
use std::io::Read;

use super::asked::{Asked, Shape};
use super::spectra::Run;
use super::table;
use super::MODEL;
use super::{
    confidence, Confidence, Database, Fasta, Hit, PeptideRow, SiteChance, Spectrum, Tolerance,
};
use crate::error::{Error, Result};
use crate::gunzip;
use crate::idxread::ReadAt;
use crate::json::{round, Out};
use crate::peptide::Site;
use crate::routes::{Query, Routes};

/// Spectra searched between two calls of `step`.
pub(crate) const BATCH: usize = 512;
/// Damaged entries named in the answer; all are counted.
const NAMED: usize = 20;

/// The proteins to look for.
pub struct Proteins<'a> {
    /// The name of the file, for the answer.
    pub name: &'a str,
    pub bytes: &'a [u8],
}

/// The text of a file that may be gzip: UniProt gives its files as `.fasta.gz`.
pub(crate) fn unpacked(bytes: &[u8]) -> Result<Cow<'_, [u8]>> {
    if !bytes.starts_with(&[0x1f, 0x8b]) {
        return Ok(Cow::Borrowed(bytes));
    }
    let most = gunzip::most(bytes.len() as u64);
    let mut text = vec![];
    let mut members = gunzip::Members::new(bytes).take(most);
    members
        .read_to_end(&mut text)
        .map_err(|e| Error::new("err.file.zlib").with("detail", e.to_string()))?;
    Ok(Cow::Owned(text))
}

impl Proteins<'_> {
    /// The proteins, and what the answer says of their file.
    pub(crate) fn facts(&self) -> Result<(Fasta, Facts)> {
        let fasta = Fasta::read(&unpacked(self.bytes)?)?;
        let facts = Facts {
            name: self.name.to_string(),
            sha256: crate::budget::sha256_hex(self.bytes),
            proteins: fasta.proteins.len(),
            decoys: fasta.decoys,
            damaged: fasta.damaged.clone(),
        };
        Ok((fasta, facts))
    }
}

/// How far a search is: spectra done, of how many. `false` stops it.
pub type Step<'a> = &'a mut dyn FnMut(usize, usize) -> bool;

struct Found {
    asked: Asked,
    db: Database,
    run: Run,
    hits: Vec<Hit>,
    rates: Confidence,
    fasta: Facts,
    /// SHA-256 of the file the run comes from, when its index has it.
    source: Option<String>,
}

/// What the answer says of the FASTA file.
pub(crate) struct Facts {
    pub name: String,
    pub sha256: String,
    pub proteins: usize,
    pub decoys: usize,
    pub damaged: Vec<String>,
}

pub(crate) fn count(n: usize) -> i64 {
    i64::try_from(n).unwrap_or(i64::MAX)
}

pub(crate) fn yes(b: bool) -> &'static str {
    if b {
        "true"
    } else {
        "false"
    }
}

pub(crate) fn list<T>(
    o: &mut Out,
    items: impl IntoIterator<Item = T>,
    mut one: impl FnMut(&mut Out, T),
) {
    o.raw("[");
    for (i, item) in items.into_iter().enumerate() {
        if i > 0 {
            o.raw(",");
        }
        one(o, item);
    }
    o.raw("]");
}

pub(super) fn stopped() -> Error {
    Error::new("err.load.cancelled")
}

/// `search` on each part of the spectra, with the index of its first one; `step` hears of each.
pub(super) fn search_parts(
    spectra: &[Spectrum],
    step: Step,
    mut search: impl FnMut(usize, &[Spectrum]) -> Result<()>,
) -> Result<()> {
    let all = spectra.len();
    for (k, part) in spectra.chunks(BATCH).enumerate() {
        if !step(k * BATCH, all) {
            return Err(stopped());
        }
        search(k * BATCH, part)?;
    }
    step(all, all);
    Ok(())
}

impl<R: ReadAt> Routes<R> {
    /// The search. `q`: `enzyme`, `missed`, `length` (`7-50`), `fixed` and `variable` (rules with `;` between them, or `none`), `maxvar`, `prec` and
    /// `frag` (`10ppm`, `0.5Da`), `isotopes`, `charges` (`2-4`), `series` (`b,y`), `depth`, `minions`, `q` (the highest error rate listed), `decoys`
    /// (1 = listed too), `format` (`json`, `csv`) and `table` of a CSV (`spectra`, `peptides`). `of=glycopeptides` is the search of `glyco`.
    pub fn peptide_search(
        &mut self,
        q: &Query,
        proteins: &Proteins,
        threads: usize,
        step: Step,
    ) -> Result<String> {
        match q.some("of") {
            None | Some("peptides") => {}
            #[cfg(feature = "ms2annot")]
            Some("glycopeptides") => return self.glycopeptide_search(q, proteins, threads, step),
            Some(odd) => return Err(super::table::bad("of", odd)),
        }
        if !self.idx.scans.iter().any(|s| s.level == 2) {
            return Err(Error::new("err.pepsearch.noMs2"));
        }
        let asked = Asked::of(q, self.sharpness())?;
        let run = self.ms2_run()?;
        if !step(0, run.spectra.len()) {
            return Err(stopped());
        }
        let (fasta, facts) = proteins.facts()?;
        let db = Database::new(fasta, &asked.settings)?;
        let mut hits: Vec<Hit> = vec![];
        search_parts(&run.spectra, step, |from, part| {
            hits.extend(db.search(part, threads)?.into_iter().map(|h| Hit {
                spectrum: h.spectrum + from,
                ..h
            }));
            Ok(())
        })?;
        let source = self.idx.source.get("sha256").and_then(|v| v.str());
        let found = Found {
            source: source.map(String::from),
            rates: confidence(&hits),
            asked,
            db,
            run,
            hits,
            fasta: facts,
        };
        Ok(match found.asked.shape {
            Shape::Json => found.json(self),
            Shape::Spectra => table::csv(&found.json(self), "spectra")?,
            Shape::Peptides => table::csv(&found.json(self), "peptides")?,
        })
    }
}

/// Place of a site, from 1: 0 is the start of the chain, one more than the last residue its end.
pub(crate) fn place(site: Site, residues: usize) -> usize {
    match site {
        Site::NTerm => 0,
        Site::Residue(i) => i + 1,
        Site::CTerm => residues + 1,
    }
}

/// The FASTA file, and what of it was left out.
pub(crate) fn fasta_json(o: &mut Out, f: &Facts, db: &Database) {
    let left = &db.left;
    o.raw("{\"name\":").str(&f.name);
    o.raw(",\"sha256\":").str(&f.sha256);
    o.raw(",\"proteins\":").int(count(f.proteins));
    o.raw(",\"peptides\":").int(count(db.len()));
    o.raw(",\"left\":{\"decoys\":").int(count(f.decoys));
    o.raw(",\"damaged\":").int(count(f.damaged.len()));
    o.raw(",\"damaged_names\":");
    list(o, f.damaged.iter().take(NAMED), |o, n| {
        o.str(n);
    });
    o.raw(",\"unknown_residue\":").int(count(left.unknown));
    o.raw(",\"no_decoy\":").int(count(left.no_decoy)).raw("}}");
}

/// The settings of a search.
pub(crate) fn settings_json(o: &mut Out, a: &Asked) {
    let s = &a.settings;
    o.raw("{\"enzyme\":").str(s.enzyme.name());
    o.raw(",\"missed\":").int(count(s.missed));
    o.raw(",\"length\":");
    list(o, [s.length.0, s.length.1], |o, n| {
        o.int(count(n));
    });
    for (name, rules) in [("fixed", &a.rules[0]), ("variable", &a.rules[1])] {
        o.raw(",\"").raw(name).raw("\":");
        list(o, rules, |o, t| {
            o.str(t);
        });
    }
    o.raw(",\"max_variable\":").int(count(s.max_variable));
    for (name, t, auto) in [
        ("precursor", s.precursor, a.chosen[0]),
        ("fragment", s.fragment, a.chosen[1]),
    ] {
        let (v, unit) = match t {
            Tolerance::Ppm(v) => (v, "ppm"),
            Tolerance::Da(v) => (v, "Da"),
        };
        o.raw(",\"").raw(name).raw("\":{\"tol\":").num(v);
        o.raw(",\"unit\":").str(unit);
        o.raw(",\"auto\":").raw(yes(auto)).raw("}");
    }
    o.raw(",\"isotopes\":").int(i64::from(s.isotopes));
    o.raw(",\"charges\":");
    list(o, [s.charges.0, s.charges.1], |o, z| {
        o.int(i64::from(z));
    });
    o.raw(",\"series\":");
    list(o, &s.series, |o, s| {
        o.str(s.name());
    });
    o.raw(",\"depth\":").int(count(s.depth));
    o.raw(",\"min_ions\":").int(count(s.min_ions));
    o.raw(",\"q\":").num(a.q).raw(",\"decoys\":");
    o.raw(yes(a.decoys));
    if let Some(m) = s.motif {
        o.raw(",\"motif\":").str(m.name());
    }
    o.raw("}");
}

/// `accepted`: how many matches are under the error rate, targets and decoys.
pub(super) fn counts_json(o: &mut Out, run: &Run, matched: usize, accepted: (usize, usize)) {
    o.raw("{\"ms2\":").int(count(run.ms2));
    o.raw(",\"searched\":").int(count(run.spectra.len()));
    o.raw(",\"centroided\":").int(count(run.centroided));
    o.raw(",\"left\":{");
    for (i, (why, n)) in run.left.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" });
        o.str(why).raw(":").int(count(*n));
    }
    o.raw("},\"matched\":").int(count(matched));
    o.raw(",\"accepted\":").int(count(accepted.0));
    o.raw(",\"accepted_decoys\":")
        .int(count(accepted.1))
        .raw("}");
}

impl Found {
    fn listed(&self, q: f64, decoy: bool) -> bool {
        q <= self.asked.q && (self.asked.decoys || !decoy)
    }

    /// The matches to list, each with its error rate.
    fn matches(&self) -> impl Iterator<Item = (&Hit, f64)> {
        let all = self.hits.iter().zip(self.rates.spectra.iter().copied());
        all.filter(|(h, q)| self.listed(*q, h.decoy))
    }

    fn peptides(&self) -> impl Iterator<Item = &PeptideRow> {
        let all = self.rates.peptides.iter();
        all.filter(|p| self.listed(p.q, p.decoy))
    }

    /// The error rate of each peptide, or decoy, that won over the other of its pair.
    fn peptide_rates(&self) -> BTreeMap<(usize, bool), f64> {
        let all = self.rates.peptides.iter();
        all.map(|p| ((p.peptide, p.decoy), p.q)).collect()
    }

    /// How many listed spectra each peptide has.
    fn spectra_of(&self) -> BTreeMap<(usize, bool), usize> {
        let mut n = BTreeMap::new();
        for (h, _) in self.matches() {
            *n.entry((h.peptide, h.decoy)).or_default() += 1;
        }
        n
    }

    /// The accessions of the proteins that hold a peptide, each once. A decoy is in none.
    fn accessions(&self, peptide: usize, decoy: bool) -> Vec<&str> {
        let mut out: Vec<&str> = vec![];
        if !decoy {
            for (p, _) in self.db.proteins(peptide) {
                if out.last() != Some(&p.accession.as_str()) {
                    out.push(&p.accession);
                }
            }
        }
        out
    }

    fn sites(&self, h: &Hit) -> Vec<SiteChance> {
        self.db.site_chances(&self.run.spectra[h.spectrum], h)
    }

    fn modification(&self, s: &SiteChance) -> String {
        let rule = &self.db.settings().variable[s.rule];
        rule.modification.tags.join("|")
    }

    fn json<R: ReadAt>(&self, r: &Routes<R>) -> String {
        let mut o = Out(String::from("{\"schema\":"));
        o.str("peptide-search/1").raw(",\"model\":").str(MODEL);
        o.raw(",\"mzlab\":").str(crate::cite::VERSION);
        o.raw(",\"file\":{\"sha256\":");
        match &self.source {
            Some(s) => o.str(s),
            None => o.raw("null"),
        };
        o.raw("},\"fasta\":");
        fasta_json(&mut o, &self.fasta, &self.db);
        o.raw(",\"settings\":");
        settings_json(&mut o, &self.asked);
        o.raw(",\"spectra\":");
        let accepted = |decoy: bool| {
            let all = self.hits.iter().zip(&self.rates.spectra);
            all.filter(|(h, q)| h.decoy == decoy && **q <= self.asked.q)
                .count()
        };
        let both = (accepted(false), accepted(true));
        counts_json(&mut o, &self.run, self.hits.len(), both);
        o.raw(",\"peptides\":");
        let spectra = self.spectra_of();
        list(&mut o, self.peptides(), |o, p| {
            self.peptide_json(o, r, p, &spectra);
        });
        o.raw(",\"matches\":");
        let rates = self.peptide_rates();
        list(&mut o, self.matches(), |o, (h, q)| {
            self.match_json(o, r, h, (q, rates.get(&(h.peptide, h.decoy)).copied()));
        });
        o.raw("}");
        o.0
    }

    fn peptide_json<R: ReadAt>(
        &self,
        o: &mut Out,
        r: &Routes<R>,
        p: &PeptideRow,
        spectra: &BTreeMap<(usize, bool), usize>,
    ) {
        let key = (p.peptide, p.decoy);
        o.raw("{\"sequence\":");
        o.str(&self.db.sequence(p.peptide, p.decoy));
        o.raw(",\"proteins\":");
        let held = self.db.proteins(p.peptide);
        list(o, held.iter().filter(|_| !p.decoy), |o, (one, start)| {
            o.raw("{\"accession\":").str(&one.accession);
            o.raw(",\"start\":").int(count(start + 1)).raw("}");
        });
        o.raw(",\"decoy\":").raw(yes(p.decoy));
        o.raw(",\"score\":").num(round(p.score, 3));
        o.raw(",\"q\":").num(round(p.q, 6));
        o.raw(",\"spectra\":");
        o.int(count(spectra.get(&key).copied().unwrap_or(0)));
        o.raw(",\"best_scan\":")
            .int(self.scan(r, &self.hits[p.best]));
        o.raw("}");
    }

    /// The scan number, as the software of the instrument shows it.
    fn scan<R: ReadAt>(&self, r: &Routes<R>, h: &Hit) -> i64 {
        let k = self.run.scans[h.spectrum];
        r.idx.scans[k].number(k)
    }

    fn match_json<R: ReadAt>(
        &self,
        o: &mut Out,
        r: &Routes<R>,
        h: &Hit,
        (q, peptide_q): (f64, Option<f64>),
    ) {
        let k = self.run.scans[h.spectrum];
        let sequence = self.db.sequence(h.peptide, h.decoy);
        o.raw("{\"scan\":").int(self.scan(r, h));
        o.raw(",\"index\":").int(count(k));
        o.raw(",\"rt\":").num(round(r.idx.scans[k].rt, 4));
        let mz = self.run.spectra[h.spectrum].precursor_mz;
        o.raw(",\"mz\":").num(round(mz, 5));
        o.raw(",\"charge\":").int(i64::from(h.charge));
        o.raw(",\"isotope\":").int(i64::from(h.isotope));
        o.raw(",\"peptide\":").str(&self.db.text(h));
        o.raw(",\"sequence\":").str(&sequence);
        o.raw(",\"proteins\":");
        list(o, self.accessions(h.peptide, h.decoy), |o, a| {
            o.str(a);
        });
        o.raw(",\"decoy\":").raw(yes(h.decoy));
        o.raw(",\"score\":").num(round(h.score, 3));
        o.raw(",\"next\":").num(round(h.next, 3));
        o.raw(",\"q\":").num(round(q, 6));
        o.raw(",\"peptide_q\":");
        match peptide_q {
            Some(q) => o.num(round(q, 6)),
            None => o.raw("null"),
        };
        o.raw(",\"ions\":");
        list(o, [h.ions.0, h.ions.1], |o, n| {
            o.int(count(n));
        });
        o.raw(",\"ppm\":").num(round(h.error_ppm, 3));
        o.raw(",\"sites\":");
        list(o, self.sites(h), |o, s| {
            o.raw("{\"mod\":").str(&self.modification(&s));
            o.raw(",\"at\":").int(count(place(s.site, sequence.len())));
            o.raw(",\"chance\":").num(round(s.chance, 3)).raw("}");
        });
        o.raw(",\"ties\":");
        list(o, &h.ties, |o, (p, decoy)| {
            o.str(&self.db.sequence(*p, *decoy));
        });
        o.raw("}");
    }
}
