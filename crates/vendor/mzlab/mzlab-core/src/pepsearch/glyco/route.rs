//! `/api/glycosearch` and `mzlab-cli search glyco`: the glycopeptides of a FASTA file and a list of compositions in one run, as
//! `glycopeptide-search/1` or as a CSV. The site, the app and the CLI answer with these bytes.

use std::collections::BTreeMap;

use super::calibration::{settled, Calibration};
use super::matching::GlycoHit;
use super::site::Place;
use super::{Glycans, MODEL};
use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::json::{round, Out};
use crate::pepsearch::asked::{Asked, Shape};
use crate::pepsearch::fdr::q_values;
use crate::pepsearch::route::{
    count, counts_json, fasta_json, list, place, search_parts, settings_json, stopped, yes, Facts,
    Proteins, Step,
};
use crate::pepsearch::spectra::Run;
use crate::pepsearch::Database;
use crate::routes::{Query, Routes};

/// How far behind the match another composition may be and still be one the spectrum does not exclude.
const OPEN: f64 = 3.0;

struct Found {
    asked: Asked,
    glycans: Glycans,
    /// The name of the set, or `given`, and the SHA-256 of the names of its compositions.
    list: (String, String),
    db: Database,
    run: Run,
    hits: Vec<GlycoHit>,
    /// The error rate of the peptide and of the composition of each hit.
    rates: Vec<[f64; 2]>,
    calibration: Option<Calibration>,
    fasta: Facts,
    source: Option<String>,
}

/// One peptide with one composition: its spectra, and the hit with the best score.
struct Row {
    spectra: usize,
    best: usize,
}

impl<R: ReadAt> Routes<R> {
    /// The search. `q` is that of `peptide_search`, with `glycans` (`human`, `mammal` or a list of compositions) and `motif` (`NXS/T`, `NXS/T/C`, `N`);
    /// `table` of a CSV is `spectra` or `glycopeptides`.
    pub(crate) fn glycopeptide_search(
        &mut self,
        q: &Query,
        proteins: &Proteins,
        threads: usize,
        step: Step,
    ) -> Result<String> {
        if !self.idx.scans.iter().any(|s| s.level == 2) {
            return Err(Error::new("err.pepsearch.noMs2"));
        }
        let asked = Asked::glyco(q, self.sharpness())?;
        let list = q.some("glycans").unwrap_or("human");
        let glycans = Glycans::read(list)?;
        let list = (glycans.set(list), glycans.sha256());
        let run = self.ms2_run()?;
        if !step(0, run.spectra.len()) {
            return Err(stopped());
        }
        let (fasta, facts) = proteins.facts()?;
        let db = Database::new(fasta, &asked.settings)?;
        let mut read: Vec<Vec<GlycoHit>> = vec![];
        search_parts(&run.spectra, step, |from, part| {
            let some = db.glycopeptides(part, &glycans, threads)?;
            read.extend(some.into_iter().map(|mut r| {
                r.iter_mut().for_each(|h| h.spectrum += from);
                r
            }));
            Ok(())
        })?;
        let (hits, calibration) = settled(read);
        let source = self.idx.source.get("sha256").and_then(|v| v.str());
        let found = Found {
            source: source.map(String::from),
            rates: rates(&hits),
            asked,
            glycans,
            list,
            db,
            run,
            hits,
            calibration,
            fasta: facts,
        };
        let json = found.json(self);
        match found.asked.shape {
            Shape::Json => Ok(json),
            Shape::Spectra => crate::pepsearch::table::csv(&json, "spectra"),
            Shape::Peptides => crate::pepsearch::table::csv(&json, "glycopeptides"),
        }
    }
}

/// A peptide is judged by the ions of its chain, a composition by its own: a good core says nothing of the sequence.
fn rates(hits: &[GlycoHit]) -> Vec<[f64; 2]> {
    let peptide: Vec<(f64, bool)> = hits.iter().map(|h| (h.peptide_score, h.decoy)).collect();
    let glycan: Vec<(f64, bool)> = hits
        .iter()
        .map(|h| (h.glycan_score, h.glycan_decoy))
        .collect();
    let both = q_values(&peptide).into_iter().zip(q_values(&glycan));
    both.map(|(p, g)| [p, g]).collect()
}

impl Found {
    fn matches(&self) -> impl Iterator<Item = (usize, &GlycoHit, [f64; 2])> {
        let all = self.hits.iter().zip(self.rates.iter().copied()).enumerate();
        all.map(|(i, (h, q))| (i, h, q)).filter(|(_, h, q)| {
            q.iter().all(|q| *q <= self.asked.q)
                && (self.asked.decoys || !(h.decoy || h.glycan_decoy))
        })
    }

    fn rows(&self) -> Vec<((usize, bool, usize, bool), Row)> {
        let mut out: BTreeMap<_, Row> = BTreeMap::new();
        for (i, h, _) in self.matches() {
            let key = (h.peptide, h.decoy, h.glycan, h.glycan_decoy);
            let row = out.entry(key).or_insert(Row {
                spectra: 0,
                best: i,
            });
            row.spectra += 1;
            if self.hits[row.best].score() < h.score() {
                row.best = i;
            }
        }
        let mut out: Vec<_> = out.into_iter().collect();
        crate::sortc::slice_by(&mut out, |a, b| {
            let score = |r: &Row| self.hits[r.best].score();
            score(&b.1).total_cmp(&score(&a.1)).then(a.0.cmp(&b.0))
        });
        out
    }

    fn json<R: ReadAt>(&self, r: &Routes<R>) -> String {
        let mut o = Out(String::from("{\"schema\":"));
        o.str("glycopeptide-search/1").raw(",\"model\":").str(MODEL);
        o.raw(",\"mzlab\":").str(crate::cite::VERSION);
        o.raw(",\"file\":{\"sha256\":");
        match &self.source {
            Some(s) => o.str(s),
            None => o.raw("null"),
        };
        o.raw("},\"fasta\":");
        fasta_json(&mut o, &self.fasta, &self.db);
        o.raw(",\"glycans\":{\"list\":").str(&self.list.0);
        o.raw(",\"sha256\":").str(&self.list.1);
        o.raw(",\"compositions\":")
            .int(count(self.glycans.all.len()));
        o.raw("}");
        o.raw(",\"settings\":");
        settings_json(&mut o, &self.asked);
        o.raw(",\"spectra\":");
        let n = |decoy: bool| {
            let good = self
                .rates
                .iter()
                .map(|q| q.iter().all(|q| *q <= self.asked.q));
            let all = self.hits.iter().zip(good);
            all.filter(|(h, good)| *good && (h.decoy || h.glycan_decoy) == decoy)
                .count()
        };
        counts_json(&mut o, &self.run, self.hits.len(), (n(false), n(true)));
        o.raw(",\"mass_error\":");
        match &self.calibration {
            Some(c) => {
                o.raw("{\"middle_ppm\":").num(round(c.middle, 3));
                o.raw(",\"width_ppm\":").num(round(c.width, 3)).raw("}");
            }
            None => {
                o.raw("null");
            }
        }
        o.raw(",\"glycopeptides\":");
        list(&mut o, self.rows(), |o, (_, row)| self.row_json(o, r, &row));
        o.raw(",\"matches\":");
        list(&mut o, self.matches(), |o, (_, h, q)| {
            self.match_json(o, r, h, q)
        });
        o.raw("}");
        o.0
    }

    fn who_json(&self, o: &mut Out, h: &GlycoHit) {
        let sequence = self.db.sequence(h.peptide, h.decoy);
        o.raw("\"sequence\":").str(&sequence);
        o.raw(",\"proteins\":");
        let held = self.db.proteins(h.peptide);
        list(o, held.iter().filter(|_| !h.decoy), |o, (one, start)| {
            o.raw("{\"accession\":").str(&one.accession);
            o.raw(",\"start\":").int(count(start + 1)).raw("}");
        });
        o.raw(",\"decoy\":").raw(yes(h.decoy));
        o.raw(",\"glycan\":")
            .str(&self.glycans.all[h.glycan].name());
        o.raw(",\"glycan_decoy\":").raw(yes(h.glycan_decoy));
    }

    fn row_json<R: ReadAt>(&self, o: &mut Out, r: &Routes<R>, row: &Row) {
        let h = &self.hits[row.best];
        o.raw("{");
        self.who_json(o, h);
        o.raw(",\"score\":").num(round(h.score(), 3));
        for (i, name) in ["peptide_q", "glycan_q"].iter().enumerate() {
            o.raw(",\"").raw(name).raw("\":");
            o.num(round(self.rates[row.best][i], 6));
        }
        o.raw(",\"spectra\":").int(count(row.spectra));
        o.raw(",\"best_scan\":").int(self.scan(r, h));
        o.raw(",\"composition\":");
        self.composition_json(o, h);
        o.raw(",\"site\":");
        self.site_json(o, h);
        o.raw("}");
    }

    fn scan<R: ReadAt>(&self, r: &Routes<R>, h: &GlycoHit) -> i64 {
        let k = self.run.scans[h.spectrum];
        r.idx.scans[k].number(k)
    }

    fn match_json<R: ReadAt>(&self, o: &mut Out, r: &Routes<R>, h: &GlycoHit, q: [f64; 2]) {
        let k = self.run.scans[h.spectrum];
        o.raw("{\"scan\":").int(self.scan(r, h));
        o.raw(",\"index\":").int(count(k));
        o.raw(",\"rt\":").num(round(r.idx.scans[k].rt, 4));
        let mz = self.run.spectra[h.spectrum].precursor_mz;
        o.raw(",\"mz\":").num(round(mz, 5));
        o.raw(",\"charge\":").int(i64::from(h.charge));
        o.raw(",\"isotope\":").int(i64::from(h.isotope));
        o.raw(",\"ppm\":").num(round(h.error_ppm, 3));
        o.raw(",\"peptide\":");
        o.str(&self.db.written(h.peptide, h.decoy, &h.spots))
            .raw(",");
        self.who_json(o, h);
        o.raw(",\"score\":").num(round(h.score(), 3));
        o.raw(",\"next\":").num(round(h.next, 3));
        for (name, score, q, ions) in [
            ("peptide", h.peptide_score, q[0], h.ions),
            ("glycan", h.glycan_score, q[1], h.kept),
        ] {
            o.raw(",\"").raw(name).raw("_score\":").num(round(score, 3));
            o.raw(",\"").raw(name).raw("_q\":").num(round(q, 6));
            o.raw(",\"").raw(name).raw("_ions\":");
            list(o, [ions.0, ions.1], |o, n| {
                o.int(count(n));
            });
        }
        o.raw(",\"composition\":");
        self.composition_json(o, h);
        o.raw(",\"site\":");
        self.site_json(o, h);
        o.raw("}");
    }

    /// `single`: no other composition of the list explains the spectrum about as well. `open`: the others are listed.
    fn composition_json(&self, o: &mut Out, h: &GlycoHit) {
        let near = || h.rivals.iter().filter(|r| r.behind <= OPEN);
        let state = if near().next().is_some() {
            "open"
        } else {
            "single"
        };
        o.raw("{\"confidence\":").str(state).raw(",\"others\":");
        list(o, near(), |o, r| {
            o.raw("{\"glycan\":")
                .str(&self.glycans.all[r.glycan].name());
            o.raw(",\"peptide\":");
            o.str(&self.db.written(h.peptide, h.decoy, &r.spots));
            o.raw(",\"isotope\":").int(i64::from(r.isotope));
            o.raw(",\"behind\":").num(round(r.behind, 3)).raw("}");
        });
        o.raw("}");
    }

    /// `rule`: one asparagine only can hold a glycan, no ion was asked. `ions`: the ions choose. `open`: they do not.
    fn site_json(&self, o: &mut Out, h: &GlycoHit) {
        let s = &self.run.spectra[h.spectrum];
        let (state, at, ions) = match self.db.glycan_place(s, h, &self.glycans) {
            Place::Rule(at) => ("rule", vec![at], None),
            Place::Ions(at, n) => ("ions", vec![at], Some(n)),
            Place::Open(at) => ("open", at, None),
        };
        o.raw("{\"confidence\":").str(state).raw(",\"at\":");
        list(o, at, |o, i| {
            o.int(count(place(crate::peptide::Site::Residue(i), 0)));
        });
        if let Some(n) = ions {
            o.raw(",\"ions\":").int(count(n));
        }
        o.raw("}");
    }
}
