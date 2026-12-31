//! Several runs searched for the proteins of one FASTA file, then read as one study: the error rates of spectra, peptides and protein groups are counted over all
//! the runs together, because the wrong ones of each run add up while the right ones are found again.

use std::collections::BTreeMap;

use super::areas::{Area, Wanted};
use super::choices::{with_label, Choices};
use super::label::{Kind, Label};
use super::mixture::{envelope, Shares};
use super::reporter::{Matched, Reading};
use super::silac::{Family, Forms, REACH};
use super::terms::{id_format, Term};
use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::pepsearch::route::{Facts, Proteins, Step, BATCH};
use crate::pepsearch::{confidence, Asked, Database, Hit, SiteChance, Spectrum};
use crate::routes::{Query, Routes};

/// The areas are read for the spectra under this error rate in their own run: the rate over all the runs, known at the end, is close to it.
const EARLY: f64 = 0.05;

/// One run of the study. A run is a sample: fractions of one sample are not joined.
pub struct Run {
    pub name: String,
    pub sha256: Option<String>,
    /// The settings with the tolerances this run was searched with.
    pub(super) asked: Asked,
    pub ms2: usize,
    pub searched: usize,
    /// MS2 scans left out, by reason.
    pub left: BTreeMap<&'static str, usize>,
    /// The spectra with a match.
    pub(super) spectra: Vec<Seen>,
    /// The format of their ids.
    pub(super) ids: Term,
    /// The areas, by ion (`ion`).
    pub(super) areas: BTreeMap<Ion, Area>,
    /// The middle error of the precursors, ppm.
    pub shift: f64,
    /// The SILAC forms, by ion.
    pub(super) forms: BTreeMap<Ion, Forms>,
    /// Of a run with reporter ions: their middle error, m/z, and whether they are in MS3 scans.
    pub(super) reporters: Option<(f64, bool)>,
}

/// What the results say of a matched spectrum.
pub(super) struct Seen {
    pub native: String,
    pub index: usize,
    pub rt: f64,
    pub mz: f64,
    pub sites: Vec<SiteChance>,
    /// The reporter ions, where the label has them and the match is good.
    pub reading: Option<Reading>,
}

/// A peptide with its modifications and its charge. Forms that differ in the site alone are one: the areas do not tell them apart.
pub(super) type Ion = (usize, Vec<usize>, i32);

/// The labelled forms of a peptide are one ion too: they are one peptide in several samples.
pub(super) fn ion(db: &Database, h: &Hit) -> Ion {
    let mut rules: Vec<usize> = h.spots.iter().map(|s| s.rule).collect();
    crate::sortc::slice_ord(&mut rules);
    (db.plain(h.peptide), rules, h.charge)
}

/// The runs, while they are added.
pub struct Study {
    pub(super) query: Query,
    pub(super) facts: Facts,
    pub(super) choices: Choices,
    pub(super) db: Database,
    pub(super) runs: Vec<Run>,
    pub(super) hits: Vec<Hit>,
    pub(super) label: Option<Label>,
    /// How the reporters of a lot are mixed.
    pub(super) shares: Option<Shares>,
}

impl Study {
    /// `q` as `search peptides` takes it, and `protq`, `normalize` (`median`, `none`), `common`; for labelled samples `label` (`Label::of`), `design`
    /// (`Design::new`) and `impurities` (`Label::shares`), both the text of a table, and `purity`.
    pub fn new(q: &Query, proteins: &Proteins) -> Result<Study> {
        let label = q.some("label").filter(|l| *l != "none");
        let label = label.map(Label::of).transpose()?;
        let shares = match &label {
            Some(l) => l.shares(q.some("impurities"))?,
            None => match ["design", "impurities"]
                .iter()
                .find(|k| q.some(k).is_some())
            {
                Some(k) => return Err(Error::new("err.proteins.label").with("name", *k)),
                None => None,
            },
        };
        let query = with_label(q, label.as_ref());
        // the tolerances are set again for each run
        let mut asked = Asked::of(&query, (true, true))?;
        if let Some(l) = &label {
            asked.settings.labels.clone_from(&l.forms);
            // a table with a mistake stops the study before the search
            if let Some(text) = q.some("design") {
                super::design::check(text, &l.channels())?;
            }
        }
        let (fasta, facts) = proteins.facts()?;
        let choices = Choices::of(q, label.as_ref())?;
        let db = Database::new(fasta, &asked.settings)?;
        if let Some(text) = &choices.reference
            && !db.all_proteins().iter().any(|p| p.accession.contains(text))
        {
            let e = Error::new("err.request.badValue").with("name", "reference");
            return Err(e.with("value", text));
        }
        Ok(Study {
            query,
            choices,
            facts,
            db,
            runs: vec![],
            hits: vec![],
            label,
            shares,
        })
    }

    /// Search one more run and read the areas of its peptides.
    pub fn add<R: ReadAt>(
        &mut self,
        name: &str,
        r: &mut Routes<R>,
        threads: usize,
        step: Step,
    ) -> Result<()> {
        if !r.idx.scans.iter().any(|s| s.level == 2) {
            return Err(Error::new("err.pepsearch.noMs2").with("name", name));
        }
        let mut asked = Asked::of(&self.query, r.sharpness())?;
        if let Some(l) = &self.label {
            asked.settings.labels.clone_from(&l.forms);
        }
        self.db
            .set_tolerances(asked.settings.precursor, asked.settings.fragment);
        let run = r.ms2_run()?;
        if matches!(&self.label, Some(l) if matches!(l.kind, Kind::Reporter(_)))
            && !r.sharp_reporters()
        {
            return Err(Error::new("err.proteins.reporters").with("name", name));
        }
        let all = run.spectra.len();
        let hits = self.matched(&run.spectra, threads, step)?;
        let rates = confidence(&self.plain(&hits));
        let early = EARLY.max(asked.q);
        let good: Vec<bool> = (hits.iter().zip(&rates.spectra))
            .map(|(h, q)| !h.decoy && *q <= early)
            .collect();
        let mut spectra = self.seen(r, (&run.spectra, &run.scans), &hits, &good);
        let sure: Vec<f64> = (hits.iter().zip(&good))
            .filter(|(_, good)| **good)
            .map(|(h, _)| h.error_ppm)
            .collect();
        let shift = crate::signal::median_or(&sure, 0.0);
        let at = (good.as_slice(), shift);
        let (mut areas, mut forms, mut reporters) = (BTreeMap::new(), BTreeMap::new(), None);
        match self.label.as_ref().map(|l| &l.kind) {
            None => areas = self.areas(r, &hits, &spectra, at, &asked)?,
            Some(Kind::Silac(_)) => forms = self.forms(r, &hits, &spectra, at, &asked)?,
            Some(Kind::Reporter(_)) => {
                let ms2 = run.scans.iter().copied().zip(&run.spectra).collect();
                reporters = self.reporters(r, &hits, (&mut spectra, &ms2), at, &asked)?;
            }
        }
        // from here a hit names its spectrum among those of all the runs
        let base = self.hits.len();
        self.hits
            .extend(hits.into_iter().enumerate().map(|(i, h)| Hit {
                spectrum: base + i,
                ..h
            }));
        self.runs.push(Run {
            name: name.to_string(),
            sha256: r
                .idx
                .source
                .get("sha256")
                .and_then(|v| v.str())
                .map(String::from),
            asked,
            ms2: run.ms2,
            searched: all,
            left: run.left,
            ids: id_format(&spectra),
            spectra,
            areas,
            shift,
            forms,
            reporters,
        });
        Ok(())
    }

    /// The best match of each spectrum, some of them at a time.
    fn matched(&self, spectra: &[Spectrum], threads: usize, step: Step) -> Result<Vec<Hit>> {
        let all = spectra.len();
        let mut hits: Vec<Hit> = vec![];
        for (k, part) in spectra.chunks(BATCH).enumerate() {
            let from = k * BATCH;
            if !step(from, all) {
                return Err(Error::new("err.load.cancelled"));
            }
            hits.extend(self.db.search(part, threads)?.into_iter().map(|h| Hit {
                spectrum: h.spectrum + from,
                ..h
            }));
        }
        step(all, all);
        Ok(hits)
    }

    /// What the results say of the spectrum of each hit; the chances of the sites only for the good ones.
    fn seen<R: ReadAt>(
        &self,
        r: &Routes<R>,
        (spectra, scans): (&[Spectrum], &[usize]),
        hits: &[Hit],
        good: &[bool],
    ) -> Vec<Seen> {
        (hits.iter().zip(good))
            .map(|(h, good)| {
                let index = scans[h.spectrum];
                let scan = &r.idx.scans[index];
                let spectrum = &spectra[h.spectrum];
                Seen {
                    native: scan.native.clone(),
                    index,
                    rt: scan.rt,
                    mz: spectrum.precursor_mz,
                    sites: match good {
                        true => self.db.site_chances(spectrum, h),
                        false => vec![],
                    },
                    reading: None,
                }
            })
            .collect()
    }

    /// The hits with the plain form of their peptide: the forms are one peptide, and its error rate is one.
    pub(super) fn plain(&self, hits: &[Hit]) -> Vec<Hit> {
        let one = |h: &Hit| Hit {
            peptide: self.db.plain(h.peptide),
            ..h.clone()
        };
        hits.iter().map(one).collect()
    }

    /// The times of the spectra of each ion.
    fn times(&self, hits: &[Hit], spectra: &[Seen], good: &[bool]) -> BTreeMap<Ion, Vec<f64>> {
        let mut times: BTreeMap<Ion, Vec<f64>> = BTreeMap::new();
        let all = hits.iter().zip(spectra).zip(good);
        for ((h, s), _) in all.filter(|(_, good)| **good) {
            times.entry(ion(&self.db, h)).or_default().push(s.rt);
        }
        times
    }

    fn reporters<R: ReadAt>(
        &self,
        r: &mut Routes<R>,
        hits: &[Hit],
        (spectra, ms2): (&mut [Seen], &BTreeMap<usize, &Spectrum>),
        (good, shift): (&[bool], f64),
        asked: &Asked,
    ) -> Result<Option<(f64, bool)>> {
        let Some((label, Kind::Reporter(ions))) = self.label.as_ref().map(|l| (l, &l.kind)) else {
            return Ok(None);
        };
        let which: Vec<usize> = (0..hits.len()).filter(|k| good[*k]).collect();
        let matched: Vec<Matched> = which
            .iter()
            .map(|k| {
                let (peptide, rules, charge) = ion(&self.db, &hits[*k]);
                Matched {
                    scan: spectra[*k].index,
                    mz: self.db.ion_mz(peptide, &rules, charge) * (1.0 + shift * 1e-6),
                    charge,
                }
            })
            .collect();
        let set = (ions.as_slice(), label.close());
        let found = r.reporters(
            &matched,
            ms2,
            set,
            self.shares.as_ref(),
            asked.settings.precursor,
        )?;
        for (k, reading) in which.into_iter().zip(found.each) {
            spectra[k].reading = Some(reading);
        }
        Ok(Some((found.shift, found.ms3)))
    }

    fn forms<R: ReadAt>(
        &self,
        r: &mut Routes<R>,
        hits: &[Hit],
        spectra: &[Seen],
        (good, shift): (&[bool], f64),
        asked: &Asked,
    ) -> Result<BTreeMap<Ion, Forms>> {
        let mut wanted = vec![];
        let mut ions = vec![];
        for (ion, rt) in self.times(hits, spectra, good) {
            let (peptide, rules, z) = &ion;
            let heavier: Option<Vec<f64>> = self.db.shifts(*peptide).into_iter().collect();
            // a peptide without a residue of each label is the same in two samples
            let Some(heavier) = heavier else { continue };
            let (atoms, changes) = self.db.atoms(*peptide, rules)?;
            let mut forms = vec![(0.0, envelope(&atoms, None, REACH))];
            let more = heavier.into_iter().zip(&changes);
            forms.extend(more.map(|(m, c)| (m, envelope(&atoms, Some(c), REACH))));
            wanted.push(Family {
                mz: self.db.ion_mz(*peptide, rules, *z) * (1.0 + shift * 1e-6),
                charge: *z,
                forms,
                rt,
            });
            ions.push(ion);
        }
        let found = r.silac_areas(&wanted, asked.settings.precursor)?;
        let found = ions.into_iter().zip(found);
        Ok(found.filter_map(|(i, f)| Some((i, f?))).collect())
    }

    fn areas<R: ReadAt>(
        &self,
        r: &mut Routes<R>,
        hits: &[Hit],
        spectra: &[Seen],
        (good, shift): (&[bool], f64),
        asked: &Asked,
    ) -> Result<BTreeMap<Ion, Area>> {
        let times = self.times(hits, spectra, good);
        let wanted: Vec<Wanted> = times
            .iter()
            .map(|((peptide, rules, z), rt)| Wanted {
                mz: self.db.ion_mz(*peptide, rules, *z) * (1.0 + shift * 1e-6),
                charge: *z,
                rt: rt.clone(),
            })
            .collect();
        let found = r.peptide_areas(&wanted, asked.settings.precursor)?;
        Ok(times
            .into_keys()
            .zip(found)
            .filter_map(|(i, a)| Some((i, a?)))
            .collect())
    }
}
