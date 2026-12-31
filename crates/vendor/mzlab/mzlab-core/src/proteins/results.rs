//! The runs of a study read together: the error rates over all of them, the groups, and the amounts of each group in every run or sample.

use std::collections::BTreeMap;

use super::design::{Design, Role};
use super::label::Kind;
use super::lfq::{self, Areas, Profile};
use super::study::{ion, Ion, Study};
use super::{infer, Evidence, Inference};
use crate::error::{Error, Result};
use crate::pepsearch::{confidence, Confidence, Hit};

impl Study {
    /// Read the runs together.
    pub fn finish(self) -> Result<Results> {
        if self.runs.is_empty() {
            return Err(Error::new("err.pepsearch.noMs2"));
        }
        let design = match &self.label {
            Some(l) => {
                let names: Vec<&str> = self.runs.iter().map(|r| r.name.as_str()).collect();
                Some(Design::new(
                    self.query.some("design"),
                    &l.channels(),
                    &names,
                )?)
            }
            None => None,
        };
        let rates = confidence(&self.plain(&self.hits));
        let limit = self.runs[0].asked.q;
        let peptides: Vec<usize> = (0..rates.peptides.len())
            .filter(|k| rates.peptides[*k].q <= limit)
            .collect();
        let evidence: Vec<Evidence> = peptides
            .iter()
            .map(|k| {
                let p = &rates.peptides[*k];
                Evidence {
                    proteins: self.db.protein_numbers(p.peptide),
                    score: p.score,
                    decoy: p.decoy,
                }
            })
            .collect();
        let found = infer(&evidence);
        let mut out = Results {
            groups_of: vec![vec![]; evidence.len()],
            study: self,
            rates,
            peptides,
            found,
            factors: vec![],
            ions: vec![],
            ions_of: vec![],
            profiles: vec![],
            design,
        };
        for (k, g) in out.found.groups.iter().enumerate() {
            g.peptides.iter().for_each(|p| out.groups_of[*p].push(k));
        }
        out.measure();
        Ok(out)
    }
}

/// The columns `of` of a row.
fn part(areas: &Areas, of: &[usize]) -> Areas {
    of.iter().map(|k| areas[*k]).collect()
}

/// One peptide ion in the runs.
pub(super) struct IonRow {
    pub ion: Ion,
    /// Its place in `Results::peptides`.
    pub peptide: usize,
    pub areas: Areas,
    /// Its spectra in each run.
    pub spectra: Vec<usize>,
    /// With a label, the share of the signal in each run that is its own: the middle one of its spectra.
    pub purity: Vec<Option<f64>>,
}

/// The study, read.
pub struct Results {
    pub(super) study: Study,
    pub(super) rates: Confidence,
    /// The peptides under the error rate asked, decoys too: places in `rates.peptides`. The evidence of the groups has the same order.
    pub(super) peptides: Vec<usize>,
    pub(super) found: Inference,
    /// The groups that hold each peptide.
    pub(super) groups_of: Vec<Vec<usize>>,
    /// The ions of each group: places in `ions`.
    pub(super) ions_of: Vec<Vec<usize>>,
    pub factors: Vec<f64>,
    pub(super) ions: Vec<IonRow>,
    /// Of each group.
    pub(super) profiles: Vec<Profile>,
    /// The samples of a study with a label.
    pub(super) design: Option<Design>,
}

impl Results {
    /// Where each hit is: its run and its place in it.
    pub(super) fn place(&self, hit: usize) -> (usize, usize) {
        let mut rest = hit;
        for (r, run) in self.study.runs.iter().enumerate() {
            if rest < run.spectra.len() {
                return (r, rest);
            }
            rest -= run.spectra.len();
        }
        (0, 0)
    }

    /// The accepted matches: a target spectrum and its peptide under the error rate asked. Each with its run, its spectrum, its error rate and its peptide.
    pub(super) fn matches(&self) -> Vec<(&Hit, (usize, usize), f64, usize)> {
        let limit = self.study.runs[0].asked.q;
        let targets: BTreeMap<usize, usize> = (self.peptides.iter().enumerate())
            .map(|(i, k)| (i, &self.rates.peptides[*k]))
            .filter(|(_, p)| !p.decoy)
            .map(|(i, p)| (p.peptide, i))
            .collect();
        let peptide = |h: &Hit| targets.get(&self.study.db.plain(h.peptide)).copied();
        let all = self.study.hits.iter().zip(&self.rates.spectra).enumerate();
        all.filter(|(_, (h, q))| !h.decoy && **q <= limit)
            .filter_map(|(i, (h, q))| Some((h, self.place(i), *q, peptide(h)?)))
            .collect()
    }

    /// The columns of the amounts: the samples of a label, else the runs.
    pub(super) fn columns(&self) -> usize {
        let samples = self.design.as_ref().map(|d| d.samples.len());
        samples.unwrap_or(self.study.runs.len())
    }

    /// The name of each column: a sample, or a run without a label.
    pub(super) fn names(&self) -> Vec<&str> {
        match &self.design {
            Some(d) => d.samples.iter().map(|s| s.name.as_str()).collect(),
            None => self.study.runs.iter().map(|r| r.name.as_str()).collect(),
        }
    }

    /// The signal of a match in the channels of its run, and the share that is its own.
    fn channels(
        &self,
        run: usize,
        seen: usize,
        key: &Ion,
    ) -> Option<(&[Option<f64>], Option<f64>)> {
        let run = &self.study.runs[run];
        let own = &run.spectra[seen];
        match &own.reading {
            Some(r) => Some((&r.channels, r.purity)),
            None => run
                .forms
                .get(key)
                .map(|f| (f.areas.as_slice(), Some(f.fit))),
        }
    }

    fn measure(&mut self) {
        let (runs, columns) = (self.study.runs.len(), self.columns());
        let mut rows: BTreeMap<Ion, (IonRow, Vec<Vec<f64>>)> = BTreeMap::new();
        for (h, (run, seen), _, peptide) in self.matches() {
            let key = ion(&self.study.db, h);
            let (row, pure) = rows.entry(key.clone()).or_insert_with(|| {
                let row = IonRow {
                    areas: vec![None; columns],
                    ion: key.clone(),
                    peptide,
                    spectra: vec![0; runs],
                    purity: vec![],
                };
                (row, vec![vec![]; runs])
            });
            row.spectra[run] += 1;
            let Some(design) = &self.design else {
                row.areas[run] = self.study.runs[run].areas.get(&key).map(|a| a.area);
                continue;
            };
            // the forms of an ion are read once in a run, its reporters in every spectrum
            let forms = !self.study.runs[run].forms.is_empty();
            if forms && row.spectra[run] > 1 {
                continue;
            }
            let Some((channels, purity)) = self.channels(run, seen, &key) else {
                continue;
            };
            pure[run].extend(purity);
            if purity.is_some_and(|p| p < self.study.choices.purity) {
                continue;
            }
            let mine = design.samples.iter().zip(&mut row.areas);
            for (s, area) in mine.filter(|(s, _)| s.plex == design.of[run]) {
                if let Some(v) = channels[s.channel] {
                    *area = Some(area.unwrap_or(0.0) + v);
                }
            }
        }
        let labelled = self.design.is_some();
        self.ions = rows
            .into_values()
            .map(|(row, pure)| IonRow {
                purity: match labelled {
                    true => pure
                        .iter()
                        .map(|p| (!p.is_empty()).then(|| crate::signal::median_or(p, 0.0)))
                        .collect(),
                    false => vec![],
                },
                ..row
            })
            .collect();
        self.ions_of = vec![vec![]; self.found.groups.len()];
        for (k, i) in self.ions.iter().enumerate() {
            (self.groups_of[i.peptide].iter()).for_each(|g| self.ions_of[*g].push(k));
        }
        let blocks = self.blocks();
        self.factors = vec![1.0; columns];
        if self.study.choices.normalize {
            for block in &blocks {
                let level = self.ions.iter().filter(|i| self.is_reference(i));
                let all: Vec<Areas> = level.map(|i| part(&i.areas, block)).collect();
                let found = lfq::factors(&all, block.len());
                block
                    .iter()
                    .zip(found)
                    .for_each(|(k, f)| self.factors[*k] = f);
            }
        }
        self.profiles = (0..self.found.groups.len())
            .map(|g| self.profile(g, &blocks))
            .collect();
    }

    /// Whether the ion sets the level of the columns: every group that has it is of the reference, or there is none.
    pub(super) fn is_reference(&self, ion: &IonRow) -> bool {
        let Some(text) = &self.study.choices.reference else {
            return true;
        };
        let of = |g: &usize| {
            let members = &self.found.groups[*g].members;
            members.iter().all(|m| self.accession(*m).contains(text))
        };
        let groups = &self.groups_of[ion.peptide];
        !groups.is_empty() && groups.iter().all(of)
    }

    /// The columns compared with each other peptide by peptide. The reporters of a plex are one block: the signal of a peptide in another plex depends on
    /// the moment its spectrum was taken. Areas of survey scans are one block all together. A blank channel is in none.
    fn blocks(&self) -> Vec<Vec<usize>> {
        let Some(d) = &self.design else {
            return vec![(0..self.study.runs.len()).collect()];
        };
        let used = |k: &usize| d.samples[*k].role != Role::Blank;
        let all: Vec<usize> = (0..d.samples.len()).filter(used).collect();
        let reporters = matches!(&self.study.label, Some(l) if matches!(l.kind, Kind::Reporter(_)));
        if !reporters {
            return vec![all];
        }
        let of = |p: usize| {
            all.iter()
                .copied()
                .filter(|k| d.samples[*k].plex == p)
                .collect()
        };
        (0..d.plexes.len()).map(of).collect()
    }

    fn profile(&self, g: usize, blocks: &[Vec<usize>]) -> Profile {
        let common = self.study.choices.common;
        // a peptide of two groups says nothing of either
        let own = self.ions_of[g].iter().map(|k| &self.ions[*k]);
        let own: Vec<&IonRow> = own
            .filter(|i| self.groups_of[i.peptide].len() == 1)
            .collect();
        let mut out = lfq::sums(own.iter().map(|i| &i.areas), self.factors.len());
        for block in blocks {
            let areas: Vec<Areas> = own.iter().map(|i| part(&i.areas, block)).collect();
            let factors: Vec<f64> = block.iter().map(|k| self.factors[*k]).collect();
            let found = lfq::profile(&areas, &factors, common).abundance;
            block
                .iter()
                .zip(found)
                .for_each(|(k, v)| out.abundance[*k] = v);
        }
        if blocks.len() > 1 {
            self.bridge(&mut out.abundance, blocks);
        }
        out
    }

    /// The plexes brought together by the bridge, protein by protein (Plubell et al. 2017, 10.1074/mcp.M116.065524). Where a plex has no bridge for the
    /// protein its amounts say nothing beside the others: they are left out. A study without a bridge keeps the amounts of each plex as they are.
    fn bridge(&self, abundance: &mut [Option<f64>], blocks: &[Vec<usize>]) {
        if !self.bridged() {
            return;
        }
        let Some(d) = &self.design else { return };
        let level = |b: &Vec<usize>| -> Option<f64> {
            let of = b.iter().filter(|k| d.samples[**k].role == Role::Bridge);
            let of: Option<Vec<f64>> = of.map(|k| abundance[*k]).collect();
            let of = of.filter(|v| !v.is_empty())?;
            Some(of.iter().map(|v| libm::log(*v)).sum::<f64>() / of.len() as f64)
        };
        let levels: Vec<Option<f64>> = blocks.iter().map(level).collect();
        let known: Vec<f64> = levels.iter().flatten().copied().collect();
        let mean = known.iter().sum::<f64>() / known.len().max(1) as f64;
        for (block, level) in blocks.iter().zip(levels) {
            for k in block {
                abundance[*k] = level.and_then(|l| Some(abundance[*k]? * libm::exp(mean - l)));
            }
        }
    }

    /// Whether every plex has a bridge.
    pub(super) fn bridged(&self) -> bool {
        self.design.as_ref().is_some_and(|d| {
            let has = |p: usize| {
                d.samples
                    .iter()
                    .any(|s| s.plex == p && s.role == Role::Bridge)
            };
            (0..d.plexes.len()).all(has)
        })
    }

    /// The groups to list: the targets under the error rate asked for proteins.
    pub(super) fn listed(&self) -> Vec<usize> {
        let most = self.study.choices.protein_q;
        let all = self.found.groups.iter().enumerate();
        all.filter(|(_, g)| !g.decoy && g.q.is_some_and(|q| q <= most))
            .map(|(k, _)| k)
            .collect()
    }
}
