//! `protein-quant/1`: the study as JSON.

use std::collections::BTreeMap;

use super::design::Role;
use super::lfq::Profile;
use super::results::IonRow;
use super::study::Run;
use super::{Group, Results, MODEL};
use crate::json::{round, Out};
use crate::pepsearch::route::{count, fasta_json, list, settings_json, yes};

/// An area or an abundance: 5 figures say all a peak area does. `null` where there is none, never 0.
fn amount(o: &mut Out, v: Option<f64>) {
    match v {
        Some(v) if v > 0.0 => {
            let digits = (4 - libm::floor(libm::log10(v)) as i32).max(0) as usize;
            o.num(round(v, digits))
        }
        _ => o.raw("null"),
    };
}

fn amounts(o: &mut Out, key: &str, v: &[Option<f64>]) {
    o.raw(",\"").raw(key).raw("\":");
    list(o, v, |o, x| amount(o, *x));
}

fn counts(o: &mut Out, key: &str, v: &[usize]) {
    o.raw(",\"").raw(key).raw("\":");
    list(o, v, |o, n| {
        o.int(count(*n));
    });
}

/// The two exports, with the version of their format and what of this answer they have no place for.
const LOST: [(&str, &str, &[&str]); 2] = [
    (
        "mzid",
        "1.2.0",
        &["abundance", "area", "factor", "left", "shift_ppm", "sum"],
    ),
    (
        "mztab",
        "1.0.0",
        &["factor", "left", "only", "shift_ppm", "sum", "whole"],
    ),
];

/// A sample with less than this part of the usual signal of its mixture is probably an empty channel.
const LOW: f64 = 0.1;

impl Results {
    pub fn json(&self) -> String {
        let study = &self.study;
        let mut o = Out(String::from("{\"schema\":\"protein-quant/1\",\"model\":"));
        o.str(MODEL);
        o.raw(",\"mzlab\":").str(crate::cite::VERSION);
        o.raw(",\"fasta\":");
        fasta_json(&mut o, &study.facts, &study.db);
        o.raw(",\"settings\":");
        settings_json(&mut o, &study.runs[0].asked);
        let c = &study.choices;
        o.raw(",\"proteins_q\":").num(c.protein_q);
        o.raw(",\"normalized\":").raw(yes(c.normalize));
        if let Some(text) = &c.reference {
            let ions = self.ions.iter().filter(|i| self.is_reference(i)).count();
            o.raw(",\"reference\":{\"text\":").str(text);
            o.raw(",\"ions\":").int(count(ions)).raw("}");
        }
        o.raw(",\"common\":").int(count(c.common));
        self.label_json(&mut o);
        let matches = self.matches();
        let mut accepted = vec![0; study.runs.len()];
        matches.iter().for_each(|m| accepted[m.1 .0] += 1);
        o.raw(",\"runs\":");
        let runs = study.runs.iter().zip(&self.factors).zip(&accepted);
        list(&mut o, runs.enumerate(), |o, (k, ((run, factor), n))| {
            self.run_json(o, run, (k, *factor, *n));
        });
        self.totals(&mut o);
        let listed = self.listed();
        let place: BTreeMap<usize, usize> =
            listed.iter().enumerate().map(|(i, g)| (*g, i)).collect();
        o.raw(",\"proteins\":");
        list(&mut o, &listed, |o, g| {
            self.protein_json(o, *g);
        });
        o.raw(",\"ions\":");
        list(&mut o, 0..self.ions.len(), |o, i| {
            self.ion_json(o, i, &place)
        });
        o.raw(",\"exports\":{");
        for (k, (name, version, lost)) in LOST.iter().enumerate() {
            o.raw(if k > 0 { "," } else { "" }).str(name);
            o.raw(":{\"version\":").str(version).raw(",\"lost\":");
            list(&mut o, *lost, |o, what| {
                o.str(what);
            });
            o.raw("}");
        }
        o.raw("}");
        o.raw("}");
        o.0
    }

    fn run_json(&self, o: &mut Out, run: &Run, (k, factor, accepted): (usize, f64, usize)) {
        o.raw("{\"name\":").str(&run.name).raw(",\"sha256\":");
        match &run.sha256 {
            Some(s) => o.str(s),
            None => o.raw("null"),
        };
        o.raw(",\"ms2\":").int(count(run.ms2));
        o.raw(",\"searched\":").int(count(run.searched));
        o.raw(",\"left\":{");
        for (i, (why, n)) in run.left.iter().enumerate() {
            o.raw(if i > 0 { "," } else { "" });
            o.str(why).raw(":").int(count(*n));
        }
        o.raw("},\"accepted\":").int(count(accepted));
        let ions = self.ions.iter().filter(|i| i.spectra[k] > 0).count();
        o.raw(",\"ions\":").int(count(ions));
        o.raw(",\"shift_ppm\":").num(round(run.shift, 3));
        // with a label the areas and the factors are those of the samples
        let Some(d) = &self.design else {
            let areas = self.ions.iter().filter(|i| i.areas[k].is_some()).count();
            o.raw(",\"areas\":").int(count(areas));
            o.raw(",\"factor\":").num(round(factor, 5)).raw("}");
            return;
        };
        o.raw(",\"plex\":").str(&d.plexes[d.of[k]]);
        let least = self.study.choices.purity;
        let impure = |i: &&IonRow| i.purity[k].is_some_and(|p| p < least);
        let impure = self.ions.iter().filter(impure).count();
        o.raw(",\"impure\":").int(count(impure));
        if let Some((shift, ms3)) = run.reporters {
            o.raw(",\"reporters\":{\"ms3\":").raw(yes(ms3));
            o.raw(",\"shift\":").num(round(shift, 5)).raw("}");
        }
        o.raw("}");
    }

    /// The label and its samples: the columns of the amounts.
    fn label_json(&self, o: &mut Out) {
        let (study, Some(d)) = (&self.study, &self.design) else {
            return;
        };
        let Some(label) = &study.label else { return };
        o.raw(",\"label\":{\"name\":").str(&label.name);
        o.raw(",\"corrected\":").raw(yes(study.shares.is_some()));
        o.raw(",\"purity\":").num(study.choices.purity);
        o.raw(",\"plexes\":").int(count(d.plexes.len()));
        o.raw(",\"bridged\":").raw(yes(self.bridged())).raw("}");
        let channels = label.channels();
        o.raw(",\"samples\":");
        let signal = |k: usize| -> f64 { self.ions.iter().filter_map(|i| i.areas[k]).sum() };
        let signals: Vec<f64> = (0..d.samples.len()).map(signal).collect();
        list(o, d.samples.iter().enumerate(), |o, (k, s)| {
            let areas = self.ions.iter().filter(|i| i.areas[k].is_some()).count();
            let beside = d.samples.iter().zip(&signals);
            let beside = beside.filter(|(o, _)| o.plex == s.plex && o.role != Role::Blank);
            let beside: Vec<f64> = beside.map(|(_, v)| *v).collect();
            let usual = crate::signal::median_or(&beside, 0.0);
            let low = s.role != Role::Blank && signals[k] < LOW * usual;
            o.raw("{\"name\":").str(&s.name);
            o.raw(",\"plex\":").str(&d.plexes[s.plex]);
            o.raw(",\"channel\":").str(channels[s.channel]);
            o.raw(",\"role\":").str(s.role.name());
            o.raw(",\"areas\":").int(count(areas));
            amount(o.raw(",\"signal\":"), Some(signals[k]));
            o.raw(",\"low\":").raw(yes(low));
            o.raw(",\"factor\":")
                .num(round(self.factors[k], 5))
                .raw("}");
        });
    }

    /// What was accepted, and the decoys the rates were counted on.
    fn totals(&self, o: &mut Out) {
        let all = self.peptides.iter().map(|k| &self.rates.peptides[*k]);
        let decoys = all.filter(|p| p.decoy).count();
        o.raw(",\"accepted\":{\"peptides\":");
        o.int(count(self.peptides.len() - decoys));
        o.raw(",\"peptide_decoys\":").int(count(decoys));
        o.raw(",\"proteins\":").int(count(self.listed().len()));
        let most = self.study.choices.protein_q;
        let good = |g: &&Group| g.q.is_some_and(|q| q <= most);
        let groups = self.found.groups.iter().filter(good);
        o.raw(",\"protein_decoys\":")
            .int(count(groups.filter(|g| g.decoy).count()));
        let left = self.found.groups.iter().filter(|g| !g.decoy && !good(g));
        o.raw(",\"proteins_left\":")
            .int(count(left.count()))
            .raw("}");
    }

    pub(super) fn accession(&self, protein: u32) -> &str {
        &self.study.db.all_proteins()[protein as usize].accession
    }

    /// The share of the residues of a protein that its accepted peptides cover.
    pub(super) fn coverage(&self, protein: u32, peptides: &[usize]) -> f64 {
        let db = &self.study.db;
        let one = &db.all_proteins()[protein as usize];
        let mut seen = vec![false; one.sequence.len()];
        for p in peptides {
            let peptide = self.rates.peptides[self.peptides[*p]].peptide;
            let length = db.sequence(peptide, false).len();
            for (_, start) in db.starts(peptide).filter(|(k, _)| *k == protein) {
                seen[start..start + length].fill(true);
            }
        }
        seen.iter().filter(|s| **s).count() as f64 / seen.len().max(1) as f64
    }

    /// Spectra of a group in each run: its own, and all of its peptides.
    pub(super) fn spectra(&self, g: usize) -> [Vec<usize>; 2] {
        let mut out = [(); 2].map(|()| vec![0; self.study.runs.len()]);
        for i in self.ions_of[g].iter().map(|k| &self.ions[*k]) {
            let own = self.groups_of[i.peptide].len() == 1;
            for (r, n) in i.spectra.iter().enumerate() {
                out[1][r] += n;
                out[0][r] += if own { *n } else { 0 };
            }
        }
        out
    }

    fn protein_json(&self, o: &mut Out, k: usize) {
        let g = &self.found.groups[k];
        let db = &self.study.db;
        o.raw("{\"accessions\":");
        list(o, &g.members, |o, m| {
            o.str(self.accession(*m));
        });
        let first = &db.all_proteins()[g.members[0] as usize];
        o.raw(",\"description\":").str(&first.description);
        o.raw(",\"length\":").int(count(first.sequence.len()));
        o.raw(",\"score\":").num(round(g.score, 3));
        o.raw(",\"q\":").num(round(g.q.unwrap_or(1.0), 6));
        o.raw(",\"peptides\":").int(count(g.peptides.len()));
        o.raw(",\"own\":").int(count(g.own.len()));
        o.raw(",\"only\":").int(count(g.only));
        let coverage = self.coverage(g.members[0], &g.peptides);
        o.raw(",\"coverage\":").num(round(coverage, 4));
        let [own, _] = self.spectra(k);
        counts(o, "spectra", &own);
        let Profile {
            sum,
            abundance,
            ions,
        } = &self.profiles[k];
        counts(o, "areas", ions);
        amounts(o, "sum", sum);
        amounts(o, "abundance", abundance);
        o.raw(",\"explained\":");
        let more = self.found.explained.iter().filter(|e| e.by.contains(&k));
        let each = more.flat_map(|e| e.members.iter().map(move |m| (*m, e.whole)));
        list(o, each, |o, (m, whole)| {
            o.raw("{\"accession\":").str(self.accession(m));
            o.raw(",\"whole\":").raw(yes(whole)).raw("}");
        });
        o.raw("}");
    }

    fn ion_json(&self, o: &mut Out, i: usize, place: &BTreeMap<usize, usize>) {
        let row = &self.ions[i];
        let db = &self.study.db;
        let (peptide, rules, charge) = &row.ion;
        o.raw("{\"sequence\":").str(&db.sequence(*peptide, false));
        o.raw(",\"variable\":");
        list(o, rules, |o, r| {
            o.str(&db.settings().variable[*r].modification.tags.join("|"));
        });
        o.raw(",\"charge\":").int(i64::from(*charge));
        o.raw(",\"mz\":")
            .num(round(db.ion_mz(*peptide, rules, *charge), 5));
        o.raw(",\"q\":")
            .num(round(self.rates.peptides[self.peptides[row.peptide]].q, 6));
        // the listed groups that hold it, by their place in `proteins`; `groups` counts the ones under the limit too
        let of = &self.groups_of[row.peptide];
        o.raw(",\"groups\":").int(count(of.len()));
        o.raw(",\"in_proteins\":");
        list(o, of.iter().filter_map(|g| place.get(g)), |o, g| {
            o.int(count(*g));
        });
        o.raw(",\"proteins\":");
        list(o, db.protein_numbers(*peptide), |o, p| {
            o.str(self.accession(p));
        });
        counts(o, "spectra", &row.spectra);
        amounts(o, "area", &row.areas);
        if self.design.is_some() {
            o.raw(",\"purity\":");
            list(o, &row.purity, |o, p| {
                match p {
                    Some(p) => o.num(round(*p, 3)),
                    None => o.raw("null"),
                };
            });
        }
        o.raw("}");
    }
}
