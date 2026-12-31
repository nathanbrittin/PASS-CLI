//! `mzlab-cli quant dia`: the precursors of a library, or of a FASTA file, in one or more DIA runs, as `peptide-dia/1` or as a CSV. The site, the app and
//! the CLI answer with these bytes; the number of threads does not change them.

use std::collections::BTreeMap;

use super::asked::{Asked, Digestion, Shape};
use super::assay::{Assay, Ion};
use super::library::Library;
use super::merged::First;
use super::proteins::{proteins, Protein};
use super::run::{Found, Report};
use super::together::{together, Row};
use super::{table, MODEL};
use crate::error::Result;
use crate::idxread::ReadAt;
use crate::json::{round, Out};
use crate::pepsearch::route::{count, list, unpacked, Proteins};
use crate::pepsearch::{Database, Fasta};
use crate::routes::{Query, Routes};

/// One run of the experiment.
pub struct Run<R: ReadAt> {
    /// The name of its file, for the answer.
    pub name: String,
    pub routes: Routes<R>,
}

/// How far the work is, from 0 to 1. `false` stops it.
pub type Step<'a> = &'a mut dyn FnMut(f64) -> bool;

/// Share of the time a run takes without a library, over the one it takes with it.
const FREE: f64 = 4.0;

/// Where the precursors came from.
struct Source {
    fasta: bool,
    name: String,
    sha256: String,
    /// Peptides of the FASTA file or precursors of the library.
    entries: usize,
    /// What could not be used, by reason.
    left: BTreeMap<&'static str, usize>,
}

struct Done {
    asked: Asked,
    source: Source,
    assays: Vec<Assay>,
    /// Name, SHA-256 of the file when the index has it, what was found.
    runs: Vec<(String, Option<String>, Report)>,
    rows: Vec<Row>,
    proteins: Vec<Protein>,
    /// What the quantities of each run are multiplied by for the proteins.
    factors: Vec<f64>,
}

fn words<'a>(o: &mut Out, items: impl IntoIterator<Item = &'a String>) {
    list(o, items, |o, t| {
        o.str(t);
    });
}

/// `y7`, `b4^2`.
pub(super) fn named(i: &Ion) -> String {
    let side = if i.first { 'b' } else { 'y' };
    match i.charge {
        1 => format!("{side}{}", i.number),
        z => format!("{side}{}^{z}", i.number),
    }
}

fn starts(text: &[u8]) -> bool {
    text.iter().find(|b| !b.is_ascii_whitespace()) == Some(&b'>')
}

/// Whether a file, plain or gzip, is a FASTA file; else it is read as a library.
pub fn is_fasta(bytes: &[u8]) -> Result<bool> {
    Ok(starts(&unpacked(bytes)?))
}

/// The precursors of `known` (a table of transitions, or a FASTA file; plain or gzip) in all the runs.
pub fn extraction<R: ReadAt>(
    runs: &mut [Run<R>],
    q: &Query,
    known: &Proteins,
    threads: usize,
    step: Step,
) -> Result<String> {
    let text = unpacked(known.bytes)?;
    let fasta = starts(&text);
    let asked = Asked::of(q, fasta, threads)?;
    let mut source = Source {
        fasta,
        name: known.name.to_string(),
        sha256: crate::budget::sha256_hex(known.bytes),
        entries: 0,
        left: BTreeMap::new(),
    };
    let (assays, reports, first) = match &asked.digestion {
        Some(d) => free(runs, &text, (&asked, d), &mut source, step)?,
        None => {
            let library = Library::read(&text)?;
            source.entries = library.assays.len();
            source.left = library.left;
            if library.decoys > 0 {
                source.left.insert("decoys", library.decoys);
            }
            let reports = with(runs, &library.assays, &asked, 0.0, step)?;
            (library.assays, reports, None)
        }
    };
    let limit = asked.params.q;
    let (mut rows, mut sequences) = together(&assays, &reports.iter().collect::<Vec<_>>(), limit);
    if let Some(first) = first {
        sequences = first.rates(&assays, &mut rows);
    }
    let (factors, proteins) = proteins(&assays, &sequences, &rows, reports.len(), &asked.choices);
    let sha = |r: &Run<R>| {
        let v = r.routes.idx.source.get("sha256");
        v.and_then(|v| v.str()).map(String::from)
    };
    let runs = runs.iter().zip(reports);
    let done = Done {
        runs: runs.map(|(r, p)| (r.name.clone(), sha(r), p)).collect(),
        asked,
        source,
        assays,
        rows,
        proteins,
        factors,
    };
    let answer = done.json();
    match done.asked.shape {
        Shape::Json => Ok(answer),
        Shape::Csv(t) => table::csv(&answer, t),
    }
}

/// Every run with the same library. `from`: the share of the work already done.
fn with<R: ReadAt>(
    runs: &mut [Run<R>],
    assays: &[Assay],
    asked: &Asked,
    from: f64,
    step: Step,
) -> Result<Vec<Report>> {
    let each = (1.0 - from) / runs.len().max(1) as f64;
    let mut out = vec![];
    for (k, r) in runs.iter_mut().enumerate() {
        let told = &mut |d: f64| step(from + each * (k as f64 + d));
        out.push(r.routes.peptide_dia(assays, &asked.params, told)?);
    }
    Ok(out)
}

/// Each run alone; then, for more than one, what they found together is the library of all.
fn free<R: ReadAt>(
    runs: &mut [Run<R>],
    text: &[u8],
    (asked, d): (&Asked, &Digestion),
    source: &mut Source,
    step: Step,
) -> Result<(Vec<Assay>, Vec<Report>, Option<First>)> {
    let fasta = Fasta::read(text)?;
    source
        .left
        .extend([("damaged", fasta.damaged.len()), ("decoys", fasta.decoys)]);
    let db = Database::new(fasta, &d.settings)?;
    source.entries = db.len();
    (source.left).extend([("noDecoy", db.left.no_decoy), ("residue", db.left.unknown)]);
    source.left.retain(|_, n| *n > 0);
    let share = match runs.len() {
        1 => 1.0,
        _ => FREE / (FREE + 1.0),
    };
    let each = share / runs.len().max(1) as f64;
    let mut found = vec![];
    for (k, r) in runs.iter_mut().enumerate() {
        let told = &mut |d: f64| step(each * (k as f64 + d));
        found.push(r.routes.peptide_dia_free(&db, &asked.params, told)?);
    }
    if found.len() == 1 {
        return Ok(found.remove(0)).map(|(a, r)| (a, vec![r], None));
    }
    let all: Vec<_> = found.iter().map(|(a, r)| (a.as_slice(), r)).collect();
    let (library, first) = First::of(&all, asked.params.q)?;
    if library.assays.is_empty() {
        let none = |(_, r): (_, Report)| Report { found: vec![], ..r };
        return Ok((vec![], found.into_iter().map(none).collect(), None));
    }
    drop(found);
    let reports = with(runs, &library.assays, asked, share, step)?;
    Ok((library.assays, reports, Some(first)))
}

impl Done {
    fn json(&self) -> String {
        let mut o = Out(String::from("{\"schema\":"));
        o.str("peptide-dia/1").raw(",\"model\":").str(MODEL);
        o.raw(",\"mzlab\":").str(crate::cite::VERSION);
        o.raw(",\"source\":");
        self.source_json(&mut o);
        o.raw(",\"settings\":");
        self.settings_json(&mut o);
        o.raw(",\"runs\":");
        list(
            &mut o,
            self.runs.iter().zip(&self.factors),
            |o, ((name, sha, r), factor)| {
                o.raw("{\"name\":").str(name).raw(",\"sha256\":");
                match sha {
                    Some(s) => o.str(s),
                    None => o.raw("null"),
                };
                o.raw(",\"factor\":").num(round(*factor, 6));
                self.run_json(o, r);
            },
        );
        o.raw(",\"precursors\":");
        // where each accepted precursor is in each run
        let by: Vec<BTreeMap<usize, &Found>> = (self.runs.iter())
            .map(|r| {
                let sure = r.2.found.iter();
                let sure = sure.filter(|f| !f.decoy && f.q <= self.asked.params.q);
                sure.map(|f| (f.assay, f)).collect()
            })
            .collect();
        list(&mut o, &self.rows, |o, row| self.row_json(o, row, &by));
        o.raw(",\"proteins\":");
        list(&mut o, &self.proteins, protein_json);
        o.raw("}");
        o.0
    }

    fn source_json(&self, o: &mut Out) {
        let s = &self.source;
        o.raw("{\"kind\":")
            .str(if s.fasta { "fasta" } else { "library" });
        o.raw(",\"name\":").str(&s.name);
        o.raw(",\"sha256\":").str(&s.sha256);
        o.raw(",\"entries\":").int(count(s.entries));
        o.raw(",\"left\":{");
        for (i, (why, n)) in s.left.iter().enumerate() {
            o.raw(if i > 0 { "," } else { "" });
            o.str(why).raw(":").int(count(*n));
        }
        o.raw("}}");
    }

    fn settings_json(&self, o: &mut Out) {
        let p = &self.asked.params;
        o.raw("{\"fragment_ppm\":").num(p.fragment);
        o.raw(",\"precursor_ppm\":").num(p.survey);
        o.raw(",\"q\":").num(p.q);
        let c = &self.asked.choices;
        o.raw(",\"protein_q\":").num(c.protein_q);
        o.raw(",\"normalized\":")
            .raw(if c.normalize { "true" } else { "false" });
        o.raw(",\"common\":").int(count(c.common));
        if let Some(d) = &self.asked.digestion {
            let s = &d.settings;
            o.raw(",\"enzyme\":").str(s.enzyme.name());
            o.raw(",\"missed\":").int(count(s.missed));
            o.raw(",\"length\":");
            list(o, [s.length.0, s.length.1], |o, n| {
                o.int(count(n));
            });
            o.raw(",\"fixed\":");
            words(o, &d.rules[0]);
            o.raw(",\"variable\":");
            words(o, &d.rules[1]);
            o.raw(",\"max_variable\":").int(count(s.max_variable));
            o.raw(",\"charges\":");
            list(o, [s.charges.0, s.charges.1], |o, z| {
                o.int(i64::from(z));
            });
        }
        o.raw("}");
    }

    fn run_json(&self, o: &mut Out, r: &Report) {
        let sure = |decoy: bool| {
            let all = r.found.iter().filter(|f| f.decoy == decoy);
            count(all.filter(|f| f.q <= self.asked.params.q).count())
        };
        o.raw(",\"windows\":").int(count(r.windows));
        o.raw(",\"outside\":").int(count(r.outside));
        o.raw(",\"shared\":").int(count(r.shared));
        o.raw(",\"accepted\":").int(sure(false));
        o.raw(",\"accepted_decoys\":").int(sure(true));
        // what the first look found the run to be like; none when it found too few
        o.raw(",\"run_like\":");
        const LIKE: [(&str, &str, usize); 7] = [
            ("fragment_ppm", "fragment_ppm", 2),
            ("fragment_shift", "fragment_shift_ppm", 2),
            ("survey_ppm", "precursor_ppm", 2),
            ("survey_shift", "precursor_shift_ppm", 2),
            ("width_turns", "width_scans", 1),
            ("rt_window", "rt_window_min", 3),
            ("rt_spread", "rt_spread_min", 3),
        ];
        let known: Vec<_> = (LIKE.iter())
            .filter_map(|(note, name, d)| Some((name, round(*r.notes.get(note)?, *d))))
            .collect();
        o.raw("{");
        for (i, (name, v)) in known.into_iter().enumerate() {
            o.raw(if i > 0 { "," } else { "" });
            o.str(name).raw(":").num(v);
        }
        o.raw("}}");
    }

    fn row_json(&self, o: &mut Out, row: &Row, by: &[BTreeMap<usize, &Found>]) {
        let a = &self.assays[row.assay];
        o.raw("{\"peptide\":").str(&a.peptide);
        o.raw(",\"sequence\":").str(&a.sequence);
        o.raw(",\"charge\":").int(i64::from(a.charge));
        o.raw(",\"mz\":").num(round(a.mz, 5));
        o.raw(",\"proteins\":");
        words(o, &a.proteins);
        o.raw(",\"score\":").num(round(row.score, 4));
        o.raw(",\"q\":").num(round(row.q, 6));
        o.raw(",\"peptide_q\":").num(round(row.peptide_q, 6));
        o.raw(",\"ions\":");
        list(o, a.ions.iter().enumerate(), |o, (k, i)| {
            o.raw("{\"name\":").str(&named(i));
            o.raw(",\"mz\":").num(round(i.mz, 5));
            o.raw(",\"share\":").num(round(f64::from(i.share), 4));
            let summed = row.ions.contains(&k);
            o.raw(",\"summed\":")
                .raw(if summed { "true}" } else { "false}" });
        });
        o.raw(",\"runs\":");
        list(
            o,
            by.iter().zip(&row.quantity),
            |o, (found, quantity)| match found.get(&row.assay) {
                Some(f) => found_json(o, f, *quantity),
                None => {
                    o.raw("null");
                }
            },
        );
        o.raw("}");
    }
}

fn protein_json(o: &mut Out, p: &Protein) {
    o.raw("{\"accessions\":");
    words(o, &p.accessions);
    o.raw(",\"score\":").num(round(p.score, 4));
    o.raw(",\"q\":").num(round(p.q, 6));
    o.raw(",\"peptides\":").int(count(p.peptides));
    o.raw(",\"own\":").int(count(p.own));
    o.raw(",\"precursors\":");
    list(o, &p.profile.ions, |o, n| {
        o.int(count(*n));
    });
    for (name, of) in [
        (",\"abundance\":", &p.profile.abundance),
        (",\"sum\":", &p.profile.sum),
    ] {
        o.raw(name);
        list(o, of, |o, v| {
            match v {
                Some(v) => o.num(round(*v, 1)),
                None => o.raw("null"),
            };
        });
    }
    o.raw("}");
}

fn found_json(o: &mut Out, f: &Found, quantity: Option<f64>) {
    let some = |o: &mut Out, v: Option<f64>, d: usize| {
        match v {
            Some(v) => o.num(round(v, d)),
            None => o.raw("null"),
        };
    };
    o.raw("{\"rt\":").num(round(f.rt, 4));
    o.raw(",\"scan\":").int(f.scan);
    o.raw(",\"expected\":");
    some(o, f.expected, 4);
    o.raw(",\"score\":").num(round(f.score, 4));
    o.raw(",\"q\":").num(round(f.q, 6));
    o.raw(",\"quantity\":");
    some(o, quantity, 1);
    if let Some(m) = &f.measured {
        o.raw(",\"from\":").num(round(m.rt.0, 4));
        o.raw(",\"to\":").num(round(m.rt.2, 4));
        o.raw(",\"width\":").num(round(m.width, 4));
        o.raw(",\"survey\":").num(round(m.survey, 1));
        let mut each = |name: &str, d: usize, of: &dyn Fn(&super::measure::Area) -> f64| {
            o.raw(name);
            list(o, &m.ions, |o, i| {
                o.num(round(of(i), d));
            });
        };
        each(",\"areas\":", 1, &|i| i.area);
        each(",\"cut\":", 3, &|i| i.cut);
        each(",\"follows\":", 3, &|i| i.follows);
    }
    o.raw("}");
}

#[cfg(test)]
#[path = "route_tests.rs"]
mod tests;
