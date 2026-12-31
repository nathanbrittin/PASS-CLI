//! The two polarities of a batch: when two high-resolution groups differ only by their polarity, their tables are paired once both are done (`features.pair@1` at its
//! defaults: neutral mass and RT). The caller reads the tables and writes `pairs/<positive>_<negative>.csv` and `.pair.json`; which groups go together, the
//! parameters and what `flowbatch/1` says of them are decided here.

use super::auto::Group;
use super::batch::Batch;
use super::batch_json::{table_done, TABLE};
use crate::json::{write_value, Out, Value};
use crate::step::Param;

const STEP: &str = "features.pair";

/// Two tables to pair. The paths are under the output folder; the path of a table is also its name in the document.
#[derive(Debug, Clone)]
pub struct Twins {
    pub pos: String,
    pub neg: String,
    pub csv: String,
    pub doc: String,
    pub params: Vec<(String, Value)>,
}

/// Why two tables have no pairs.
pub(super) struct Failed {
    csv: String,
    error_key: String,
}

impl Batch {
    /// The positive and the negative group of each pair of groups that differ only by the polarity.
    fn both(&self) -> Vec<(usize, usize)> {
        let groups = &self.auto.groups;
        let side = |pol: i8| {
            let all = groups.iter().enumerate();
            all.filter(move |(_, g)| g.polarity == pol && g.resolution == "hr")
        };
        let mut out = Vec::new();
        for (k, a) in side(1) {
            let same = |(_, b): &(usize, &Group)| {
                (&a.lc, &a.acquisition, &a.preset) == (&b.lc, &b.acquisition, &b.preset)
            };
            out.extend(side(-1).find(same).map(|(n, _)| (k, n)));
        }
        out
    }

    /// `pairs/<positive>_<negative>`, the start of the two files.
    fn stem(&self, (pos, neg): (usize, usize)) -> String {
        let id = |k: usize| &self.auto.groups[k].id;
        format!("pairs/{}_{}", id(pos), id(neg))
    }

    /// The tables to pair now: both groups have theirs.
    pub fn twins(&self) -> Vec<Twins> {
        let Some(step) = self.registry().iter().find(|s| s.id == STEP) else {
            return Vec::new();
        };
        let given = |p: &Param| Some((p.name.to_string(), p.default.clone()?));
        let params: Vec<_> = step.params.iter().filter_map(given).collect();
        let table = |k: usize| {
            let there = table_done(&self.walks[k]);
            self.path_of(k, &TABLE, "mzfeat").filter(|_| there)
        };
        let work = |both: (usize, usize)| {
            let stem = self.stem(both);
            Some(Twins {
                pos: table(both.0)?,
                neg: table(both.1)?,
                csv: format!("{stem}.csv"),
                doc: format!("{stem}.pair.json"),
                params: params.clone(),
            })
        };
        self.both().into_iter().filter_map(work).collect()
    }

    /// The same as JSON, for the page: `[{"pos","neg","csv","doc","params"}]`.
    pub fn twins_json(&self) -> String {
        let mut o = Out::default();
        o.raw("[");
        for (k, t) in self.twins().iter().enumerate() {
            o.raw(if k > 0 { ",{\"pos\":" } else { "{\"pos\":" });
            o.str(&t.pos).raw(",\"neg\":").str(&t.neg);
            o.raw(",\"csv\":").str(&t.csv).raw(",\"doc\":").str(&t.doc);
            o.raw(",\"params\":");
            write_value(&mut o, &Value::Obj(t.params.clone()));
            o.raw("}");
        }
        o.raw("]");
        o.0
    }

    /// The pairing that writes `csv` failed: its groups keep their tables.
    pub fn twins_failed(&mut self, csv: &str, error_key: &str) {
        self.unpaired.push(Failed {
            csv: csv.into(),
            error_key: error_key.into(),
        });
    }

    pub(super) fn pairing_stopped(&self) -> bool {
        self.unpaired
            .iter()
            .any(|f| f.error_key == "err.flow.cancelled")
    }

    /// `"pairs"` of the document; nothing when no two groups go together.
    pub(super) fn pairs_json(&self, o: &mut Out, exists: &dyn Fn(&str) -> bool) {
        let both = self.both();
        if both.is_empty() {
            return;
        }
        o.raw(",\"pairs\":[");
        for (k, b) in both.into_iter().enumerate() {
            let stem = self.stem(b);
            let group = |k: usize| &self.auto.groups[k].id;
            o.raw(if k > 0 { ",{" } else { "{" });
            o.raw("\"positive\":").str(group(b.0));
            o.raw(",\"negative\":").str(group(b.1));
            // A skipped pairing can still have files from an earlier run.
            let csv = format!("{stem}.csv");
            let failure = self.unpaired.iter().find(|f| f.csv == csv);
            let ready =
                failure.is_none() && table_done(&self.walks[b.0]) && table_done(&self.walks[b.1]);
            for (name, ext) in [("csv", "csv"), ("pair", "pair.json")] {
                let path = format!("{stem}.{ext}");
                o.raw(",").str(name).raw(":");
                match ready && exists(&path) {
                    true => o.str(&path),
                    false => o.raw("null"),
                };
            }
            if let Some(f) = failure {
                o.raw(",\"error_key\":").str(&f.error_key);
            }
            o.raw("}");
        }
        o.raw("]");
    }

    /// One line per pair of groups for the text answer.
    pub(super) fn pairs_text(&self) -> String {
        let mut t = String::new();
        for f in &self.unpaired {
            t += &format!("both polarities  failed: {}\n", f.error_key);
        }
        for w in self.twins() {
            if !self.unpaired.iter().any(|f| f.csv == w.csv) {
                t += &format!("both polarities  {}\n", w.csv);
            }
        }
        t
    }
}

#[cfg(test)]
#[path = "batch_pairs_tests.rs"]
mod tests;
