//! The answer of a batch: `flowbatch/1` (stable keys, no times; `docs/schemi/flowbatch-1.json`) and its text form.

use super::auto_json::{group_tp, parent_json};
use super::batch::{Batch, Walk};
use super::{canonical, Instance};
use crate::json::Out;

/// The steps that write the table of a group, the last one of the plan.
pub(super) const TABLE: [&str; 3] = ["features.gapfill", "features.align", "features.mrm"];

/// The memory a run works in: the budget of one job in MB and how many run at once.
#[derive(Debug, Clone, Copy)]
pub struct Room {
    pub budget_mb: f64,
    pub workers: usize,
}

/// A file of a group: its state and, for a failed one, where and why.
struct FileRow<'a> {
    file: &'a str,
    role: &'a str,
    state: &'static str,
    step: &'a str,
    error_key: &'a str,
}

fn sep(o: &mut Out, k: usize) {
    o.raw(if k > 0 { "," } else { "" });
}

pub(super) fn table_done(w: &Walk) -> bool {
    matches!(w.state, "complete" | "partial")
}

impl Batch {
    /// The files of group `k` in the order of the group.
    fn rows<'a>(&'a self, k: usize) -> Vec<FileRow<'a>> {
        let (g, w) = (&self.auto.groups[k], &self.walks[k]);
        let row = |f: &'a String| {
            let lost = w.failed.iter().find(|l| l.file == *f);
            let state = match lost {
                Some(_) => "error",
                None if !w.begun => "planned",
                None if table_done(w) => "done",
                None => "not processed",
            };
            FileRow {
                file: f,
                role: g
                    .roles
                    .iter()
                    .find(|r| r.file == *f)
                    .map_or("", |r| &r.role),
                state,
                step: lost.map_or("", |l| &l.step),
                error_key: lost.map_or("", |l| &l.error_key),
            }
        };
        g.files.iter().map(row).collect()
    }

    /// The path under the output folder of what the last instance of one of `steps` writes: `<group>/run/<instance>.<ext>`.
    pub(super) fn path_of(&self, k: usize, steps: &[&str], ext: &str) -> Option<String> {
        let g = &self.auto.groups[k];
        let mut back = g.plan.steps.iter().rev();
        let inst = back.find(|s| steps.contains(&s.step.as_str()))?;
        Some(format!("{}/run/{}.{ext}", g.id, inst.id))
    }

    /// The document; `exists` says whether a path of the output folder is there.
    pub fn json(&self, room: Room, exists: &dyn Fn(&str) -> bool) -> String {
        let mut o = Out::default();
        o.raw("{\"schema\":\"flowbatch/1\",\"code\":")
            .int(i64::from(self.code()));
        o.raw(",\"preset\":").str(&self.auto.preset);
        if let Some(p) = &self.auto.tp {
            o.raw(",\"tp\":");
            parent_json(&mut o, p);
        }
        o.raw(",\"groups\":[");
        for k in 0..self.walks.len() {
            sep(&mut o, k);
            self.group_json(&mut o, k, room, exists);
        }
        o.raw("]");
        self.pairs_json(&mut o, exists);
        o.raw(",\"left_out\":[");
        for (k, s) in self.auto.skipped.iter().enumerate() {
            sep(&mut o, k);
            o.raw("{\"file\":").str(&s.file);
            o.raw(",\"reason\":").str(s.reason);
            o.raw(",\"detail\":").str(&s.detail).raw("}");
        }
        let states: Vec<&str> = (0..self.walks.len())
            .flat_map(|k| self.rows(k).into_iter().map(|f| f.state))
            .collect();
        let count = |s: &str| states.iter().filter(|x| **x == s).count();
        let skipped = &self.auto.skipped;
        let unread = skipped.iter().filter(|s| s.reason == "unreadable").count();
        o.raw("],\"totals\":{\"files\":")
            .int((states.len() + skipped.len()) as i64);
        o.raw(",\"done\":").int(count("done") as i64);
        o.raw(",\"error\":").int((count("error") + unread) as i64);
        o.raw(",\"not_processed\":")
            .int(count("not processed") as i64);
        o.raw("}}\n");
        o.0
    }

    fn group_json(&self, o: &mut Out, k: usize, room: Room, exists: &dyn Fn(&str) -> bool) {
        let (g, w) = (&self.auto.groups[k], &self.walks[k]);
        let rows = self.rows(k);
        o.raw("{\"group\":").str(&g.id);
        o.raw(",\"preset\":").str(&g.preset);
        o.raw(",\"reason\":").str(&g.reason).raw(",\"notes\":[");
        for (i, n) in g.notes.iter().enumerate() {
            sep(o, i);
            o.str(n);
        }
        o.raw("]");
        if let Some(t) = &g.tp {
            group_tp(o, t);
        }
        if w.own.is_some() {
            o.raw(",\"own_plan\":true");
        }
        o.raw(",\"state\":").str(w.state).raw(",\"files\":[");
        for (i, f) in rows.iter().enumerate() {
            sep(o, i);
            o.raw("{\"file\":").str(f.file);
            o.raw(",\"role\":").str(f.role);
            o.raw(",\"state\":").str(f.state);
            if f.state == "error" {
                o.raw(",\"step\":").str(f.step);
                o.raw(",\"error_key\":").str(f.error_key);
            }
            o.raw("}");
        }
        o.raw("],\"run\":").str(&format!("{}/run", g.id));
        self.table_json(o, k, &rows, exists);
        self.cells_json(o, k);
        self.preflight_json(o, k, room);
        if let Some(p) = &w.problem {
            o.raw(",\"problem\":{\"instance\":").str(&p.instance);
            o.raw(",\"error_key\":").str(&p.error_key);
            for (i, (name, v)) in p.params.iter().enumerate() {
                o.raw(if i > 0 { "," } else { ",\"params\":{" });
                o.str(name).raw(":").str(v);
            }
            o.raw(if p.params.is_empty() { "}" } else { "}}" });
        }
        retry_json(o, w, &rows);
        o.raw("}");
    }

    fn table_json(&self, o: &mut Out, k: usize, rows: &[FileRow], exists: &dyn Fn(&str) -> bool) {
        let there = |steps: &[&str], ext| self.path_of(k, steps, ext).filter(|p| exists(p));
        let table = there(&TABLE, "mzfeat");
        o.raw(",\"table\":");
        let Some(t) = table.filter(|_| table_done(&self.walks[k])) else {
            o.raw("null");
            return;
        };
        let done = rows.iter().filter(|f| f.state == "done").count();
        o.raw("{\"file\":").str(&t);
        o.raw(",\"files\":").int(done as i64).raw(",\"csv\":");
        // the last one that was written: the table of the products, or the plain one when `tp.link` could not run
        let g = &self.auto.groups[k];
        let exports = g.plan.steps.iter().rev();
        let mut csv = exports
            .filter(|s| s.step == "export.table_csv")
            .map(|s| format!("{}/run/{}.csv", g.id, s.id));
        match csv.find(|p| exists(p)) {
            Some(c) => o.str(&c),
            None => o.raw("null"),
        };
        let mrm = self.walks[k].now.plan.steps.iter().any(is_mrm);
        o.raw(match (done, mrm) {
            (0 | 1, _) => ",\"one_file\":true,\"rt_correction\":\"none: one file\"}",
            (_, true) => ",\"one_file\":false,\"rt_correction\":\"none: MRM\"}",
            _ => ",\"one_file\":false,\"rt_correction\":\"as the plan\"}",
        });
    }

    /// What each cell of the table is: the unit, the algorithm that measured it and where the limits are kept (read from the plan the group ran).
    fn cells_json(&self, o: &mut Out, k: usize) {
        let w = &self.walks[k];
        let steps = &w.now.plan.steps;
        let det = steps
            .iter()
            .find(|s| s.step == "features.detect" || is_mrm(s));
        let resolved = |i: &Instance| {
            let same = |s: &&crate::step::Step| s.id == i.step && s.version == i.version;
            canonical(i, self.reg.iter().find(same)?).ok()
        };
        o.raw(",\"cells\":");
        let found = det
            .filter(|_| table_done(w))
            .and_then(|i| resolved(i).map(|r| (i, r)));
        let Some((inst, r)) = found else {
            o.raw("null");
            return;
        };
        let algorithm = r.algorithm.map(|(id, v)| format!("{id}@{v}"));
        let value = |name: &str| r.params.iter().find(|(n, _)| n == name)?.1.str();
        let base = value("area_base");
        // an area from the foot of the peak is always the trapezoid on the real times
        let from = match base {
            Some("foot") => Some("xic"),
            _ => value("area_from"),
        };
        o.raw("{\"unit\":\"counts x s\",\"algorithm\":")
            .str(&algorithm.unwrap_or_else(|| inst.step_ref()));
        let (area, bounds) = if is_mrm(inst) {
            (
                "chromatogram",
                "apex and width of each peak, in minutes (the .mzfeat)",
            )
        } else {
            (
                "",
                "left and right of each peak, in minutes (the .mzfeatf of each file)",
            )
        };
        o.raw(",\"area_from\":").str(from.unwrap_or(area));
        if let Some(base) = base {
            o.raw(",\"area_base\":").str(base);
        }
        o.raw(",\"bounds\":").str(bounds);
        o.raw(",\"states\":[\"detected\",\"filled\",\"absent\",\"not acquired\",\"error\",\"not processed\"]}");
    }

    fn preflight_json(&self, o: &mut Out, k: usize, room: Room) {
        let g = &self.auto.groups[k];
        let mut files: Vec<(&str, u64)> = Vec::new();
        for f in self.facts.iter().filter(|f| g.files.contains(&f.name)) {
            let known = [&f.container, &f.sha256, &f.name];
            let of = known.into_iter().find(|k| !k.is_empty());
            let file = (of.map_or("", |k| k), f.bytes.unwrap_or(0));
            // the samples of one file each have its size: it counts once
            if !files.contains(&file) {
                files.push(file);
            }
        }
        let bytes: u64 = files.iter().map(|f| f.1).sum();
        let tenth = |mb: f64| (mb * 10.0).round() / 10.0;
        o.raw(",\"preflight\":{\"files\":")
            .int(g.files.len() as i64);
        o.raw(",\"input_mb\":")
            .num(tenth(bytes as f64 / 1_048_576.0));
        o.raw(",\"budget_mb\":").num(room.budget_mb.round());
        o.raw(",\"workers\":").int(room.workers as i64);
        o.raw(",\"align\":");
        match &self.walks[k].align {
            Some(m) => o
                .raw("{\"mb\":")
                .num(tenth(m.mb))
                .raw(",\"via\":")
                .str(m.via)
                .raw("}"),
            None => o.raw("null"),
        };
        o.raw("}");
    }

    /// One line per group, one per file that failed and one per file left out.
    pub fn text(&self) -> String {
        let mut t = String::new();
        for (k, (g, w)) in self.auto.groups.iter().zip(&self.walks).enumerate() {
            let (id, preset, n) = (&g.id, &g.preset, g.files.len());
            t += &format!("{id}  {preset}  {}  {n} files\n", w.state);
            for n in &g.notes {
                t += &format!("  note: {n}\n");
            }
            for f in self.rows(k).iter().filter(|f| f.state == "error") {
                t += &format!("  {}  failed at {}: {}\n", f.file, f.step, f.error_key);
            }
            if let Some(p) = &w.problem {
                let what = if table_done(w) {
                    "the table is written, not done:"
                } else {
                    "group failed"
                };
                t += &format!("  {what} {} {}\n", p.instance, p.error_key);
            }
        }
        t += &self.pairs_text();
        for s in &self.auto.skipped {
            t += &format!("left out  {}  {} {}\n", s.file, s.reason, s.detail);
        }
        t
    }
}

/// The step that measures the transitions of a whole group in one job.
fn is_mrm(i: &Instance) -> bool {
    i.step == "features.mrm"
}

/// What the same command does again for the files that failed.
fn retry_json(o: &mut Out, w: &Walk, rows: &[FileRow]) {
    let lost: Vec<&FileRow> = rows.iter().filter(|f| f.state == "error").collect();
    if lost.is_empty() {
        return;
    }
    o.raw(",\"retry\":{\"files\":[");
    for (k, f) in lost.iter().enumerate() {
        sep(o, k);
        o.raw("{\"file\":").str(f.file);
        o.raw(",\"from\":").str(f.step).raw("}");
    }
    o.raw("],\"then\":[");
    for (k, s) in w.then.iter().enumerate() {
        sep(o, k);
        o.str(s);
    }
    o.raw("],\"command\":\"run the same flow batch command again\"}");
}
