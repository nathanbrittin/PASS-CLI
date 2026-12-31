//! The questions of the Preview box over the files open at the slots (`flowpreview/1`): the plan read from the query, what each file gives (`Part`) and the JSON written
//! from all of them. The cells and their differences are in `flowpreview.rs`; the site, the app and the CLI share both.

use std::collections::HashMap;
use std::sync::Arc;

use crate::error::Result;
use crate::flowpreview::{compare, Blob, Cells, KEEP};
use crate::idxread::ReadAt;
use crate::json::{round, Value};
use crate::jsonb::{text, write, Obj};
use crate::routes::{Query, Routes};

/// The question of one call: the kind, the files by slot, the parent ion when it is asked, the first of the files as the reference.
pub struct Plan {
    pub kind: String,
    pub ks: Vec<u32>,
    mz: Option<f64>,
    /// The half width of the window of the parent: `da`, else `ppm`, else what the scans of each file say (5 ppm at high resolution, 0.5 Da at unit resolution).
    ppm: Option<f64>,
    da: Option<f64>,
    win: f64,
}

/// The answer of `api/flowpreview` over the files open at the slots: "" = not served, "E" + JSON = the user's error (the site, the app and the CLI share it).
pub fn route<R: ReadAt>(slots: &mut HashMap<u32, Routes<R>>, q: &Query) -> Result<String> {
    let p = match plan(q) {
        None => return Ok(String::new()),
        Some(Err(e)) => return Ok(format!("E{e}")),
        Some(Ok(p)) => p,
    };
    let mut parts = Vec::new();
    for &k in &p.ks {
        let Some(r) = slots.get_mut(&k) else {
            return Ok(String::new());
        };
        match p.measure(r)? {
            Some(x) => parts.push(x),
            None => return Ok(String::new()),
        }
    }
    Ok(p.finish(&parts).unwrap_or_default())
}

/// `None` = not this route's; `Some(Err)` = the JSON of the user's error.
pub fn plan(q: &Query) -> Option<std::result::Result<Plan, String>> {
    let kind = q.get("kind")?.to_string();
    let ks = q
        .get("k")?
        .split(',')
        .filter(|x| !x.is_empty())
        .map(|x| x.parse().ok())
        .collect::<Option<Vec<u32>>>()?;
    let num = |name: &str, d: Option<f64>| match q.get(name) {
        Some(v) => v.parse::<f64>().ok().map(Some),
        None => Some(d),
    };
    let (mz, ppm, da, win) = (
        num("mz", None)?,
        num("ppm", None)?,
        num("da", None)?,
        num("win", Some(0.3))?.unwrap_or(0.3),
    );
    if !["signal", "parent", "changes", "group"].contains(&kind.as_str()) || ks.is_empty() {
        let e = Obj::new()
            .put("error", text("not a preview question"))
            .put("error_key", text("err.flowpreview.query"))
            .put("params", Obj::new().done())
            .done();
        return Some(Err(write(&e)));
    }
    Some(Ok(Plan {
        kind,
        ks,
        mz,
        ppm,
        da,
        win,
    }))
}

fn blob_value(b: &Blob) -> Value {
    Obj::new()
        .n("rt", round(b.rt, 3))
        .n("mz", round(b.mz, 4))
        .n("height", round(b.height, 1))
        .i("cells", b.cells as i64)
        .n("rt0", round(b.rt0, 3))
        .n("rt1", round(b.rt1, 3))
        .done()
}

fn side(blobs: &[Blob]) -> Value {
    Obj::new()
        .i("blobs", blobs.len() as i64)
        .put(
            "top",
            Value::Arr(blobs.iter().take(KEEP).map(blob_value).collect()),
        )
        .done()
}

/// What one file gives to a question; the answer is written from the parts of all the files, so a caller opens one file at a time.
pub enum Part {
    Signal(f64, usize),
    Trace(Vec<f64>, Vec<f64>),
    Cells(Arc<Cells>),
}

fn median(mut v: Vec<usize>) -> f64 {
    crate::sortc::slice_ord(&mut v);
    match v.len() {
        0 => 0.0,
        n if n % 2 == 1 => v[n / 2] as f64,
        n => (v[n / 2 - 1] + v[n / 2]) as f64 / 2.0,
    }
}

impl Plan {
    /// What the question reads in one file; `None` = the file has no MS1 scans to read.
    pub fn measure<R: ReadAt>(&self, r: &mut Routes<R>) -> Result<Option<Part>> {
        Ok(match self.kind.as_str() {
            "signal" => r.preview_signal()?.map(|(t, n)| Part::Signal(t, n)),
            "parent" => {
                let Some(mz) = self.mz else { return Ok(None) };
                let tol = match (self.da, self.ppm) {
                    (Some(d), _) => d,
                    (None, Some(p)) => mz * p * 1e-6,
                    (None, None) if r.idx.hr1() => mz * 5e-6,
                    (None, None) => 0.5,
                };
                let (rt, y) = r.preview_trace(mz, tol)?;
                Some(Part::Trace(rt, y))
            }
            _ => r.preview_cells()?.map(Part::Cells),
        })
    }

    /// The JSON of the answer from the parts of the files in the order of the request; `None` = the parts do not fit the question.
    pub fn finish(&self, parts: &[Part]) -> Option<String> {
        let (head, files) = (
            Obj::new()
                .put("schema", text("flowpreview/1"))
                .put("kind", text(&self.kind)),
            |rows: Vec<Value>| Value::Arr(rows),
        );
        match self.kind.as_str() {
            "signal" => {
                let rows = self.ks.iter().zip(parts).map(|(k, p)| match p {
                    Part::Signal(t, n) => Some(
                        Obj::new()
                            .i("k", *k as i64)
                            .n("signal", round(*t, 0))
                            .i("scans", *n as i64)
                            .done(),
                    ),
                    _ => None,
                });
                Some(write(
                    &head
                        .put("files", files(rows.collect::<Option<_>>()?))
                        .done(),
                ))
            }
            "parent" => self.parent(head, parts),
            _ => {
                let cells: Vec<&Arc<Cells>> = parts
                    .iter()
                    .map(|p| {
                        if let Part::Cells(c) = p {
                            Some(c)
                        } else {
                            None
                        }
                    })
                    .collect::<Option<_>>()?;
                if self.kind == "changes" {
                    self.changes(head, &cells)
                } else {
                    Some(write(&head.put("files", files(self.group(&cells))).done()))
                }
            }
        }
    }

    /// The height of the parent in each file near the time of its strongest point over all of them.
    fn parent(&self, head: Obj, parts: &[Part]) -> Option<String> {
        let mz = self.mz?;
        let traces: Vec<(&Vec<f64>, &Vec<f64>)> = parts
            .iter()
            .map(|p| {
                if let Part::Trace(r, y) = p {
                    Some((r, y))
                } else {
                    None
                }
            })
            .collect::<Option<_>>()?;
        let top = traces
            .iter()
            .flat_map(|(rt, y)| rt.iter().zip(y.iter()))
            .fold(
                (0.0, f64::MIN),
                |t, (&r, &y)| if y > t.1 { (r, y) } else { t },
            );
        let rows = self.ks.iter().zip(&traces).map(|(k, (rt, y))| {
            let h = rt
                .iter()
                .zip(y.iter())
                .filter(|(r, _)| (**r - top.0).abs() <= self.win)
                .map(|(_, y)| *y)
                .fold(0.0, f64::max);
            Obj::new().i("k", *k as i64).n("height", round(h, 1)).done()
        });
        Some(write(
            &head
                .n("mz", mz)
                .n("rt", round(top.0, 3))
                .put("files", Value::Arr(rows.collect()))
                .done(),
        ))
    }

    /// What the first file has and the second, the reference, lacks, and the other way.
    fn changes(&self, head: Obj, cells: &[&Arc<Cells>]) -> Option<String> {
        if cells.len() != 2 {
            return None;
        }
        let c = compare(cells[0], cells[1]);
        Some(write(
            &head
                .i("file", self.ks[0] as i64)
                .i("reference", self.ks[1] as i64)
                .put("hr", Value::Bool(cells[0].hr))
                .n("scale", round(c.scale, 4))
                .i("shared", c.shared as i64)
                .put("new", side(&c.more))
                .put("gone", side(&c.less))
                .done(),
        ))
    }

    /// The files of one group of replicates: for each, how many changes it has against the others.
    fn group(&self, cells: &[&Arc<Cells>]) -> Vec<Value> {
        let n = cells.len();
        let mut pair = vec![vec![0usize; n]; n];
        for i in 0..n {
            for j in i + 1..n {
                let c = compare(cells[i], cells[j]);
                pair[i][j] = c.more.len() + c.less.len();
                pair[j][i] = pair[i][j];
            }
        }
        (0..n)
            .map(|i| {
                let mine = median((0..n).filter(|&j| j != i).map(|j| pair[i][j]).collect());
                let others = median(
                    (0..n)
                        .flat_map(|a| (a + 1..n).map(move |b| (a, b)))
                        .filter(|&(a, b)| a != i && b != i)
                        .map(|(a, b)| pair[a][b])
                        .collect(),
                );
                // a file is odd when it has far more changes against the others than they have among themselves
                let odd = n >= 3 && mine >= 20.0_f64.max(5.0 * others);
                Obj::new()
                    .i("k", self.ks[i] as i64)
                    .n("median", mine)
                    .put("odd", Value::Bool(odd))
                    .done()
            })
            .collect()
    }
}
