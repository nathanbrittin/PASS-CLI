//! The scan table as the JSON rows of `SCAN_COLUMNS` (what the `.mzidx` stores), written straight from the rows: `Table::rows_json` for a table that stays, `Table::drain_json` when
//! the rows can be freed as they are written.

use super::{Row, Table, Where};
use crate::error::Result;
use crate::json::Out;

/// Columns 21 (type), 22 (mobility `[value, unit]`), 23 (fill time in ms) and 24 (end time of a combined spectrum, minutes) only for the scans that have one,
/// so an index without any stays as it was: a column before the last one that is set is written as `null`.
fn tail_columns(o: &mut Out, r: &Row) {
    if r.kind.is_none() && r.mob.is_none() && r.fill.is_none() && r.rt_end.is_none() {
        return;
    }
    o.raw(",");
    match r.kind {
        Some(k) => o.str(k),
        None => o.raw("null"),
    };
    if r.mob.is_none() && r.fill.is_none() && r.rt_end.is_none() {
        return;
    }
    match r.mob {
        Some((v, u)) => {
            o.raw(",[");
            py_float(o, v);
            o.raw(",").str(u).raw("]");
        }
        None => {
            o.raw(",null");
        }
    }
    match r.fill {
        // the `f32` as its shortest text (12.5, not 12.5000000149): the reader parses it back to the same `f32`
        Some(f) => {
            o.raw(&format!(",{f:?}"));
        }
        None if r.rt_end.is_some() => {
            o.raw(",null");
        }
        None => {}
    }
    if let Some(e) = r.rt_end {
        o.raw(",");
        py_float(o, e);
    }
}

fn py_float(o: &mut Out, v: f64) {
    if !v.is_finite() {
        o.raw("null");
        return;
    }
    let s = format!("{v:?}");
    if let Some((m, e)) = s.split_once('e') {
        let n: i32 = e.parse().unwrap_or(0);
        o.raw(&format!(
            "{m}e{}{:02}",
            if n < 0 { '-' } else { '+' },
            n.abs()
        ));
    } else {
        o.raw(&s);
    }
}

fn opt(o: &mut Out, v: Option<f64>) {
    match v {
        Some(x) => py_float(o, x),
        None => {
            o.raw("null");
        }
    }
}

/// Size of the pieces in which `drain_json` writes.
const PIECE: usize = 1 << 20;
/// Room kept above `PIECE` for the row that crosses it, so that a piece never doubles.
const SLACK: usize = 1 << 16;

impl Table {
    /// The rows of `SCAN_COLUMNS` as compact JSON (`json.dumps(rows, separators=(",", ":"))`); a row of a vendor file (`k` set) starts with
    /// `[membro,offset,length]` or `null`, and `k` (version 2, `docs/agenti/mzidx.md`).
    pub fn rows_json(&self) -> String {
        let mut o = Out::default();
        o.raw("[");
        for (i, r) in self.rows.iter().enumerate() {
            o.raw(if i > 0 { ",[" } else { "[" });
            write_row(&mut o, r);
        }
        o.raw("]");
        o.0
    }

    /// `rows_json` that frees each row as soon as it is written, and the four columns the index builder needs
    /// (levels, polarities, RT, TIC): the rows and their JSON never coexist whole, which is a third of the peak for a run of 100000 scans.
    /// The JSON is written in pieces of about `PIECE` bytes and joined at the end, when the rows are gone: a vector that doubles would hold the old and
    /// the new buffer together at the point where it is largest.
    pub fn drain_json(&mut self) -> (String, Columns) {
        let c = self.columns();
        let mut pieces: Vec<String> = Vec::new();
        // the sink never fails, so neither does the drain
        let _ = self.drain_pieces(&mut |_| None, &mut |p| {
            pieces.push(std::mem::replace(p, String::with_capacity(PIECE + SLACK)));
            Ok(())
        });
        let mut all = String::with_capacity(pieces.iter().map(String::len).sum());
        for p in pieces {
            all.push_str(&p);
        }
        (all, c)
    }

    /// The columns of the rows.
    pub(crate) fn columns(&self) -> Columns {
        Columns {
            level: self.rows.iter().map(|r| r.level).collect(),
            polarity: self.rows.iter().map(|r| r.polarity).collect(),
            rt: self.rows.iter().map(|r| r.rt).collect(),
            tic: self.rows.iter().map(|r| r.tic).collect(),
        }
    }

    /// The bytes of `rows_json` given to `sink` in pieces of about `PIECE`, each row freed as it is written. `at` gives the place of row `i` of a vendor
    /// file at that moment, so no row holds one. The sink may take the text; what it leaves is cleared and used again.
    pub(crate) fn drain_pieces(
        &mut self,
        at: &mut dyn FnMut(usize) -> Option<Box<Where>>,
        sink: &mut dyn FnMut(&mut String) -> Result<()>,
    ) -> Result<()> {
        let mut o = Out(String::with_capacity(PIECE + SLACK));
        o.raw("[");
        for (i, mut r) in std::mem::take(&mut self.rows).into_iter().enumerate() {
            if o.0.len() >= PIECE {
                sink(&mut o.0)?;
                o.0.clear();
            }
            o.raw(if i > 0 { ",[" } else { "[" });
            if let Some(place) = at(i) {
                r.at = Some(place);
            }
            write_row(&mut o, &r);
        }
        o.raw("]");
        sink(&mut o.0)
    }
}

/// The columns of the scan table that the index builder reads (`mzidx::ScanTable`).
#[derive(Debug, Default)]
pub struct Columns {
    pub level: Vec<u8>,
    pub polarity: Vec<i8>,
    pub rt: Vec<f64>,
    pub tic: Vec<f64>,
}

/// One row as the JSON array of `SCAN_COLUMNS` (without the separator before it).
fn write_row(o: &mut Out, r: &Row) {
    write_where(o, r);
    o.raw(",").int(r.level as i64).raw(",");
    py_float(o, r.rt);
    o.raw(",").int(r.polarity as i64).raw(",");
    py_float(o, r.tic);
    o.raw(",");
    opt(o, r.d().precursor);
    o.raw(",");
    opt(o, r.d().ce);
    o.raw(",")
        .str(&r.filter)
        .raw(if r.profile { ",true," } else { ",false," });
    match r.parent {
        Some(p) => o.int(p as i64),
        None => o.raw("null"),
    };
    o.raw(",");
    match r.d().iso {
        Some((a, b)) => {
            o.raw("[");
            py_float(o, a);
            o.raw(",");
            py_float(o, b);
            o.raw("]");
        }
        None => {
            o.raw("null");
        }
    }
    o.raw(",");
    match &r.d().act {
        Some(a) => o.str(a),
        None => o.raw("null"),
    };
    o.raw(",");
    opt(o, r.res);
    o.raw(",").str(r.an).raw(",");
    opt(o, r.d().pint);
    o.raw(",");
    match &r.d().path {
        Some(p) => {
            o.raw("[");
            for (j, (m, a, c)) in p.iter().enumerate() {
                if j > 0 {
                    o.raw(",");
                }
                o.raw("[");
                py_float(o, *m);
                o.raw(",").str(a).raw(",");
                py_float(o, *c);
                o.raw("]");
            }
            o.raw("]");
        }
        None => {
            o.raw("null");
        }
    }
    write_precs(o, r);
    match r.d().charge {
        Some(c) => o.int(c),
        None => o.raw("null"),
    };
    o.raw(",").str(&r.native);
    tail_columns(o, r);
    o.raw("]");
}

/// The precursors of a row as the JSON list of objects, followed by the comma that goes before the next column.
fn write_precs(o: &mut Out, r: &Row) {
    o.raw(",[");
    for (j, e) in r.d().precs.iter().enumerate() {
        if j > 0 {
            o.raw(",");
        }
        o.raw("{\"target\":");
        opt(o, e.target);
        o.raw(",\"lo\":");
        opt(o, e.lo);
        o.raw(",\"hi\":");
        opt(o, e.hi);
        o.raw(",\"selected\":");
        opt(o, e.selected);
        o.raw(",\"charge\":");
        match e.charge {
            Some(c) => o.int(c),
            None => o.raw("null"),
        };
        o.raw(",\"ref\":");
        match &e.refer {
            Some(s) => o.str(s),
            None => o.raw("null"),
        };
        o.raw(",\"act\":");
        match e.act {
            Some(s) => o.str(s),
            None => o.raw("null"),
        };
        o.raw(",\"ce\":");
        opt(o, e.ce);
        o.raw(",\"pint\":");
        opt(o, e.pint);
        o.raw("}");
    }
    o.raw("],");
}

/// Where the scan lies: the span of the mzML, or the place in a vendor file set.
fn write_where(o: &mut Out, r: &Row) {
    match r.at.as_deref().map(|d| (d.k, d.position)) {
        None => o.int(r.start as i64).raw(",").int(r.end as i64),
        Some((k, None)) => o.raw("null,").int(k as i64),
        Some((k, Some(p))) => {
            let (m, n) = (i64::from(p.membro), i64::from(p.length));
            o.raw("[")
                .int(m)
                .raw(",")
                .int(p.offset as i64)
                .raw(",")
                .int(n)
                .raw("],")
                .int(k as i64)
        }
    };
}
