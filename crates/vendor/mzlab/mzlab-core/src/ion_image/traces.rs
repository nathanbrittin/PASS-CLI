//! The image of a transition: an MRM run of an imaging source (DESI) has no scans, but the traces of the stage give the place of every point of its
//! transitions. The site's engine reads the traces (`trace_places`) and its module `raw` makes the image (`places_image`); app and CLI run both here.

use super::{bad, raster, Cell, Head};
use crate::error::{Error, Result};
use crate::json::{decode_f32, encode_f32, parse, Out, Value};
use crate::mzmlhead::{Chrom, Mzml};
use crate::routes::Query;

/// The ids of the two traces of the stage, before ` function=N`: those of the Waters reader.
const STAGE: [&str; 2] = ["Aim X Position", "Aim Y Position"];
/// Times of one point in two traces of a file differ by less than this (min): its rounding, far under the shortest dwell.
const SAME: f64 = 1e-5;
/// The numbers of one point in `places`: x, y, intensity, total of the transitions, time.
const WIDTH: usize = 5;

/// The function an id names (`… function=1 offset=0`).
fn function(id: &str) -> Option<&str> {
    id.split(' ').find_map(|w| w.strip_prefix("function="))
}

/// Whether the chromatograms with these ids hold the traces of a stage.
pub fn has_stage<'a>(ids: impl Iterator<Item = &'a str> + Clone) -> bool {
    STAGE
        .iter()
        .all(|n| ids.clone().any(|id| id.starts_with(n)))
}

/// `y` of the trace `c` at each of the times `at`; `None` where it has no point.
fn on<M: crate::idxread::ReadAt>(
    m: &mut Mzml<M>,
    c: &Chrom,
    at: &[f64],
) -> Result<Vec<Option<f64>>> {
    let (t, y) = m.chromatogram(c)?;
    let mut points = t.iter().zip(&y).peekable();
    let mut one = |t0: f64| {
        while points.next_if(|(t, _)| **t < t0 - SAME).is_some() {}
        points.next_if(|(t, _)| **t <= t0 + SAME).map(|(_, y)| *y)
    };
    Ok(at.iter().map(|t| one(*t)).collect())
}

/// The points of the transition `tr` (`id` of `/api/mrm`), or with `tr=all` of the sum of all, each at its place: the text `places_image` reads.
/// The totals are read only for `all` and for `norm=tic`.
#[allow(clippy::cast_possible_truncation)] // the positions and the counts of the file are 32-bit numbers
pub fn trace_places<M: crate::idxread::ReadAt>(
    m: &mut Mzml<M>,
    chroms: &[Chrom],
    q: &Query,
) -> Result<String> {
    let tr = q.some("tr").unwrap_or("all");
    let one = match tr {
        "all" => None,
        id => {
            let found = chroms
                .iter()
                .find(|c| c.kind == "srm" && c.index.to_string() == id);
            Some(found.ok_or_else(|| bad("tr", id))?)
        }
    };
    let mut cells: Vec<f32> = Vec::new();
    for cx in chroms.iter().filter(|c| c.id.starts_with(STAGE[0])) {
        let f = function(&cx.id);
        let cy = chroms
            .iter()
            .find(|c| c.id.starts_with(STAGE[1]) && function(&c.id) == f);
        let Some(cy) = cy.filter(|_| one.is_none_or(|c| function(&c.id) == f)) else {
            continue;
        };
        let (t, x) = m.chromatogram(cx)?;
        let y = on(m, cy, &t)?;
        let mut total = vec![None::<f64>; t.len()];
        if one.is_none() || q.some("norm") == Some("tic") {
            for c in chroms
                .iter()
                .filter(|c| c.kind == "srm" && function(&c.id) == f)
            {
                for (s, v) in total.iter_mut().zip(on(m, c, &t)?) {
                    *s = v.map(|v| v + s.unwrap_or(0.0)).or(*s);
                }
            }
        }
        let v = match one {
            Some(c) => on(m, c, &t)?,
            None => total.clone(),
        };
        for i in 0..t.len() {
            if let (Some(y), Some(v)) = (y[i], v[i]) {
                cells.extend([x[i], y, v, total[i].unwrap_or(0.0), t[i]].map(|v| v as f32));
            }
        }
    }
    let mut o = Out::default();
    o.raw("{\"transition\":");
    match one {
        Some(c) => {
            o.raw("{\"id\":")
                .int(c.index as i64)
                .raw(",\"q1\":")
                .opt(c.q1);
            o.raw(",\"q3\":")
                .opt(c.q3)
                .raw(",\"name\":")
                .str(&c.name)
                .raw("}");
        }
        None => {
            o.str("all");
        }
    }
    o.raw(",\"cells\":\"");
    encode_f32(&cells, &mut o.0);
    o.raw("\"}");
    Ok(o.0)
}

/// The image of the points `places` (`trace_places`); `norm=tic` divides each by the total of the transitions at its time.
#[allow(clippy::cast_precision_loss)] // the number of a point
pub fn places_image(places: &str, q: &Query) -> Result<String> {
    let tic = super::share(q)?;
    let v = parse(places.as_bytes())?;
    let cells = v.get("cells").and_then(Value::str).and_then(decode_f32);
    let cells = cells
        .filter(|c| !c.is_empty())
        .ok_or_else(|| Error::new("err.image.none"))?;
    let mut points = Vec::with_capacity(cells.len() / WIDTH);
    let mut times = Vec::with_capacity(cells.len() / WIDTH);
    for (k, c) in cells.chunks_exact(WIDTH).enumerate() {
        let [x, y, v, total] = [c[0], c[1], c[2], c[3]].map(f64::from);
        points.push(Cell {
            scan: k,
            x,
            y,
            v,
            total,
        });
        times.push(c[4]);
    }
    // `trace_places` wrote this member first: its text goes on as it is
    let end = places.find(",\"cells\"").unwrap_or(1);
    let head = Head {
        what: format!("null,\"mz\":null,\"tol\":null,{}", &places[1..end]),
        tic,
        mm: true,
        place: String::new(),
    };
    Ok(raster(&head, &points, Some(&times)))
}

/// The image of a transition in one step: the app and the CLI.
pub fn trace_image<M: crate::idxread::ReadAt>(
    m: &mut Mzml<M>,
    chroms: &[Chrom],
    q: &Query,
) -> Result<String> {
    super::share(q)?;
    places_image(&trace_places(m, chroms, q)?, q)
}

#[cfg(test)]
#[path = "traces_tests.rs"]
mod tests;
