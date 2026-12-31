//! The figure of an `api/mapcascade&sampled=1` answer (the JSON the page already holds): the lazy figure module of the site and the app's op draw from
//! it, so the text is the same bytes as the route's `fig=svg`.
use super::figure::{svg, Cascade, Ridge};
use crate::error::Error;
use crate::json::{parse, Value};
use base64::Engine;

fn bytes(v: Option<&Value>) -> Result<Vec<u8>, Error> {
    let text = v.and_then(Value::str).unwrap_or("");
    base64::engine::general_purpose::STANDARD
        .decode(text)
        .map_err(|_| Error::new("err.request.badValue").with("name", "body"))
}

/// The SVG of the answer `json` of `api/mapcascade` asked with `sampled=1`.
pub fn from_answer(json: &str) -> Result<String, Error> {
    let bad = || Error::new("err.request.badValue").with("name", "body");
    let a = parse(json.as_bytes())?;
    let num = |k: &str| a.get(k).and_then(Value::f64).ok_or_else(bad);
    let (rt0, rt1) = (num("rt0")?, num("rt1")?);
    let hr = a.get("hr").and_then(Value::bool).unwrap_or(false);
    let sampled = bytes(a.get("sampled"))?;
    let mut traces: Vec<Vec<f32>> = Vec::new();
    let mut heads: Vec<(f64, f64)> = Vec::new();
    for c in a.get("channels").map_or(&[][..], Value::arr) {
        let mz = c.get("mz").and_then(Value::f64).ok_or_else(bad)?;
        let height = c.get("height").and_then(Value::f64).ok_or_else(bad)?;
        let raw = bytes(c.get("data"))?;
        traces.push(
            raw.chunks_exact(4)
                .map(|b| f32::from_le_bytes([b[0], b[1], b[2], b[3]]))
                .collect(),
        );
        heads.push((mz, height));
    }
    let ridges: Vec<Ridge<'_>> = heads
        .iter()
        .zip(&traces)
        .map(|(&(mz, height), trace)| Ridge { mz, height, trace })
        .collect();
    svg(&Cascade {
        rt0,
        rt1,
        hr,
        sampled: (!sampled.is_empty()).then_some(&sampled[..]),
        ridges: &ridges,
    })
    .map_err(|_| bad())
}

#[cfg(test)]
#[path = "figure_json_tests.rs"]
mod tests;
