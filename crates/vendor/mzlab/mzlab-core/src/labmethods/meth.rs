//! A standalone Thermo `.meth` as a loaded method: its `method/1` document (`method_raw::meth::from_meth`) read back into the `Method` a `.dam` gives,
//! so `check_against` compares both the same way. Only what the file holds becomes a field: an unknown value is absent, never 0.

use crate::error::Result;
use crate::json::Value;
use crate::methodinfo::{Experiment, Kind, Lc, Method, Transition};

/// The method of a `.meth` file (`bytes`) named `name`.
#[cfg(feature = "thermo")]
pub fn read(name: &str, bytes: Vec<u8>) -> Result<Method> {
    let doc = crate::method_raw::meth::from_meth(bytes, name, None)?;
    from_doc(name, &crate::json::parse(doc.as_bytes())?)
}

fn nums(v: Option<&Value>) -> Vec<f64> {
    v.map_or_else(Vec::new, |a| {
        a.arr().iter().filter_map(Value::f64).collect()
    })
}

fn transition(t: &Value) -> Option<Transition> {
    let n = |k: &str| t.get(k).and_then(Value::f64);
    Some(Transition {
        q1: n("q1")?,
        q3: n("q3")?,
        dwell: n("dwell_ms").unwrap_or(0.0),
        name: t.get("name").and_then(Value::str).unwrap_or("").to_string(),
        ce: n("ce_eV"),
        dp: n("dp_V"),
        ep: n("ep_V"),
        cep: n("cep_V"),
        cxp: n("cxp_V"),
        window_s: None,
    })
}

/// The polarities the experiments (and their transitions) declare, as `positive` / `negative`, sorted; a value that is neither is left out.
fn polarities(periods: &[Value]) -> Vec<&'static str> {
    let mut polarity: Vec<&'static str> = Vec::new();
    for e in periods
        .iter()
        .flat_map(|p| p.get("experiments").map_or(&[][..], Value::arr))
    {
        let own = e.get("polarity").and_then(Value::str);
        let rows = e
            .get("transitions")
            .map_or(&[][..], Value::arr)
            .iter()
            .filter_map(|t| t.get("polarity").and_then(Value::str));
        for p in own.into_iter().chain(rows) {
            let low = p.trim().to_ascii_lowercase();
            let name = if low.starts_with("pos") {
                "positive"
            } else if low.starts_with("neg") {
                "negative"
            } else {
                continue;
            };
            if !polarity.contains(&name) {
                polarity.push(name);
            }
        }
    }
    crate::sortc::slice_ord(&mut polarity);
    polarity
}

/// The `Method` of a `method/1` document: the experiments of `ms.periods[]` (transitions make an MRM one, else a scan with its m/z range,
/// CE in eV and fixed precursor) and the run time of the LC. The normalised CE (`nce`, a percent) is not an energy in eV and is left out.
pub fn from_doc(name: &str, doc: &Value) -> Result<Method> {
    let mut experiments = Vec::new();
    let periods = doc
        .get("ms")
        .and_then(|m| m.get("periods"))
        .map_or(&[][..], Value::arr);
    for e in periods
        .iter()
        .flat_map(|p| p.get("experiments").map_or(&[][..], Value::arr))
    {
        let tr: Vec<Transition> = e
            .get("transitions")
            .map_or(&[][..], Value::arr)
            .iter()
            .filter_map(transition)
            .collect();
        let kind = if tr.is_empty() {
            let r = nums(e.get("mz"));
            Kind::Scan {
                range: (r.len() == 2).then(|| [r[0], r[1]]),
                ce: nums(e.get("ce_eV")),
                ces: nums(e.get("ces_eV")),
                dp: nums(e.get("dp_V")),
                precursor: e.get("precursor_mz").and_then(Value::f64),
                code: None,
            }
        } else {
            Kind::Mrm(tr)
        };
        experiments.push(Experiment {
            index: experiments.len(),
            period: 0,
            kind,
            damaged: vec![],
            fill: None,
            q1_resolution: None,
        });
    }
    let polarity = polarities(periods);
    let run_time = doc
        .get("lc")
        .and_then(|l| l.get("duration_min"))
        .and_then(Value::f64);
    let lc = run_time.map(|t| Lc {
        gradient: vec![],
        flow: None,
        b0: None,
        run_time: Some(t),
        pda: Default::default(),
        channels: vec![],
        oven: None,
        src: vec![],
    });
    Ok(Method {
        name: name.to_string(),
        experiments,
        lc,
        maker: "Thermo",
        polarity,
        ..Default::default()
    })
}

#[cfg(test)]
#[path = "meth/tests.rs"]
mod tests;
