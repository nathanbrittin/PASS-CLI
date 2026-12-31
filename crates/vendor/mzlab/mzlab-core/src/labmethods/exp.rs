//! A Waters MassLynx method (`.EXP`, plain text) as a loaded method: the `Method` a `.dam` gives, so `check_against` compares both the same way.
//! One `Key,value` per line: a `GENERAL INFORMATION` block, then one `FUNCTION n` block per function (`docs/agenti/method-waters.md`).
//! A value the file leaves to the tune page or to the sample list is absent, never guessed.

use std::collections::BTreeMap;

use crate::error::{Error, Result};
use crate::json::round;
use crate::methodinfo::{Experiment, Kind, Lc, Method, Transition};

const GENERAL: &str = "GENERAL INFORMATION";

type Block<'a> = BTreeMap<&'a str, &'a str>;

fn bad(message: String) -> Error {
    Error::new("err.dam.unreadable").with("message", message)
}

/// The text of the file: UTF-8, else one character per byte (compound names are written in the code page of the instrument PC).
fn decode(data: &[u8]) -> String {
    let data = data.strip_prefix(b"\xEF\xBB\xBF").unwrap_or(data);
    match std::str::from_utf8(data) {
        Ok(t) => t.to_string(),
        Err(_) => data.iter().map(|&b| char::from(b)).collect(),
    }
}

/// `FUNCTION 3` -> true (a key such as `FunctionType` has a comma and other letters).
fn opens_function(line: &str) -> bool {
    line.strip_prefix("FUNCTION ")
        .is_some_and(|n| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()))
}

/// The general block and the function blocks of the file.
fn blocks(text: &str) -> Result<(Block<'_>, Vec<Block<'_>>)> {
    let mut lines = text.lines().map(str::trim).filter(|l| !l.is_empty());
    if lines.next() != Some(GENERAL) {
        return Err(bad("not a MassLynx method".into()));
    }
    let (mut general, mut functions) = (Block::new(), Vec::<Block>::new());
    for line in lines {
        if opens_function(line) {
            functions.push(Block::new());
        } else if let Some((k, v)) = line.split_once(',') {
            let block = functions.last_mut().unwrap_or(&mut general);
            block.entry(k.trim()).or_insert(v.trim());
        }
    }
    Ok((general, functions))
}

fn num(b: &Block, key: &str) -> Option<f64> {
    b.get(key)?.parse::<f64>().ok().filter(|v| v.is_finite())
}

fn on(b: &Block, key: &str) -> bool {
    num(b, key).is_some_and(|v| v != 0.0)
}

/// The channels of an MRM function, or of a SIR one (no fragment: its Q3 is not a number and is written as absent).
fn channels(f: &Block, n: usize, sir: bool) -> Result<Vec<Transition>> {
    let mut out = Vec::new();
    // the energy of the tune page or of a ramp is not the number of the channel
    let own_ce = !sir && !on(f, "UseTunePageCE") && !on(f, "UseCERamp");
    for i in 1.. {
        let get = |key: &str| num(f, &format!("{key}_{i}"));
        let Some(q1) = get("Mass(amu)") else { break };
        let q3 = if sir {
            Some(f64::NAN)
        } else {
            get("Mass2(amu)")
        };
        let Some(q3) = q3 else {
            return Err(bad(format!(
                "function {n}: channel {i} has no product mass"
            )));
        };
        out.push(Transition {
            q1,
            q3,
            dwell: round(get("Dwell(s)").unwrap_or(0.0) * 1000.0, 3),
            name: f
                .get(format!("CompoundName_{i}").as_str())
                .map_or(String::new(), |t| t.to_string()),
            ce: get("CollisionEnergy(V)").filter(|_| own_ce),
            ..Default::default()
        });
    }
    match num(f, "NoOfChannels") {
        Some(want) if want != out.len() as f64 => Err(bad(format!(
            "function {n}: {} of {want} channels",
            out.len()
        ))),
        _ => Ok(out),
    }
}

/// A scanning function: its m/z range; the energy and the isolated m/z only for a product-ion function that states them.
fn scan(f: &Block, kind: &str) -> Kind {
    let range = match (num(f, "FunctionStartMass"), num(f, "FunctionEndMass")) {
        (Some(a), Some(b)) if a < b => Some([a, b]),
        _ => None,
    };
    let (mass, energy, tuned) = match kind {
        "Daughter Scan" | "ScanWave DS" => ("SetMass", "CollisionEnergy", "UseTunePageCE"),
        "Tof MSMS" => (
            "TOFSetMass",
            "TOFCollisionEnergy",
            "TOFUseTunePageCollisionEnergy",
        ),
        _ => ("", "", ""),
    };
    let ramp = [
        "UseCERamp",
        "UseTrapCERamp",
        "UseTransferCERamp",
        "UseCEProfile",
    ];
    let ce = num(f, energy).filter(|_| !on(f, tuned) && !ramp.iter().any(|k| on(f, k)));
    Kind::Scan {
        range,
        ce: ce.into_iter().collect(),
        ces: vec![],
        dp: vec![],
        precursor: num(f, mass).filter(|_| !on(f, "UseSampleListSetMass")),
        code: None,
    }
}

/// The method of an `.EXP` file (`data`) named `name`. A file cut before its last function or channel is an error, not a shorter method.
pub fn read(name: &str, data: &[u8]) -> Result<Method> {
    let text = decode(data);
    let (general, functions) = blocks(&text)?;
    if let Some(want) = num(&general, "NumberOfFunctions").filter(|w| *w != functions.len() as f64)
    {
        return Err(bad(format!("{} of {want} functions", functions.len())));
    }
    let mut experiments = Vec::new();
    let mut polarity: Vec<&'static str> = Vec::new();
    for (i, f) in functions.iter().enumerate() {
        let n = i + 1;
        let kind = *f
            .get("FunctionType")
            .ok_or_else(|| bad(format!("function {n} has no type")))?;
        if num(f, "FunctionOnOffState") == Some(0.0) {
            continue; // switched off in the method: the instrument does not run it
        }
        let kind = match kind {
            "MRM" => Kind::Mrm(channels(f, n, false)?),
            "SIR" => Kind::Mrm(channels(f, n, true)?),
            other => scan(f, other),
        };
        experiments.push(Experiment {
            index: i,
            period: 0,
            kind,
            damaged: vec![],
            fill: None,
            q1_resolution: None,
        });
        let own = match f.get("FunctionPolarity") {
            Some(&"Positive") => "positive",
            Some(&"Negative") => "negative",
            _ => continue,
        };
        if !polarity.contains(&own) {
            polarity.push(own);
        }
    }
    crate::sortc::slice_ord(&mut polarity);
    let run_time = num(&general, "ExperimentDuration").filter(|t| *t > 0.0);
    Ok(Method {
        name: name.to_string(),
        experiments,
        lc: run_time.map(|t| Lc {
            gradient: vec![],
            flow: None,
            b0: None,
            run_time: Some(t),
            pda: Default::default(),
            channels: vec![],
            oven: None,
            src: vec![],
        }),
        maker: "Waters",
        polarity,
        ..Default::default()
    })
}

#[cfg(test)]
#[path = "exp_tests.rs"]
mod tests;
