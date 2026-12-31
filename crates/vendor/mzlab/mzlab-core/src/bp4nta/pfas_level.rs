//! The PFAS confidence level (Charbonnet et al. 2022) of every feature of a `pfas/1` document, from the evidence mzLab measures, beside its Schymanski
//! level. mzLab reaches only 5b and 4 by itself: 1a-2c need a standard, a library spectrum or identified homologues, 3a-3d a candidate structure,
//! 5a a suspect list; those are the chemist's, and each row says what the next level would need. A row with too little evidence keeps `null`.

use crate::json::Value;
use crate::jsonb::{int, num, text, Obj};

/// Default count of fluorinated diagnostic fragments for level 5b ("at least two fluorinated fragments", Charbonnet et al. 2022).
pub const MIN_FRAGMENTS: u32 = 2;

pub struct Row {
    id: String,
    mz: Option<f64>,
    rt: Option<f64>,
    formula: Option<String>,
    level: Option<&'static str>,
    reasons: Vec<String>,
    next: &'static str,
}

impl Row {
    fn schymanski(&self) -> Value {
        match self.level {
            Some("4") => text("4"),
            Some(_) => text("5"),
            None => Value::Null,
        }
    }
}

pub struct Levels {
    pub rows: Vec<Row>,
    pub counts: Vec<(String, i64)>,
}

const NEXT_5B: &str = "level 4 needs one formula left by the mass and isotope pattern; 3b-3d need a candidate structure from the chemist (subclass-aligned fragments or identified homologues)";
const NEXT_4: &str = "3b-3d need a candidate structure from the chemist; 2a a library spectrum match; 1a-1b a reference standard";
const NEXT_NONE: &str =
    "level 5b needs fluorinated fragments in an MS2 scan (or a suspect list match for 5a)";

fn ids(m: Option<&Value>, key: &str) -> Vec<String> {
    m.and_then(|m| m.get(key))
        .map_or(&[][..], Value::arr)
        .iter()
        .filter_map(|h| h.get("id").and_then(Value::str))
        .map(str::to_string)
        .collect()
}

fn row(f: &Value, min: u32) -> Row {
    let ms2 = f.get("ms2").filter(|m| !m.is_null());
    let frags = ids(ms2, "fragments");
    let fluo: Vec<&String> = frags.iter().filter(|i| i.contains('F')).collect();
    let losses = ids(ms2, "losses");
    let pairs = ms2
        .and_then(|m| m.get("cf2_pairs"))
        .and_then(Value::f64)
        .unwrap_or(0.0);
    let formula = f.get("formula").and_then(Value::str).map(str::to_string);
    let cands = f.get("candidates").and_then(Value::f64).unwrap_or(0.0);
    let mut reasons = Vec::new();
    if f.get("labelled").is_some() {
        reasons.push("possible internal standard labelled with 13C".to_string());
    }
    if ms2.is_none() {
        reasons.push("no MS2 scan of this ion".to_string());
    } else {
        let list = |v: &[&String]| v.iter().map(|s| s.as_str()).collect::<Vec<_>>().join(" ");
        reasons.push(format!(
            "{} fluorinated fragment(s) of {min} needed{}",
            fluo.len(),
            if fluo.is_empty() {
                String::new()
            } else {
                format!(": {}", list(&fluo))
            }
        ));
        if !losses.is_empty() {
            reasons.push(format!("neutral losses: {}", losses.join(" ")));
        }
        if pairs > 0.0 {
            reasons.push(format!("{pairs} peak pair(s) one CF2 apart"));
        }
    }
    let five_b = fluo.len() as u32 >= min;
    let level = match (&formula, five_b) {
        (Some(fm), true) if cands == 1.0 => {
            reasons.push(format!("one formula left ({fm}) among the PFAS formulas searched; isotope pattern not checked by pfas/1"));
            Some("4")
        }
        (Some(_), true) => {
            reasons.push(format!("{cands} formulas left: not one"));
            Some("5b")
        }
        (None, true) => {
            reasons.push("no formula passed".to_string());
            Some("5b")
        }
        _ => None,
    };
    let next = match level {
        Some("4") => NEXT_4,
        Some(_) => NEXT_5B,
        None => NEXT_NONE,
    };
    Row {
        id: f.get("id").and_then(Value::str).unwrap_or("").to_string(),
        mz: f.get("mz").and_then(Value::f64),
        rt: f.get("rt").and_then(Value::f64),
        formula,
        level,
        reasons,
        next,
    }
}

/// The level of every feature of `pfas` (in its order) and the count per level, in the order 4, 5b, none.
pub fn levels(pfas: &Value, min: u32) -> Levels {
    let rows: Vec<Row> = pfas
        .get("features")
        .map_or(&[][..], Value::arr)
        .iter()
        .map(|f| row(f, min))
        .collect();
    let counts = [Some("4"), Some("5b"), None]
        .iter()
        .map(|l| {
            let n = rows.iter().filter(|r| r.level == *l).count() as i64;
            (l.unwrap_or("none").to_string(), n)
        })
        .collect();
    Levels { rows, counts }
}

impl Levels {
    pub fn to_value(&self, min: u32) -> Value {
        let rows = self
            .rows
            .iter()
            .map(|r| {
                Obj::new()
                    .put("id", text(&r.id))
                    .put("mz", r.mz.map_or(Value::Null, num))
                    .put("rt", r.rt.map_or(Value::Null, num))
                    .put("formula", r.formula.as_deref().map_or(Value::Null, text))
                    .put("pfas_level", r.level.map_or(Value::Null, text))
                    .put("schymanski", r.schymanski())
                    .put(
                        "reasons",
                        Value::Arr(r.reasons.iter().map(|s| text(s)).collect()),
                    )
                    .put("next", text(r.next))
                    .done()
            })
            .collect();
        Obj::new()
            .put("params", Obj::new().put("min_fragments", int(min as i64)).done())
            .put(
                "choices",
                Value::Arr(vec![
                    text("only levels 4 and 5b are set by mzLab; 1a-3d and 5a need a standard, a library, homologues, a candidate structure or a suspect list: the chemist's"),
                    text("5b: at least min_fragments fluorinated diagnostic fragments (CF3, C2F5, C3F7, C4F9, FSO3) in the best MS2 scan of pfas/1"),
                    text("4: 5b and one formula left by the pfas/1 search (the Schymanski level 4 of the same row); else Schymanski 5"),
                ]),
            )
            .put("counts", super::ints(&self.counts))
            .put("rows", Value::Arr(rows))
            .done()
    }

    /// `4: n, 5b: n, none: n`.
    pub fn line(&self) -> String {
        super::count_line(&self.counts)
    }
}
