//! The roles of the files of a table for the transformation-product steps: `order_like` when the samples and the table hold the same files, else the
//! pairing that never stops on the difference. A sample the table does not carry is left out and a table file with no sample gets the role its name
//! proposes; each choice comes back as a `PairNote` with its evidence (and as the `pairing` array of the result, `notes_json`), so the user can overrule it
//! by editing the `samples/1`. The document is edited as it was written: the fields this module does not know stay.

use super::order::{base, order_like, pair};
use super::positions::role_word;
use super::role_words::{Hit, RoleWords};
use super::{from_json, role_and_minutes, to_json, Sample};
use crate::error::Result;
use crate::json::{parse, write_value, Out, Value};

/// One automatic choice of `order_for_roles`.
#[derive(Debug, Clone, PartialEq)]
pub struct PairNote {
    /// `left_out` (a sample whose file is not in the table) or `proposed` (a table file with no sample: the role comes from its name).
    pub action: &'static str,
    pub file: String,
    pub role: String,
    /// `proposed`: the part of the name that decided the role ("" when the name has no role word; the minutes for a time zero); empty for `left_out`.
    pub evidence: String,
}

/// The samples text in the order of the table, and what was chosen on the way.
pub struct Paired {
    pub text: String,
    pub notes: Vec<PairNote>,
}

/// `order_like` for the steps that read the roles of a table. Equal sets of files give its text unchanged and no note.
pub fn order_for_roles(text: &str, names: &[String]) -> Result<Paired> {
    pair_roles(text, names, |_| None)
}

/// `order_for_roles` with the role words of a lab: a table file with no sample takes the role of a word of its name first, the word as evidence.
pub fn order_for_roles_with_words(
    text: &str,
    names: &[String],
    words: &RoleWords,
) -> Result<Paired> {
    pair_roles(text, names, |n| words.find(n))
}

fn pair_roles<F: Fn(&str) -> Option<Hit>>(text: &str, names: &[String], word: F) -> Result<Paired> {
    if let Ok(t) = order_like(text, names) {
        return Ok(Paired {
            text: t,
            notes: Vec::new(),
        });
    }
    let samples = from_json(text.as_bytes())?;
    let mut doc = parse(text.as_bytes())?;
    let Value::Obj(fields) = &mut doc else {
        return order_like(text, names).map(|text| Paired {
            text,
            notes: Vec::new(),
        });
    };
    let Some((_, Value::Arr(rows))) = fields.iter_mut().find(|(k, _)| k == "samples") else {
        return order_like(text, names).map(|text| Paired {
            text,
            notes: Vec::new(),
        });
    };
    let files: Vec<String> = samples.iter().map(|s| base(&s.file).to_string()).collect();
    let (pick, used) = pair(&files, names);
    let mut notes = Vec::new();
    for (k, s) in samples.iter().enumerate().filter(|(k, _)| !used[*k]) {
        notes.push(PairNote {
            action: "left_out",
            file: files[k].clone(),
            role: s.role().into(),
            evidence: String::new(),
        });
    }
    let mut old = std::mem::take(rows);
    for (i, &k) in pick.iter().enumerate() {
        if k != usize::MAX {
            rows.push(std::mem::replace(&mut old[k], Value::Null));
            continue;
        }
        // the role and the minutes of the name alone: the series and the replicate stay empty, so the file is shared by every condition
        let name = base(&names[i]);
        let (role, minutes) = role_and_minutes(name);
        let mut s = Sample::new(name, "", 0);
        s.kind = role.into();
        s.set_time(minutes, "min");
        let hit = word(name);
        if let Some(h) = &hit {
            super::role_words::set_role(&mut s, h.role);
        }
        let role = s.kind.clone();
        // a time zero has no word: the minutes decided it
        let evidence = if let Some(h) = &hit {
            name.chars().skip(h.start).take(h.end - h.start).collect()
        } else if role == "t0" {
            minutes.map(|m| m.to_string()).unwrap_or_default()
        } else {
            role_word(name, &role)
        };
        notes.push(PairNote {
            action: "proposed",
            file: name.to_string(),
            role,
            evidence,
        });
        // the row as `to_json` writes it
        let one = parse(to_json(&[s]).as_bytes())?;
        rows.push(
            one.get("samples")
                .and_then(|a| a.arr().first())
                .cloned()
                .unwrap_or(Value::Null),
        );
    }
    let mut o = Out::default();
    write_value(&mut o, &doc);
    Ok(Paired { text: o.0, notes })
}

/// The `pairing` array of a result: `[{"action","file","role","evidence"}]`, in the order of the notes; "" when there is no note.
pub fn notes_json(notes: &[PairNote]) -> String {
    if notes.is_empty() {
        return String::new();
    }
    let mut o = Out::default();
    o.raw("[");
    for (i, n) in notes.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" })
            .raw("{\"action\":")
            .str(n.action)
            .raw(",\"file\":")
            .str(&n.file)
            .raw(",\"role\":")
            .str(&n.role)
            .raw(",\"evidence\":")
            .str(&n.evidence)
            .raw("}");
    }
    o.raw("]");
    o.0
}

/// The schema of the pairing document of `tp.link`, whose table is a binary `.mzfeat` that cannot carry the notes.
pub const PAIRING_SCHEMA: &str = "tp-pairing/1";

/// The `tp-pairing/1` document: `{"schema","pairing":[...]}`, written for every run (an empty array when every sample paired), so the output is always there.
pub fn pairing_doc(notes: &[PairNote]) -> String {
    let pairing = notes_json(notes);
    let arr = if pairing.is_empty() { "[]" } else { &pairing };
    format!("{{\"schema\":\"{PAIRING_SCHEMA}\",\"pairing\":{arr}}}")
}

/// `json` (an object) with the key `pairing` added at its end; the same text when there is no note, so a result without choices keeps its bytes.
pub fn with_pairing(json: &str, notes: &[PairNote]) -> String {
    let (pairing, body) = (notes_json(notes), json.trim_end());
    match body.strip_suffix('}') {
        Some(head) if !pairing.is_empty() => format!("{head},\"pairing\":{pairing}}}"),
        _ => json.to_string(),
    }
}

/// The `sample-pair/1` document (`mzlab-cli sample pair --json`, the site and app op `pair`): status, the paired samples, the choices and the short
/// marks of the names that could be a role.
pub fn pair_document(paired: &Paired, names: &[String]) -> String {
    let short = super::short_tokens(names);
    let pairing = notes_json(&paired.notes);
    let mut o = Out::default();
    o.raw("{\"schema\":\"sample-pair/1\",\"status\":")
        .str(if paired.notes.is_empty() {
            "complete"
        } else {
            "adjusted"
        })
        .raw(",\"samples\":")
        .raw(&paired.text)
        .raw(",\"pairing\":")
        .raw(if pairing.is_empty() { "[]" } else { &pairing })
        .raw(",\"short_tokens\":")
        .raw(&super::short_tokens_json(&short))
        .raw("}");
    o.0
}

/// The op `pair`: `{"samples": TEXT of a samples/1 (or the document itself), "files": [NAMES of the series, in order], "roles"?: {ROLE: [WORDS]}}`
/// → the `sample-pair/1` of `sample pair --json`, so the page shows the choices of the TP steps before a run. The text is read as given, so the
/// bytes are those of the CLI reading the same file.
pub fn pair_route(input: &str) -> Result<String> {
    let v = parse(input.as_bytes())?;
    let text = match v.get("samples") {
        Some(Value::Str(t)) => t.clone(),
        Some(d @ Value::Obj(_)) => {
            let mut o = Out::default();
            write_value(&mut o, d);
            o.0
        }
        _ => return Err(crate::error::Error::new("error.badSamples")),
    };
    let names: Vec<String> = v
        .get("files")
        .map(Value::arr)
        .unwrap_or_default()
        .iter()
        .map(|n| n.str().unwrap_or("").to_string())
        .collect();
    let words = match v.get("roles") {
        Some(r) => RoleWords::from_value(r)?,
        None => RoleWords::default(),
    };
    let paired = order_for_roles_with_words(&text, &names, &words)?;
    Ok(pair_document(&paired, &names))
}
