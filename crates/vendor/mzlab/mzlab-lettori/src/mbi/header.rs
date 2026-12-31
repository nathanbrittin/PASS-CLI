//! What the run says about itself: its attributes and those of the first frame become `method/1` and the header of the mzML.

use super::frames::{word, Values};
use mzlab_core::json::{self, Value};
use mzlab_core::method::{self, obj, text, Source, SrcFile, V};
use mzlab_core::method_fields::Field;
use mzlab_core::mzmlwrite::Header;

/// The most fields kept from a run.
const FIELDS_MAX: usize = 1000;
/// Who measured, and names of files of the acquisition computer.
const IDENTITY: [&str; 4] = [
    "usr-name",
    "usr-group",
    "acq-tune-file",
    "adc-mbi-playback-filename",
];

pub struct MbiHeader {
    fields: Vec<Field>,
    model: Option<String>,
    software: Option<String>,
    created: Option<String>,
}

/// The fields of an attribute: one, or one for each reading when it holds a JSON object of them (`readbacks`) or a list of settings (`frm-method-state`).
fn fields(origin: &str, (name, value): &(String, String)) -> Vec<Field> {
    let plain = |v: &Value| match v {
        Value::Str(s) => Some(s.trim().to_string()),
        Value::Num(n) => Some(n.to_string()),
        Value::Bool(b) => Some(b.to_string()),
        _ => None,
    };
    let inner = |k: &str, v: &Value| Some(Field::new(&format!("{origin} {name}"), k, plain(v)?));
    let parsed = match value.starts_with(['{', '[']) {
        true => json::parse(value.as_bytes()).ok(),
        false => None,
    };
    let many: Vec<Field> = match &parsed {
        Some(Value::Obj(m)) => m.iter().filter_map(|(k, v)| inner(k, v)).collect(),
        Some(Value::Arr(a)) => a
            .iter()
            .filter_map(|s| inner(s.get("canonical_name")?.str()?, s.get("value")?))
            .collect(),
        _ => Vec::new(),
    };
    if !many.is_empty() {
        return many;
    }
    let f = Field::new(origin, name, value);
    vec![match IDENTITY.contains(&name.as_str()) {
        true => f.id(),
        false => f,
    }]
}

impl MbiHeader {
    pub fn new(run: &Values, frame: &Values) -> MbiHeader {
        let of_run = run.iter().flat_map(|p| fields("mbi:run", p));
        let of_frame = frame.iter().flat_map(|p| fields("mbi:first frame", p));
        MbiHeader {
            fields: of_run.chain(of_frame).take(FIELDS_MAX).collect(),
            model: word(run, "acq-ms-model").map(str::to_string),
            software: word(run, "acq-software-version").map(str::to_string),
            created: word(run, "acq-timestamp").and_then(iso),
        }
    }

    /// The `method/1` document.
    pub fn document(&self, files: Vec<SrcFile>) -> String {
        let src = Source {
            format: "mbi",
            files,
            sample: None,
        };
        let model = self.model.as_deref().and_then(text);
        let software = self.software.as_deref().and_then(text);
        let doc = obj(vec![
            ("schema", Some(V::s(method::SCHEMA))),
            ("origin", method::origin(&src, self.created.as_deref())),
            (
                "instrument",
                obj(vec![
                    ("manufacturer", text("MOBILion")),
                    ("model", model),
                    (
                        "software",
                        software.and_then(|s| Some(V::Arr(vec![obj(vec![("name", Some(s))])?]))),
                    ),
                ]),
            ),
            (
                "fields",
                Some(V::Arr(self.fields.iter().filter_map(Field::json).collect())),
            ),
        ]);
        doc.map_or_else(String::new, |d| d.json())
    }

    pub fn mzml(&self, run: &str, files: Vec<SrcFile>) -> Header {
        let name = match &self.model {
            Some(m) => format!("instrument model: MOBILion SLIM ion mobility, {m}"),
            None => "instrument model: MOBILion SLIM ion mobility".into(),
        };
        let mut h = Header {
            run: run.to_string(),
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            instrument: Some(("MS:1000031".into(), name)),
            acquired: self.created.clone(),
            sources: files.iter().map(|f| f.name.clone()).collect(),
            source_sha1: files.iter().filter_map(|f| f.sha1.clone()).collect(),
            components: vec![(
                "analyzer".into(),
                "MS:1000084".into(),
                "time-of-flight".into(),
            )],
            ..Header::default()
        };
        h.run_params
            .push((method::USERPARAM.to_string(), self.document(files)));
        h
    }
}

/// `2025-01-02 03:04:05.678901+00:00` as `2025-01-02T03:04:05Z`; another zone is kept; `None` for any other form.
fn iso(s: &str) -> Option<String> {
    let b = s.trim().as_bytes();
    let form = |t: &[u8], f: &[u8]| {
        t.len() == f.len()
            && t.iter().zip(f).all(|(c, f)| match f {
                b'0' => c.is_ascii_digit(),
                b' ' => matches!(c, b' ' | b'T'),
                _ => c == f,
            })
    };
    let head = b.get(..19).filter(|h| form(h, b"0000-00-00 00:00:00"))?;
    let zone = b[19..].iter().position(|c| matches!(c, b'+' | b'-' | b'Z'));
    let zone = zone.map_or(&[][..], |i| &b[19 + i..]);
    let zone = match zone {
        b"+00:00" | b"Z" => "Z",
        z if z.is_empty() || form(z, b"+00:00") || form(z, b"-00:00") => {
            std::str::from_utf8(z).ok()?
        }
        _ => return None,
    };
    let head = std::str::from_utf8(head).ok()?;
    Some(format!("{}T{}{zone}", &head[..10], &head[11..]))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_date_keeps_its_zone() {
        let some = |s: &str| Some(s.to_string());
        assert_eq!(
            iso("2015-01-02 03:04:05.678901+00:00"),
            some("2015-01-02T03:04:05Z")
        );
        assert_eq!(
            iso("2015-01-02T03:04:05.6-04:00"),
            some("2015-01-02T03:04:05-04:00")
        );
        assert_eq!(iso("2015-01-02 03:04:05"), some("2015-01-02T03:04:05"));
        for not in [
            "",
            "2015-01-02",
            "2/1/2015 03:04:05 PM",
            "2015-01-02 03:04:05+x",
        ] {
            assert_eq!(iso(not), None, "{not}");
        }
    }

    #[test]
    fn readings_and_settings_are_fields_of_their_own() {
        let of = |n: &str, v: &str| -> Vec<(String, String)> {
            fields("o", &(n.into(), v.into()))
                .into_iter()
                .map(|f| (f.key, f.valore))
                .collect()
        };
        let one = |k: &str, v: &str| (k.to_string(), v.to_string());
        assert_eq!(
            of("readbacks", r#"{"A.b": "1.5", "C": 2, "D": [1]}"#),
            [one("A.b", "1.5"), one("C", "2")]
        );
        let list = r#"[{"canonical_name": "Gate", "value": "3", "timestamp": 1.0}]"#;
        assert_eq!(of("frm-method-state", list), [one("Gate", "3")]);
        assert_eq!(of("acq-type", "Sample"), [one("acq-type", "Sample")]);
        assert!(fields("o", &one("usr-name", "x"))[0].identita);
    }
}
