//! The header of an mzXML (everything before the first `<scan`): the instrument, the files the data come from, the processing, the operator. It becomes the `method/1` document and the
//! header of the mzML we write; every attribute of every element goes into `fields` (nothing is lost), the identifying ones (operator, paths) marked `identity`.

use std::borrow::Cow;

use mzlab_core::error::Result;
use mzlab_core::method::{self, obj, text, Source, SrcFile, V};
use mzlab_core::method_fields::Field;
use mzlab_core::mzmlwrite::Header;
use mzlab_core::readers::Limits;
use mzlab_core::version_guess::Guess;

use super::mzxml_scan::{attr, each, name, tags, Tag};

/// The newest schema a real file verified.
const NEWEST: (u32, u32) = (3, 2);

/// The text of the header. ISO-8859-1 and Windows-1252, which old converters declare, keep their accented letters.
pub(super) fn decode(b: &[u8]) -> Cow<'_, str> {
    if let Ok(s) = std::str::from_utf8(b) {
        return Cow::Borrowed(s);
    }
    let first = String::from_utf8_lossy(&b[..b.len().min(200)]).to_ascii_lowercase();
    let latin = first.split("?>").next().is_some_and(|d| {
        ["iso-8859-1", "windows-1252", "latin1"]
            .iter()
            .any(|e| d.contains(e))
    });
    if latin {
        Cow::Owned(b.iter().map(|&c| char::from(c)).collect())
    } else {
        String::from_utf8_lossy(b)
    }
}

/// The schema version in the namespace of the root (`…/mzXML_3.2`), when it is newer than `NEWEST`.
fn newer(g: Tag) -> Option<(u32, u32)> {
    let (_, v) = attr(g, "xmlns").rsplit_once("mzXML_")?;
    let (major, minor) = v.trim_end_matches('/').split_once('.')?;
    let found = (major.parse().ok()?, minor.parse().ok()?);
    (found > NEWEST).then_some(found)
}

/// The most fields kept from a header.
const FIELDS_MAX: usize = 2000;

#[derive(Default)]
pub(super) struct Cabin {
    pub(super) fields: Vec<Field>,
    pub(super) maker: Option<String>,
    pub(super) model: Option<String>,
    pub(super) ionizzazione: Option<String>,
    pub(super) analizzatore: Option<String>,
    pub(super) detector: Option<String>,
    /// The `msInstrument` elements: the id a scan names (`msInstrumentID`), and the parts. The fields above are those of the first.
    pub(super) instruments: Vec<(String, Vec<Part>)>,
    /// (name, version) of the programs that acquired and processed the data.
    pub(super) software: Vec<(String, String)>,
    /// (name, SHA-1) of the `parentFile` elements.
    pub(super) file: Vec<(String, String)>,
    pub(super) user: Option<String>,
    /// The `centroided` of `dataProcessing`.
    pub(super) centroidi: Option<bool>,
    /// A schema version newer than the checked ones.
    pub(super) newer: Option<(u32, u32)>,
}

fn map(key: &str) -> Option<&'static str> {
    match key {
        "msManufacturer" => Some("instrument.manufacturer"),
        "msModel" => Some("instrument.model"),
        "msIonisation" => Some("ms.source.type"),
        _ => None,
    }
}

/// Whether a file name is a path of the acquisition computer.
fn file_path(n: &str) -> bool {
    n.contains(['/', '\\'])
}

/// The last component of a path of either kind.
fn last_one(n: &str) -> &str {
    n.rsplit(['/', '\\']).next().unwrap_or(n)
}

/// The fields of one element: `category`/`value` pairs (`msModel`…) are one field, any other attribute is one.
fn fields_of(o: &str, n: &str, g: Tag, dest: &mut Vec<Field>) {
    let (cat, val) = (attr(g, "category"), attr(g, "value"));
    if !cat.is_empty() && !val.is_empty() {
        let f = Field::new(o, cat, val);
        dest.push(match map(cat) {
            Some(m) => f.map(m),
            None => f,
        });
        return;
    }
    each(g, &mut |k, v| {
        let f = Field::new(o, k, v);
        let identity = n == "operator" || (n == "parentFile" && k == "fileName" && file_path(v));
        dest.push(if identity { f.id() } else { f });
    });
}

/// A component of an instrument configuration: kind, accession, name.
type Part = (String, String, String);

/// The component the element `n` names, when it is one.
fn part(n: &str, value: &str) -> Option<Part> {
    let (kind, acc, term) = match n {
        "msIonisation" => ("source", "MS:1000008", "ionization type"),
        "msMassAnalyzer" => ("analyzer", "MS:1000443", "mass analyzer type"),
        "msDetector" => ("detector", "MS:1000026", "detector type"),
        _ => return None,
    };
    Some((kind.into(), acc.into(), format!("{term}: {value}")))
}

fn annotate(c: &mut Cabin, n: &str, g: Tag) {
    // attribute values are XML text: `&lt;` is `<` (the mzML writer escapes them again)
    let v =
        |k: &str| Some(super::mzml_header::unescape(attr(g, k).trim())).filter(|v| !v.is_empty());
    match n {
        "msInstrument" => {
            let id = v("msInstrumentID").unwrap_or_default();
            c.instruments.push((id, Vec::new()));
        }
        "msManufacturer" | "msModel" | "msIonisation" | "msMassAnalyzer" | "msDetector" => {
            let value = v("value");
            if let (Some(p), Some((_, parts))) = (
                value.as_deref().and_then(|t| part(n, t)),
                c.instruments.last_mut(),
            ) {
                parts.push(p);
            }
            if c.instruments.len() > 1 {
                return;
            }
            match n {
                "msManufacturer" => c.maker = value,
                "msModel" => c.model = value,
                "msIonisation" => c.ionizzazione = value,
                "msMassAnalyzer" => c.analizzatore = value,
                _ => c.detector = value,
            }
        }
        "software" => {
            if let Some(n) = v("name") {
                c.software.push((n, v("version").unwrap_or_default()));
            }
        }
        "parentFile" => c.file.push((
            v("fileName").unwrap_or_default(),
            v("fileSha1").unwrap_or_default(),
        )),
        "operator" => {
            let n: Vec<String> = [v("first"), v("last")].into_iter().flatten().collect();
            c.user = (!n.is_empty()).then(|| n.join(" "));
        }
        // several may follow one another: one that says nothing does not undo the others
        "dataProcessing" => {
            if let Some(x) = v("centroided") {
                c.centroidi = Some(x == "1" || x == "true");
            }
        }
        "mzXML" => c.newer = newer(g),
        // versions 1.x: one element with the parts as attributes
        "instrument" => {
            c.maker = v("manufacturer");
            c.model = v("model");
            c.ionizzazione = v("ionisation");
            c.analizzatore = v("msType");
            let parts = [
                ("msIonisation", &c.ionizzazione),
                ("msMassAnalyzer", &c.analizzatore),
            ]
            .into_iter()
            .filter_map(|(n, x)| part(n, x.as_deref()?))
            .collect();
            c.instruments.push((String::new(), parts));
        }
        _ => {}
    }
}

/// The cabin of `head`, the text of the file before its first scan.
pub(super) fn read(head: &str, limits: &Limits) -> Result<Cabin> {
    let mut c = Cabin::default();
    let mut stack: Vec<&str> = Vec::new();
    let mut error = None;
    tags(head, &mut |g, _| {
        let n = name(g);
        if n.starts_with('/') {
            stack.pop();
            return true;
        }
        if c.fields.len() < FIELDS_MAX && n != "mzXML" {
            let mut o = String::from("mzxml:");
            for p in &stack {
                o.push_str(p);
                o.push('/');
            }
            o.push_str(n);
            fields_of(&o, n, g, &mut c.fields);
        }
        annotate(&mut c, n, g);
        if !g.ends_with('/') {
            if let Err(e) = limits.profondita_ok(stack.len() + 1) {
                error = Some(e);
                return false;
            }
            stack.push(n);
        }
        true
    });
    error.map_or(Ok(c), Err)
}

fn guess((a, b): (u32, u32)) -> Guess {
    let (x, y) = NEWEST;
    Guess {
        format: "mzxml",
        mark: "version",
        found: format!("{a}.{b}"),
        read_as: format!("{x}.{y}"),
        place: format!("mzXML schema {a}.{b} is newer than {x}.{y}, the newest checked on a real file; its elements were read by name"),
        head: String::new(),
    }
}

/// The `method/1` document of the file `name` (`dim` bytes, `sha1` when read).
pub(super) fn document(c: &Cabin, name: &str, dim: u64, sha1: Option<String>) -> String {
    let src = Source {
        format: "mzxml",
        files: vec![SrcFile {
            name: name.to_string(),
            sha1,
            bytes: dim,
        }],
        sample: None,
    };
    let software = c
        .software
        .iter()
        .filter_map(|(n, v)| obj(vec![("name", text(n)), ("version", text(v))]))
        .collect();
    let s = |t: &Option<String>| t.as_deref().and_then(text);
    let doc = obj(vec![
        ("schema", Some(V::s(method::SCHEMA))),
        ("origin", method::origin(&src, None)),
        (
            "instrument",
            obj(vec![
                ("manufacturer", s(&c.maker)),
                ("model", s(&c.model)),
                ("software", Some(V::Arr(software))),
            ]),
        ),
        ("operator", obj(vec![("user", s(&c.user))])),
        (
            "ms",
            obj(vec![("source", obj(vec![("type", s(&c.ionizzazione))]))]),
        ),
        (
            "fields",
            Some(V::Arr(c.fields.iter().filter_map(Field::json).collect())),
        ),
        (
            "warnings",
            c.newer
                .and_then(|v| guess(v).note())
                .map(|n| V::Arr(vec![n])),
        ),
    ]);
    doc.map_or_else(String::new, |d| d.json())
}

/// The header of the mzML: the instrument, the files the data come from (this file when the mzXML names none), the programs, and `doc` in the `<run>`.
pub(super) fn header(c: &Cabin, name: &str, sha1: Option<String>, doc: String) -> Header {
    let mut h = Header {
        run: name.rsplit_once('.').map_or(name, |(s, _)| s).to_string(),
        software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
        instrument: c.model.clone().map(|m| ("MS:1000031".to_string(), m)),
        ..Header::default()
    };
    for (n, value) in [
        ("msIonisation", &c.ionizzazione),
        ("msMassAnalyzer", &c.analizzatore),
        ("msDetector", &c.detector),
    ] {
        h.components
            .extend(value.as_deref().and_then(|v| part(n, v)));
    }
    if c.instruments.len() > 1 {
        h.configs = c.instruments.iter().map(|i| i.1.clone()).collect();
    }
    for (n, sha) in &c.file {
        h.sources.push(last_one(n).to_string());
        h.source_sha1.push(sha.clone());
    }
    if h.sources.is_empty() {
        h.sources.push(name.to_string());
        h.source_sha1.extend(sha1);
    }
    h.extra_software = c
        .software
        .iter()
        .map(|(n, v)| ("MS:1000799".to_string(), n.clone(), v.clone()))
        .collect();
    h.run_params.push((method::USERPARAM.to_string(), doc));
    h
}
