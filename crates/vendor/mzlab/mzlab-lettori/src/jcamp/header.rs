//! What the labels of the file say of the instrument, the time and each spectrum: the `method/1` document and the header of the mzML.

use super::text::{value, Contents, Entry, Label};
use mzlab_core::method::{self, obj, text, Source, SrcFile, V};
use mzlab_core::method_fields::Field;
use mzlab_core::mzmlwrite::Header;

/// The labels that name a person or a place.
const IDENTITY: [&str; 3] = ["OWNER", "ORIGIN", "$USER"];
/// The labels that only say how the points are written, or repeat them.
const LAYOUT: [&str; 14] = [
    "NPOINTS", "XUNITS", "YUNITS", "XFACTOR", "YFACTOR", "FIRSTX", "LASTX", "FIRSTY", "LASTY",
    "MAXX", "MINX", "MAXY", "MINY", "DELTAX",
];
/// (end of a word of the ionization label, term): `nESI` is `ESI`, and `EI+(eiFi)` is `EI`, its first word.
const SOURCES: [(&str, &str, &str); 12] = [
    (
        "MALDI",
        "MS:1000075",
        "matrix-assisted laser desorption ionization",
    ),
    (
        "APCI",
        "MS:1000070",
        "atmospheric pressure chemical ionization",
    ),
    ("APPI", "MS:1000382", "atmospheric pressure photoionization"),
    ("DESI", "MS:1002011", "desorption electrospray ionization"),
    ("ESI", "MS:1000073", "electrospray ionization"),
    ("ELECTROSPRAY", "MS:1000073", "electrospray ionization"),
    ("FAB", "MS:1000074", "fast atom bombardment ionization"),
    ("FI", "MS:1000258", "field ionization"),
    ("FD", "MS:1000257", "field desorption"),
    ("CI", "MS:1000071", "chemical ionization"),
    ("EI", "MS:1000389", "electron ionization"),
    ("ELECTRON", "MS:1000389", "electron ionization"),
];

fn first<'a>(labels: &'a [Label], keys: &[&str]) -> Option<&'a str> {
    keys.iter().find_map(|k| value(labels, k))
}

fn ionization(labels: &[Label]) -> Option<&str> {
    first(labels, &["IONIZATIONMODE", "$IONIZATION", "$IONISATION"])
}

/// 1 or -1, from the sign after the name of the source (`EI+(eiFi)`), a sign alone or a word; 0 when the file does not say.
pub(super) fn polarity(labels: &[Label]) -> i8 {
    let of = |t: &str| {
        let low = t.to_ascii_lowercase();
        let mut rest = t
            .trim_start_matches(|c: char| c.is_ascii_alphanumeric())
            .chars();
        let sign = rest.next();
        // `MALDI-TOF`: the dash joins two words
        let ends = !rest.next().is_some_and(|c| c.is_ascii_alphanumeric());
        match sign {
            Some('+') if ends => 1,
            Some('-') if ends => -1,
            _ if low.starts_with("pos") => 1,
            _ if low.starts_with("neg") => -1,
            _ => 0,
        }
    };
    ["IONIZATIONPOLARITY", "IONIZATIONMODE", "$POLARITY", "$MODE"]
        .iter()
        .filter_map(|k| value(labels, k).map(of))
        .find(|p| *p != 0)
        .unwrap_or(0)
}

/// The minutes of a spectrum: `10.83 min`; a number with no unit is in seconds, the unit JCAMP-DX asks for. `PAGE` is the one of an `NTUPLES` block.
pub(super) fn minutes(labels: &[Label]) -> Option<f64> {
    let page = value(labels, "PAGE").and_then(|v| v.split_once('='));
    let (text, unit) = match (value(labels, "RETENTIONTIME"), page) {
        (Some(v), _) => (v, v),
        (None, Some((name, v))) if name.trim().eq_ignore_ascii_case("T") => {
            (v, value(labels, "UNITS").unwrap_or_default())
        }
        _ => return None,
    };
    let number = text
        .trim_start()
        .split(|c: char| c.is_whitespace() || c.is_ascii_alphabetic())
        .next()?;
    let t: f64 = number.parse().ok().filter(|t: &f64| t.is_finite())?;
    let minutes = unit.to_ascii_lowercase().contains("min");
    Some(if minutes { t } else { t / 60.0 })
}

/// `2015/05/12,09:35` or `2010/03/22 14:05:33-0500` as ISO 8601; `None` for a date without its hour or written in another way.
fn iso(t: &str) -> Option<String> {
    let (date, time) = t.split_once([',', ' ', 'T'])?;
    let digits = |t: &str, n: usize| t.len() == n && t.bytes().all(|c| c.is_ascii_digit());
    let d: Vec<&str> = date.split(['/', '-']).collect();
    let [y, m, day] = d[..] else { return None };
    if !(digits(y, 4) && digits(m, 2) && digits(day, 2)) {
        return None;
    }
    let time = time.trim();
    let (clock, zone) = time.split_at(time.find(['+', '-']).unwrap_or(time.len()));
    let zone = match zone.replace(':', "") {
        z if z.is_empty() => z,
        z if digits(&z[1..], 4) => format!("{}:{}", &z[..3], &z[3..]),
        _ => return None,
    };
    let c: Vec<&str> = clock.trim().split(':').collect();
    let (h, min, s) = match c[..] {
        [h, m] => (h, m, "00"),
        [h, m, s] => (h, m, s.split('.').next().unwrap_or(s)),
        _ => return None,
    };
    (digits(h, 2) && digits(min, 2) && digits(s, 2))
        .then(|| format!("{y}-{m}-{day}T{h}:{min}:{s}{zone}"))
}

/// The labels every spectrum has with the same value: those of the run.
fn common(c: &Contents) -> Vec<&Label> {
    let Some((one, more)) = c.spectra.split_first() else {
        return Vec::new();
    };
    let same = |l: &&Label| {
        more.iter()
            .all(|e| value(&e.labels, &l.key) == Some(l.value.as_str()))
    };
    one.labels.iter().filter(same).collect()
}

/// The labels of a spectrum that are not those of the run, nor the layout of its points: a library gives here the name of the compound.
pub(super) fn own<'a>(e: &'a Entry, run: &'a [Label]) -> impl Iterator<Item = &'a Label> {
    e.labels.iter().filter(move |l| {
        !l.value.is_empty()
            && !LAYOUT.contains(&l.key.as_str())
            && !IDENTITY.contains(&l.key.as_str())
            && !run.iter().any(|r| r.key == l.key)
    })
}

/// The run as its labels describe it.
pub(super) struct About {
    pub(super) labels: Vec<Label>,
    /// Written by MassCenter, not by a program that follows JCAMP-DX.
    pub(super) jeol: bool,
}

impl About {
    pub(super) fn new(c: &Contents) -> About {
        let labels: Vec<Label> = common(c).into_iter().cloned().collect();
        About {
            jeol: value(&labels, "JEOLDX").is_some(),
            labels,
        }
    }

    fn acquired(&self) -> Option<&str> {
        first(&self.labels, &["MEASUREMENTDATE", "LONGDATE"])
    }

    fn model(&self) -> Option<&str> {
        first(
            &self.labels,
            &["SPECTROMETER", "SPECTROMETERDATASYSTEM", "$INSTRUMENT"],
        )
    }

    pub(super) fn document(&self, format: &'static str, files: Vec<SrcFile>) -> String {
        let l = &self.labels;
        let src = Source {
            format,
            files,
            sample: None,
        };
        let field = |l: &Label| {
            let f = Field::new("jcamp:label", &l.name, &l.value);
            if IDENTITY.contains(&l.key.as_str()) {
                f.id()
            } else {
                f
            }
        };
        let fields = l.iter().filter(|l| !l.value.is_empty()).map(field);
        let created = self.acquired().map(|t| iso(t).unwrap_or_else(|| t.into()));
        let name = first(l, &["SAMPLENAME", "TITLE"]);
        let maker = self.jeol.then(|| text("JEOL")).flatten();
        let doc = obj(vec![
            ("schema", Some(V::s(method::SCHEMA))),
            ("origin", method::origin(&src, created.as_deref())),
            ("sample", obj(vec![("name", name.and_then(text))])),
            (
                "instrument",
                obj(vec![
                    ("manufacturer", maker),
                    ("model", self.model().and_then(text)),
                ]),
            ),
            (
                "ms",
                obj(vec![(
                    "source",
                    obj(vec![("type", ionization(l).and_then(text))]),
                )]),
            ),
            (
                "fields",
                Some(V::Arr(fields.filter_map(|f| f.json()).collect())),
            ),
        ]);
        doc.map_or_else(String::new, |d| d.json())
    }

    /// The header of the mzML of the file `name`.
    pub(super) fn header(&self, name: &str, sha1: Option<String>, document: String) -> Header {
        let maker = if self.jeol {
            "MS:1003453"
        } else {
            "MS:1000031"
        };
        let mut h = Header {
            run: name.rsplit_once('.').map_or(name, |(s, _)| s).to_string(),
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            instrument: self.model().map(|m| (maker.to_string(), m.to_string())),
            acquired: self.acquired().and_then(iso),
            sources: vec![name.to_string()],
            source_sha1: sha1.into_iter().collect(),
            ..Header::default()
        };
        if let Some(t) = ionization(&self.labels) {
            let up = t.to_ascii_uppercase();
            let known = up
                .split(|c: char| !c.is_ascii_alphanumeric())
                .find_map(|w| SOURCES.iter().find(|(end, ..)| w.ends_with(end)));
            let (acc, name) = known.map_or_else(
                || ("MS:1000008", format!("ionization type: {t}")),
                |(_, a, n)| (*a, n.to_string()),
            );
            h.components.push(("source".into(), acc.into(), name));
        }
        if let Some(t) = first(&self.labels, &["SCANLAW", "SPECTROMETERTYPE", "$ANALYZER"]) {
            let (acc, name) = if t.eq_ignore_ascii_case("TOF") {
                ("MS:1000084", "time-of-flight".to_string())
            } else {
                ("MS:1000443", format!("mass analyzer type: {t}"))
            };
            h.components.push(("analyzer".into(), acc.into(), name));
        }
        h.run_params.push((method::USERPARAM.to_string(), document));
        h
    }
}
