//! What the run says about itself: its parameters and those of the first frame become `method/1` and the header of the mzML.

use super::tables::{word, Values};
use mzlab_core::method::{self, obj, text, Source, SrcFile, V};
use mzlab_core::method_fields::Field;
use mzlab_core::mzmlwrite::Header;

/// The most fields kept from a run.
const FIELDS_MAX: usize = 1000;

pub struct UimfHeader {
    fields: Vec<Field>,
    instrument: Option<String>,
    created: Option<String>,
}

/// Paths of the acquisition computer.
fn is_path(name: &str) -> bool {
    let n = name.to_ascii_lowercase();
    n.ends_with("profile") || n.ends_with("sequence")
}

impl UimfHeader {
    pub fn new(run: &Values, frame: Option<&Values>) -> UimfHeader {
        let field = |origin: &str, (n, v): &(String, String)| {
            let f = Field::new(origin, n, v);
            if is_path(n) {
                f.id()
            } else {
                f
            }
        };
        let of_frame = frame.into_iter().flatten();
        UimfHeader {
            fields: run
                .iter()
                .map(|p| field("uimf:run", p))
                .chain(of_frame.map(|p| field("uimf:first frame", p)))
                .take(FIELDS_MAX)
                .collect(),
            instrument: word(run, &["InstrumentName", "Instrument_Name"]).map(str::to_string),
            created: word(run, &["DateStarted"]).and_then(iso),
        }
    }

    /// The `method/1` document.
    pub fn document(&self, files: Vec<SrcFile>) -> String {
        let src = Source {
            format: "uimf",
            files,
            sample: None,
        };
        let model = self.instrument.as_deref().and_then(text);
        let doc = obj(vec![
            ("schema", Some(V::s(method::SCHEMA))),
            ("origin", method::origin(&src, self.created.as_deref())),
            ("instrument", obj(vec![("model", model)])),
            (
                "fields",
                Some(V::Arr(self.fields.iter().filter_map(Field::json).collect())),
            ),
        ]);
        doc.map_or_else(String::new, |d| d.json())
    }

    pub fn mzml(&self, run: &str, files: Vec<SrcFile>) -> Header {
        let mut h = Header {
            run: run.to_string(),
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            instrument: Some((
                "MS:1000031".into(),
                match &self.instrument {
                    Some(n) => format!("instrument model: {n}"),
                    None => "instrument model".into(),
                },
            )),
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

/// `8/27/2012 2:13:08 PM` or `2018-08-31 12:40:53 PM` as `2018-08-31T12:40:53`; `None` for any other form, where the order of day and month is not known.
fn iso(s: &str) -> Option<String> {
    let mut w = s.split_whitespace();
    let (day, clock, half) = (w.next()?, w.next()?, w.next());
    let part = |t: &str, by: char| -> Option<[u32; 3]> {
        let v: Vec<u32> = t.split(by).map(|x| x.parse().ok()).collect::<Option<_>>()?;
        v.try_into().ok()
    };
    let [y, m, d] = match part(day, '-') {
        Some(v) => v,
        None => {
            half?;
            let [m, d, y] = part(day, '/')?;
            [y, m, d]
        }
    };
    let [h, min, sec] = part(clock, ':')?;
    let h = match half.map(str::to_ascii_uppercase).as_deref() {
        None => h,
        Some("AM") if (1..=12).contains(&h) => h % 12,
        // a clock of 24 hours with a needless half
        Some("PM") if h > 12 => h,
        Some("PM") if h > 0 => h % 12 + 12,
        _ => return None,
    };
    let sound = (1900..=9999).contains(&y) && (1..=12).contains(&m) && (1..=31).contains(&d);
    (sound && h < 24 && min < 60 && sec < 61)
        .then(|| format!("{y:04}-{m:02}-{d:02}T{h:02}:{min:02}:{sec:02}"))
}

#[cfg(test)]
mod tests {
    use super::iso;

    #[test]
    fn the_two_forms_of_the_date() {
        let some = |s: &str| Some(s.to_string());
        assert_eq!(iso("1/2/2015 3:04:05 PM"), some("2015-01-02T15:04:05"));
        assert_eq!(iso("1/2/2015 12:04:05 AM"), some("2015-01-02T00:04:05"));
        assert_eq!(iso("2015-01-02 12:04:05 PM"), some("2015-01-02T12:04:05"));
        assert_eq!(iso("2015-01-02 13:04:05"), some("2015-01-02T13:04:05"));
        for not in [
            "1/2/2015 3:04:05",
            "13/2/2015 3:04:05 PM",
            "2015-01-02",
            "",
            "a b c",
        ] {
            assert_eq!(iso(not), None, "{not}");
        }
    }
}
