//! What an FT-ICR run in `.mcf` containers says of itself outside its spectra: the facts of `Storage.mcf_idx` and the parameters of the first spectrum become `method/1` and the header
//! of the mzML. Names of people and paths are marked `identity`.

use super::params::Params;
use crate::brukerbaf::header::SERIES;
use mzlab_core::method::{self, obj, text, Source, SrcFile, V};
use mzlab_core::method_fields::Field;
use mzlab_core::mzmlwrite::Header;

pub struct IcrHeader {
    fields: Vec<Field>,
    model: Option<String>,
    serial: Option<String>,
    software: Option<(String, Option<String>)>,
    created: Option<String>,
    user: Option<String>,
    /// The spectra are of the spots of a plate.
    maldi: bool,
}

impl IcrHeader {
    /// `about`: the facts of the run; `p`: the parameters of its first spectrum.
    pub fn new(
        about: &[(String, String)],
        serial: Option<String>,
        p: &Params,
        maldi: bool,
    ) -> IcrHeader {
        let fact = |name: &str| {
            let hit = about.iter().find(|(n, _)| n == name);
            hit.map(|(_, v)| v.clone())
        };
        let field = |(name, value): (&str, &str), origin: &str| {
            let f = Field::new(origin, name, value);
            match name {
                "pOperator" => f.map("operator.user").id(),
                "pInstrDesc" => f.map("instrument.model"),
                "pInstrSerNum" => f.id(),
                _ if value.contains(":\\") || value.contains("\\\\") => f.id(),
                _ => f,
            }
        };
        let run = about.iter().map(|(n, v)| (n.as_str(), v.as_str()));
        let run = run.map(|x| field(x, "bruker:mcf"));
        // lists of masses are whole documents
        let own = p.scalars().filter(|(_, v)| !v.starts_with('<'));
        let own = own.map(|x| field(x, "bruker:mcf:first spectrum"));
        IcrHeader {
            fields: run.chain(own).collect(),
            model: fact("pInstrDesc"),
            serial: serial.or_else(|| fact("pInstrSerNum")),
            software: fact("pAcqProgName").map(|n| (n, fact("pAcqProgVer"))),
            created: fact("pDateTime"),
            user: fact("pOperator"),
            maldi,
        }
    }

    /// The `method/1` document.
    pub fn document(&self, sample: &str, files: Vec<SrcFile>) -> String {
        let src = Source {
            format: "bruker-mcf",
            files,
            sample: None,
        };
        let s = |t: &Option<String>| t.as_deref().and_then(text);
        let software = self
            .software
            .as_ref()
            .and_then(|(n, v)| obj(vec![("name", text(n)), ("version", s(v))]));
        let fields = self.fields.iter().filter_map(Field::json).collect();
        let doc = obj(vec![
            ("schema", Some(V::s(method::SCHEMA))),
            ("origin", method::origin(&src, self.created.as_deref())),
            ("sample", obj(vec![("name", text(sample))])),
            (
                "instrument",
                obj(vec![
                    ("manufacturer", text("Bruker")),
                    ("model", s(&self.model)),
                    ("series", s(&self.serial)),
                    ("software", software.map(|x| V::Arr(vec![x]))),
                ]),
            ),
            ("operator", obj(vec![("user", s(&self.user))])),
            ("fields", Some(V::Arr(fields))),
        ]);
        doc.map_or_else(String::new, |d| d.json())
    }

    pub fn mzml(&self, sample: &str, files: Vec<SrcFile>) -> Header {
        let model = self.model.clone().unwrap_or_default();
        let low = model.to_ascii_lowercase();
        let series = SERIES.iter().find(|s| low.starts_with(s.0));
        let (term, name) = series
            .map_or(("MS:1000122", "Bruker Daltonics instrument model"), |s| {
                (s.1, s.2)
            });
        let source = (
            "source",
            "MS:1000075",
            "matrix-assisted laser desorption ionization",
        );
        let parts = [
            (
                "analyzer",
                "MS:1000079",
                "fourier transform ion cyclotron resonance",
            ),
            ("detector", "MS:1000624", "inductive detector"),
        ];
        let parts = self.maldi.then_some(source).into_iter().chain(parts);
        let named = |(a, n): (&str, &str)| (a.to_string(), n.to_string());
        let mut h = Header {
            run: sample.trim_end_matches(".d").trim_end_matches(".D").into(),
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            instrument: Some((
                term.into(),
                match model.is_empty() {
                    true => name.into(),
                    false => format!("{name}: {model}"),
                },
            )),
            serial: self.serial.clone(),
            acquired: self.created.clone(),
            sources: files.iter().map(|f| f.name.clone()).collect(),
            source_sha1: files.iter().filter_map(|f| f.sha1.clone()).collect(),
            source_cv: [
                ("MS:1002302", "Bruker Container format"),
                ("MS:1002303", "Bruker Container nativeID format"),
            ]
            .map(named)
            .into(),
            components: parts
                .map(|(a, b, c)| (a.to_string(), b.to_string(), c.to_string()))
                .collect(),
            ..Header::default()
        };
        if let Some((n, v)) = &self.software {
            let version = v.clone().unwrap_or_default();
            h.extra_software
                .push(("MS:1000692".into(), n.clone(), version));
        }
        h.run_params
            .push((method::USERPARAM.to_string(), self.document(sample, files)));
        h
    }
}
