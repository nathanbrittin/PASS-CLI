//! What a Shimadzu file says besides its scans: the property streams (`prop.rs`), the instrument names found in its configuration streams, and the list of what is not decoded. It becomes
//! the `method/1` document and the header of the mzML we write (the operator and the paths are in the document of the reader, not in the one of the mzML).

use mzlab_core::method::{self, num, obj, text, Source, SrcFile, V};
use mzlab_core::method_fields::Field;
use mzlab_core::mzmlwrite::Header;
use mzlab_core::ole::Ole;

use super::lc_program;
use super::load::{Data, Fam};
use super::prop;

/// The most transitions listed in the document.
const MAX_TRANSITIONS: usize = 5000;
/// The most printable strings kept from one configuration stream.
const TEXTS_MAX: usize = 64;

#[derive(Default)]
pub(super) struct Meta {
    pub model: Option<String>,
    pub software: Option<String>,
    pub created: Option<String>,
    pub operatore: Option<String>,
    pub campione: Option<String>,
    pub id: Option<String>,
    pub vial: Option<String>,
    pub injection_ul: Option<f64>,
    pub method_file: Option<String>,
    pub program: Option<lc_program::Program>,
    pub fields: Vec<Field>,
    /// The parts of the file that are not decoded (`meta.notDecoded`).
    pub warnings: Vec<String>,
}

fn last_one(p: &str) -> &str {
    p.rsplit(['/', '\\']).next().unwrap_or(p)
}

/// Whether a key of the properties names a person, a computer or a path.
fn is_identity(k: &str, v: &str) -> bool {
    matches!(k, "generatedBy" | "modifiedBy" | "operator")
        || k.ends_with("GeneratedBy")
        || k.ends_with("ModifiedBy")
        || k.ends_with("File")
        || v.contains(['\\', ':'])
}

fn runs(it: impl Iterator<Item = Option<char>>, out: &mut Vec<String>) {
    let mut cur = String::new();
    for c in it.chain(std::iter::once(None)) {
        match c {
            Some(c) => cur.push(c),
            None => {
                let t = cur.trim();
                // at most `TESTI_MAX` strings, so a linear look-up is a few dozen comparisons
                if t.len() >= 4 && !out.iter().any(|o| o == t) {
                    out.push(t.to_string());
                    if out.len() >= TEXTS_MAX {
                        return;
                    }
                }
                cur.clear();
            }
        }
    }
}

/// The runs of at least 4 printable ASCII characters of a stream (as bytes, and as UTF-16 at both alignments), at most `TESTI_MAX`.
fn texts(b: &[u8]) -> Vec<String> {
    let ascii = |c: u8| (0x20..0x7f).contains(&c).then_some(c as char);
    let mut out = Vec::new();
    runs(b.iter().map(|&c| ascii(c)), &mut out);
    for da in [0, 1] {
        if out.len() >= TEXTS_MAX {
            break;
        }
        let even = b.get(da..).unwrap_or(&[]).chunks_exact(2);
        runs(
            even.map(|p| if p[1] == 0 { ascii(p[0]) } else { None }),
            &mut out,
        );
    }
    out
}

/// A model name like `GCMS-TQ8040` or `LCMS-8060NX` in `t`: `prefix`, a dash and letters and digits.
fn model_name(t: &str, prefix: &str) -> Option<String> {
    let p = t.find(prefix)? + prefix.len();
    let r: String = t[p..]
        .chars()
        .take_while(char::is_ascii_alphanumeric)
        .collect();
    (r.len() >= 3).then(|| format!("{prefix}{r}"))
}

/// The model in a text of `GCMS Configuration`: `GCMS-TQ8040`, or `TQ-8050` where the name was written without its family.
fn gc_model(t: &str) -> Option<String> {
    let short = || {
        let digits = t.strip_prefix("TQ-")?;
        let four = digits.len() == 4 && digits.bytes().all(|c| c.is_ascii_digit());
        four.then(|| format!("GCMS-TQ{digits}"))
    };
    model_name(t, "GCMS-").or_else(short)
}

/// What the firmware in `GCMS Raw Data/Status` says of an instrument the configuration does not name: `TQ8030` stands there for every triple quadrupole, `GCMS-QP2010` for every single one, newer models too.
fn gc_family(firmware: &str) -> Option<&'static str> {
    if firmware.starts_with("TQ8030") {
        Some("Shimadzu GC-MS, triple quadrupole")
    } else {
        firmware
            .starts_with("GCMS-QP2010")
            .then_some("Shimadzu GC-MS, single quadrupole")
    }
}

/// The PSI-MS term of a model: only for the names whose term was asked for, the others stay a text beside the parent term.
fn model_term(model: Option<&str>) -> (String, String) {
    let (accession, name) = match model {
        Some("LCMS-IT-TOF") => ("MS:1000604", "LCMS-IT-TOF"),
        other => ("MS:1000031", other.unwrap_or("Shimadzu")),
    };
    (accession.into(), name.into())
}

fn field(m: &mut Meta, origin: &str, k: &str, v: &str) {
    if v.is_empty() {
        return;
    }
    let c = Field::new(origin, k, v);
    m.fields.push(if is_identity(k, v) { c.id() } else { c });
}

/// The metadata of `ole`.
pub(super) fn collect(ole: &Ole, fam: Fam) -> Meta {
    let mut m = Meta::default();
    match fam {
        Fam::Gc => gc(ole, &mut m),
        Fam::ItTof => {
            properties(ole, prop::lcmssolution, &mut m);
            m.model = Some("LCMS-IT-TOF".into());
        }
        _ => lc(ole, &mut m),
    }
    m.program = lc_program::read(ole);
    if let Some(p) = &m.program {
        // a valve, or an event whose code is not known: told as it is
        for (t, code, v) in &p.others {
            let (o, k) = (
                format!("shimadzu:{}", p.at),
                format!("event {code} at {t} min"),
            );
            m.fields.push(Field::new(&o, &k, v));
        }
    }
    let read = m.program.as_ref().map_or("", |p| p.at.as_str()).to_string();
    for g in [
        "GC-2010 Instrument Parameters",
        "GC17A Instrument Parameters",
        "GCMS Configuration",
        "GUMM_Information",
    ] {
        let n: u64 = ole
            .paths_list()
            .filter(|p| p.starts_with(g) && *p != read)
            .filter_map(|p| Some(ole.read(p)?.len() as u64))
            .sum();
        if n > 0 {
            m.warnings.push(format!("{g} ({n} bytes)"));
        }
    }
    let g = fam.storage();
    for s in [
        "Status",
        "MS Status Data",
        "Mass Parameters",
        "Status Curve",
    ] {
        // the Q-TOF reader takes the events from it; what it leaves is in `not_carried::SHIMADZU_QTOF`
        if fam == Fam::QTof && s == "Mass Parameters" {
            continue;
        }
        if let Some(b) = ole.read(&format!("{g}/{s}")).filter(|b| !b.is_empty()) {
            m.warnings.push(format!("{g}/{s} ({} bytes)", b.len()));
        }
    }
    m
}

/// The binary `File Property`, whose fields `read` knows.
fn properties(ole: &Ole, read: fn(&[u8]) -> Vec<(String, String)>, m: &mut Meta) {
    let o = "shimadzu:File Property";
    for (k, v) in ole
        .read("File Property")
        .map(|b| read(&b))
        .unwrap_or_default()
    {
        match k.as_str() {
            "softwareVersion" => m.software = Some(v.clone()),
            "generatedTime" => m.created = Some(v.clone()),
            "sampleName" => m.campione = Some(v.clone()),
            "vial" => m.vial = Some(v.clone()),
            "sampleId" => m.id = Some(v.clone()),
            "operator" => m.operatore = Some(v.clone()),
            "methodFile" => m.method_file = Some(last_one(&v).to_string()),
            _ => {}
        }
        field(m, o, &k, &v);
    }
}

fn gc(ole: &Ole, m: &mut Meta) {
    properties(ole, prop::qgd, m);
    for s in ["System", "DetectorMS", "GC", "Available Modules"] {
        let n = format!("GCMS Configuration/{s}");
        for (i, t) in ole
            .read(&n)
            .map(|b| texts(&b))
            .unwrap_or_default()
            .into_iter()
            .enumerate()
        {
            if m.model.is_none() {
                m.model = gc_model(&t);
            }
            // an instrument serial is a string with digits and letters, no more than a name
            let series = t.len() >= 8 && t.chars().any(|c| c.is_ascii_digit());
            let c = Field::new(&format!("shimadzu:{n}"), &format!("text{i}"), &t);
            m.fields.push(if series { c.id() } else { c });
        }
    }
    let status = ole.read("GCMS Raw Data/Status").map(|b| texts(&b));
    let known = |t: &String| gc_family(t).map(|f| (f, t.clone()));
    if let Some((family, firmware)) = status.unwrap_or_default().iter().find_map(known) {
        field(m, "shimadzu:GCMS Raw Data/Status", "firmware", &firmware);
        m.model.get_or_insert_with(|| family.into());
    }
}

fn lc(ole: &Ole, m: &mut Meta) {
    for s in ["File Property", "Method File Property"] {
        let xml = ole.read(s).map(|b| prop::xml(&b)).unwrap_or_default();
        let o = format!("shimadzu:{s}");
        let get = |k: &str| xml.iter().find(|(n, _)| n == k).map(|(_, v)| v.as_str());
        if s == "File Property" {
            m.created = get("dwLowGeneratedDateTime")
                .zip(get("dwHighGeneratedDateTime"))
                .and_then(|(l, h)| prop::filetime_xml(l, h));
            m.software = xml
                .iter()
                .rev()
                .find(|(n, _)| n == "szVersion")
                .map(|(_, v)| v.clone());
            m.operatore = get("szGeneratedBy").map(str::to_string);
            m.vial = get("vial_num").map(str::to_string);
            m.id = get("smpl_id").map(str::to_string);
            m.injection_ul = get("inj_vol").and_then(|v| v.parse().ok());
        }
        for (k, v) in &xml {
            if k.ends_with("DateTime") || k.starts_with("is_amount") {
                continue;
            }
            field(m, &o, k, v);
        }
        if let Some(t) = get("dwLowGeneratedDateTime").zip(get("dwHighGeneratedDateTime"))
            && let Some(d) = prop::filetime_xml(t.0, t.1)
        {
            m.fields.push(Field::new(&o, "generatedTime", d));
        }
    }
    // 2020/2050, 80xx and 90xx are instruments; the name of an older family (3030 for an 8040) is only kept as a field
    let own = |n: &String| n.chars().nth(5).is_some_and(|c| "289".contains(c));
    for p in ole
        .paths_list()
        .filter(|p| p.starts_with("GUMM_Information/Shimadzu") && p.ends_with("/GUM.CONFIG"))
    {
        let t = ole.read(p).map(|b| texts(&b)).unwrap_or_default();
        if let Some(n) = t.iter().find_map(|t| model_name(t, "LCMS-")) {
            m.fields
                .push(Field::new(&format!("shimadzu:{p}"), "model", &n));
            if m.model.is_none() && own(&n) {
                m.model = Some(n);
            }
        }
    }
    if m.model.is_none() {
        m.model = connected(ole).filter(own);
    }
}

/// The product name of the instrument on the USB port (an 8030 or 8040, whose configuration names the family only). `IN` next to it is the name the
/// laboratory gave.
fn connected(ole: &Ole) -> Option<String> {
    let t = texts(&ole.read("GUMM_Information/GUMMSubStg/SystemInformation")?);
    let of = |t: &str| {
        t.split("USBPN&gt;")
            .find_map(|v| v.starts_with("LCMS-").then(|| model_name(v, "LCMS-"))?)
    };
    t.iter().find_map(|t| of(t))
}

fn event_kind(filter: &str) -> &'static str {
    if filter.contains("SIM") {
        "SIM"
    } else if filter.contains("product ion") {
        "Product ion scan"
    } else if filter.starts_with("TOF") {
        "TOF scan"
    } else {
        "Q1 scan"
    }
}

/// The experiments of the `ms` section: one per event seen, then one MRM experiment with the transitions.
fn experiments(d: &Data) -> Vec<Option<V>> {
    let mut experiments: Vec<Option<V>> = d
        .events
        .iter()
        .enumerate()
        .map(|(i, e)| {
            obj(vec![
                ("index", num(Some((i + 1) as f64))),
                ("type", Some(V::s(event_kind(&e.filter)))),
                ("mz", Some(V::Arr(vec![V::Num(e.mz.0), V::Num(e.mz.1)]))),
            ])
        })
        .collect();
    if !d.transitions.is_empty() {
        let tr = d
            .transitions
            .iter()
            .take(MAX_TRANSITIONS)
            .filter_map(|&(q1, q3, p)| {
                obj(vec![
                    ("q1", num(Some(q1))),
                    ("q3", num(Some(q3))),
                    (
                        "polarity",
                        (p != 0).then(|| V::s(if p < 0 { "negative" } else { "positive" })),
                    ),
                ])
            });
        experiments.push(obj(vec![
            ("index", num(Some((experiments.len() + 1) as f64))),
            ("type", Some(V::s("MRM"))),
            ("transitions", Some(V::Arr(tr.collect()))),
        ]));
    }
    experiments
}

/// The `instrument` section: maker, model and the software that wrote the file.
fn instrument(fam: Fam, m: &Meta) -> Option<V> {
    let s = |t: &Option<String>| t.as_deref().and_then(text);
    obj(vec![
        ("manufacturer", Some(V::s("Shimadzu"))),
        ("model", s(&m.model)),
        (
            "software",
            obj(vec![
                ("name", Some(V::s(software(fam)))),
                ("version", s(&m.software)),
            ])
            .map(|v| V::Arr(vec![v])),
        ),
    ])
}

/// The `method/1` document. `con_identita` false leaves out the operator and the fields that name a person, a computer, a serial or a path (the one inside an mzML).
pub(super) fn document(
    (name, dim, sha1): (&str, u64, &str),
    fam: Fam,
    d: &Data,
    m: &Meta,
    with_identity: bool,
) -> String {
    let src = Source {
        format: "shimadzu",
        files: vec![SrcFile {
            name: name.to_string(),
            sha1: Some(sha1.to_string()),
            bytes: dim,
        }],
        sample: None,
    };
    let s = |t: &Option<String>| t.as_deref().and_then(text);
    let experiments = experiments(d);
    let warnings = m.warnings.iter().filter_map(|location| {
        obj(vec![
            ("key", Some(V::s("meta.notDecoded"))),
            ("place", text(location)),
        ])
    });
    let doc = obj(vec![
        ("schema", Some(V::s(method::SCHEMA))),
        ("origin", method::origin(&src, m.created.as_deref())),
        ("instrument", instrument(fam, m)),
        (
            "sample",
            obj(vec![
                ("name", s(&m.campione)),
                ("id", s(&m.id)),
                ("vial", s(&m.vial)),
                ("injection_uL", num(m.injection_ul)),
                ("method_file", s(&m.method_file)),
            ]),
        ),
        (
            "operator",
            if with_identity {
                obj(vec![("user", s(&m.operatore))])
            } else {
                None
            },
        ),
        ("lc", m.program.as_ref().and_then(lc_program::section)),
        (
            "ms",
            obj(vec![
                (
                    "source",
                    (fam == Fam::Gc).then(|| V::Obj(vec![("type", V::s("EI"))])),
                ),
                (
                    "periods",
                    obj(vec![(
                        "experiments",
                        Some(V::Arr(experiments.into_iter().flatten().collect())),
                    )])
                    .map(|p| V::Arr(vec![p])),
                ),
            ]),
        ),
        (
            "fields",
            Some(V::Arr(
                m.fields
                    .iter()
                    .filter(|c| with_identity || !c.identita)
                    .filter_map(Field::json)
                    .collect(),
            )),
        ),
        ("warnings", Some(V::Arr(warnings.collect()))),
    ]);
    doc.map_or_else(String::new, |d| d.json())
}

fn software(fam: Fam) -> &'static str {
    match fam {
        Fam::Gc => "GCMSsolution",
        Fam::ItTof => "LCMSsolution",
        _ => "LabSolutions",
    }
}

/// The header of the mzML: instrument, source file and its hash, the program, and the document without identities in the `<run>`.
pub(super) fn header(id: (&str, u64, &str), fam: Fam, d: &Data, m: &Meta) -> Header {
    let name = id.0;
    let mut h = Header {
        run: name.rsplit_once('.').map_or(name, |(s, _)| s).to_string(),
        software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
        instrument: Some(model_term(m.model.as_deref())),
        acquired: m.created.clone(),
        ..Header::default()
    };
    if fam == Fam::Gc {
        h.components.push((
            "source".into(),
            "MS:1000389".into(),
            "electron ionization".into(),
        ));
    }
    let first = if fam == Fam::ItTof {
        ("MS:1000264", "ion trap")
    } else {
        ("MS:1000081", "quadrupole")
    };
    if fam != Fam::Lss {
        h.components
            .push(("analyzer".into(), first.0.into(), first.1.into()));
    }
    if matches!(fam, Fam::QTof | Fam::ItTof) {
        h.components.push((
            "analyzer".into(),
            "MS:1000084".into(),
            "time-of-flight".into(),
        ));
    }
    h.sources.push(name.to_string());
    h.source_sha1.push(id.2.to_string());
    h.extra_software.push((
        "MS:1001557".to_string(),
        software(fam).to_string(),
        m.software.clone().unwrap_or_default(),
    ));
    // the types of the triple-quadrupole scans that have a term of their own
    for (acc, name) in d.products.iter().filter_map(|p| p.term()) {
        if h.content.iter().all(|(a, _)| a != acc) {
            h.content.push((acc.into(), name.into()));
        }
    }
    h.sample = m.campione.clone().map(|n| ("1".to_string(), n));
    h.run_params.push((
        method::USERPARAM.to_string(),
        document(id, fam, d, m, false),
    ));
    h
}
