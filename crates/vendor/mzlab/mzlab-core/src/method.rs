//! `method/1`: the acquisition method of one sample (instrument, source, experiments, LC, detectors, log) as one JSON document, whatever file it comes from
//! (`.dam`, `.wiff`, the mzML that carries it). Spec: `docs/agenti/method.md`, schema `mzlab/web/schemi/method-1.json`. An unknown value is ABSENT (never null, never 0).
//! This file: the tree, the `.dam` adapter, the SHA-1 helpers and the `userParam` of the mzML; the `.wiff` adapter is `method_wiff.rs`.

use crate::error::Result;
use crate::idxread::ReadAt;
use crate::json::Out;
use crate::methodinfo::{Experiment, Kind, Lc, Method, Param};
use sha1::{Digest as _, Sha1};

pub const SCHEMA: &str = "method/1";
/// Name of the `userParam` of the mzML `<run>` that holds the document (`docs/agenti/method.md`).
pub const USERPARAM: &str = "mzLab method/1";
pub const READER: &str = "mzlab-core";

/// A JSON value of the document; objects keep the order they are built in.
#[derive(Debug, Clone, PartialEq)]
pub enum V {
    Num(f64),
    Bool(bool),
    Str(String),
    Arr(Vec<V>),
    Obj(Vec<(&'static str, V)>),
}

impl V {
    pub fn s(t: impl Into<String>) -> V {
        V::Str(t.into())
    }
    pub fn write(&self, o: &mut Out) {
        match self {
            V::Num(x) => drop(o.num(*x)),
            V::Bool(b) => drop(o.raw(if *b { "true" } else { "false" })),
            V::Str(t) => drop(o.str(t)),
            V::Arr(a) => {
                o.raw("[");
                for (i, v) in a.iter().enumerate() {
                    o.raw(if i > 0 { "," } else { "" });
                    v.write(o);
                }
                o.raw("]");
            }
            V::Obj(f) => {
                o.raw("{");
                for (i, (k, v)) in f.iter().enumerate() {
                    o.raw(if i > 0 { "," } else { "" }).str(k).raw(":");
                    v.write(o);
                }
                o.raw("}");
            }
        }
    }
    pub fn json(&self) -> String {
        let mut o = Out::default();
        self.write(&mut o);
        o.0
    }
    /// The value of a field of an object (tests, adapters).
    pub fn get(&self, k: &str) -> Option<&V> {
        match self {
            V::Obj(f) => f.iter().find(|(n, _)| *n == k).map(|(_, v)| v),
            _ => None,
        }
    }
}

/// An object from `(name, value)` pairs, leaving out the absent ones and the empty lists/objects (an empty section does not exist).
#[inline(never)]
pub fn obj(items: Vec<(&'static str, Option<V>)>) -> Option<V> {
    let f: Vec<(&'static str, V)> = items
        .into_iter()
        .filter_map(|(k, v)| v.map(|v| (k, v)))
        .filter(|(_, v)| {
            !matches!(v, V::Arr(a) if a.is_empty()) && !matches!(v, V::Obj(f) if f.is_empty())
        })
        .collect();
    (!f.is_empty()).then_some(V::Obj(f))
}

pub fn num(x: Option<f64>) -> Option<V> {
    x.filter(|v| v.is_finite()).map(V::Num)
}

#[inline(never)]
pub fn text(t: &str) -> Option<V> {
    let t = t.trim();
    (!t.is_empty()).then(|| V::s(t))
}

/// One file the sample comes from: name, SHA-1 (when read) and size.
#[derive(Debug, Clone, Default)]
pub struct SrcFile {
    pub name: String,
    pub sha1: Option<String>,
    pub bytes: u64,
}

/// Where the document comes from (`origin`).
#[derive(Debug, Clone, Default)]
pub struct Source {
    pub format: &'static str,
    pub files: Vec<SrcFile>,
    pub sample: Option<u32>,
}

/// `origin`; `created` = when the source file was made, as the file says (local time of the instrument PC, no zone).
pub fn origin(src: &Source, created: Option<&str>) -> Option<V> {
    origin_at(src, created, None)
}

/// As `origin`, with `path` = the path the file had where it was acquired (`source_path`), when the file holds one.
pub fn origin_at(src: &Source, created: Option<&str>, path: Option<&str>) -> Option<V> {
    origin_of_sample(src, created, created, path)
}

/// As `origin_at`, for a file with several samples: `acquired` = when this one started, `created` = when the file was made.
pub fn origin_of_sample(
    src: &Source,
    created: Option<&str>,
    acquired: Option<&str>,
    path: Option<&str>,
) -> Option<V> {
    let files: Vec<V> = src
        .files
        .iter()
        .filter_map(|f| {
            obj(vec![
                ("name", text(&f.name)),
                ("sha1", f.sha1.as_deref().and_then(text)),
                ("byte", (f.bytes > 0).then_some(V::Num(f.bytes as f64))),
            ])
        })
        .collect();
    obj(vec![
        ("format", Some(V::s(src.format))),
        ("file", Some(V::Arr(files))),
        ("sample", src.sample.map(|n| V::Num(n as f64))),
        ("file_created", created.and_then(text)),
        ("acquired", acquired.and_then(text)),
        ("source_path", path.and_then(text)),
        (
            "reader",
            obj(vec![
                ("name", Some(V::s(READER))),
                ("version", Some(V::s(env!("CARGO_PKG_VERSION")))),
            ]),
        ),
    ])
}

/// Parameters sorted by id: the order the file stores them in is an accident of the writer (a `.dam` and the same method inside a `.wiff` differ).
fn params(p: &[Param]) -> V {
    let mut p: Vec<&Param> = p.iter().collect();
    crate::sortc::slice_by(&mut p, |a, b| a.id.cmp(&b.id));
    V::Arr(
        p.into_iter()
            .filter_map(|p| {
                obj(vec![
                    ("id", text(&p.id)),
                    ("label", text(p.label)),
                    ("value", num(Some(p.value))),
                    ("unit", text(p.unit)),
                ])
            })
            .collect(),
    )
}

/// The type only when the method data say it (a list of transitions); the name of a file is no evidence.
fn experiment_type(e: &crate::methodinfo::Experiment) -> Option<&'static str> {
    matches!(e.kind, Kind::Mrm(_)).then_some("MRM")
}

/// The `transitions` array of an MRM experiment.
fn transitions_json(tr: &[crate::methodinfo::Transition]) -> V {
    V::Arr(
        tr.iter()
            .filter_map(|t| {
                obj(vec![
                    ("q1", num(Some(t.q1))),
                    ("q3", num(Some(t.q3))),
                    ("dwell_ms", num(Some(t.dwell))),
                    ("ce_eV", num(t.ce)),
                    ("dp_V", num(t.dp)),
                    ("ep_V", num(t.ep)),
                    ("cep_V", num(t.cep)),
                    ("cxp_V", num(t.cxp)),
                    ("name", text(&t.name)),
                ])
            })
            .collect(),
    )
}

/// An experiment of the method `m` as `ms.periods[].experiments[]` gives it.
fn experiment_json(m: &Method, e: &Experiment) -> Option<V> {
    let (mz, transitions) = match &e.kind {
        Kind::Mrm(tr) => (None, transitions_json(tr)),
        Kind::Scan { range, .. } => (
            range.map(|r| V::Arr(vec![V::Num(r[0]), V::Num(r[1])])),
            V::Arr(vec![]),
        ),
    };
    let list = |v: &[f64]| (!v.is_empty()).then(|| V::Arr(v.iter().map(|&c| V::Num(c)).collect()));
    let (ce, ces, dp, precursor, code) = match &e.kind {
        Kind::Scan {
            ce,
            ces,
            dp,
            precursor,
            code,
            ..
        } => (list(ce), list(ces), list(dp), num(*precursor), *code),
        Kind::Mrm(_) => (None, None, None, None, None),
    };
    let scan_type = crate::wiff::modes::tag(code).map(V::s);
    obj(vec![
        ("index", Some(V::Num(e.index as f64))),
        ("type", experiment_type(e).map(V::s)),
        ("mz", mz),
        ("scan_type", scan_type),
        ("precursor_mz", precursor),
        ("ce_eV", ce),
        ("ces_eV", ces),
        ("dp_V", dp),
        (
            "fill_time_ms",
            num(e.fill.filter(|f| !f.dynamic).map(|f| f.ms)),
        ),
        (
            "fill_time_mode",
            e.fill
                .map(|f| V::s(if f.dynamic { "dynamic" } else { "fixed" })),
        ),
        ("scan_rate_Da_s", num(e.fill.map(|f| f.rate))),
        ("q1_resolution", e.q1_resolution.map(V::s)),
        // damaged streams of the experiment (counted here, never dropped silently)
        (
            "damaged",
            (!e.damaged.is_empty()).then(|| V::Arr(e.damaged.iter().map(|d| V::s(*d)).collect())),
        ),
        ("parameters", Some(params(&m.compound))),
        ("transitions", Some(transitions)),
    ])
}

/// `ms`: the source and the experiments of a method, by period. `source_type`: the kind of
/// source as the instrument reported it (the log of a `.wiff`: «Turbo Spray»); a method alone does not say, so it is absent then.
pub fn ms_section(m: &Method, source_type: Option<&str>) -> Option<V> {
    let of_period = |p: usize| {
        let exps = m.experiments.iter().filter(|e| e.period == p);
        V::Arr(exps.filter_map(|e| experiment_json(m, e)).collect())
    };
    let last = m.experiments.iter().map(|e| e.period).max().unwrap_or(0);
    let periods: Vec<V> = (0..=last)
        .filter_map(|p| obj(vec![("experiments", Some(of_period(p)))]))
        .collect();
    obj(vec![
        (
            "source",
            obj(vec![
                ("type", source_type.and_then(text)),
                ("parameters", Some(params(&m.source))),
            ]),
        ),
        ("periods", (!periods.is_empty()).then_some(V::Arr(periods))),
    ])
}

/// `lc` and `detectors` of a method (the LC method XML).
pub fn lc_sections(lc: &Lc) -> (Option<V>, Option<V>) {
    let grad: Vec<V> = lc
        .gradient
        .iter()
        .filter_map(|g| {
            obj(vec![
                ("t_min", num(Some(g.t))),
                ("B_pct", num(g.b)),
                ("flow_mL_min", num(g.flow)),
            ])
        })
        .collect();
    let sources = obj(lc
        .src
        .iter()
        .filter(|(k, _)| *k != "pda")
        .map(|(k, s)| (*k, obj(vec![("kind", text(s.kind)), ("at", text(&s.at))])))
        .collect());
    let lc_v = obj(vec![
        ("gradient", Some(V::Arr(grad))),
        ("flow_mL_min", num(lc.flow)),
        ("B_start_pct", num(lc.b0)),
        ("oven_C", num(lc.oven)),
        ("duration_min", num(lc.run_time)),
        ("sources", sources),
    ]);
    let p = &lc.pda;
    let channels: Vec<V> = lc
        .channels
        .iter()
        .filter_map(|(w, bw)| obj(vec![("nm", num(Some(*w))), ("bandwidth_nm", num(*bw))]))
        .collect();
    let nm = match (p.start, p.stop) {
        (Some(a), Some(b)) => Some(V::Arr(vec![V::Num(a), V::Num(b)])),
        _ => None,
    };
    let det = obj(vec![
        ("type", Some(V::s("PDA"))),
        ("nm", nm),
        ("step_nm", num(p.step)),
        ("frequency_Hz", num(p.freq)),
        ("lamp", text(&p.lamp)),
        ("cell_C", num(p.cell)),
        ("slit_nm", num(p.slit)),
        ("channels", Some(V::Arr(channels))),
        (
            "source",
            lc.src
                .iter()
                .find(|(k, _)| *k == "pda")
                .and_then(|(_, s)| obj(vec![("kind", text(s.kind)), ("at", text(&s.at))])),
        ),
    ]);
    // a detector with only its type is no information: it exists when the method says something about it
    let det = det
        .filter(|d| matches!(d, V::Obj(f) if f.iter().filter(|(k, _)| *k != "source").count() > 1));
    (lc_v, det.map(|d| V::Arr(vec![d])))
}

/// The document of a method read from a `.dam` (or from a method of a `.wiff`, without the rest of the sample).
pub fn from_dam(m: &Method, src: &Source) -> String {
    let (lc, det) = m.lc.as_ref().map_or((None, None), lc_sections);
    let file = src.files.first().map(|f| f.name.clone());
    let doc = obj(vec![
        ("schema", Some(V::s(SCHEMA))),
        ("origin", origin(src, None)),
        (
            "sample",
            obj(vec![("method_file", file.as_deref().and_then(text))]),
        ),
        ("ms", ms_section(m, None)),
        ("lc", lc),
        ("detectors", det),
    ]);
    doc.map_or_else(String::new, |d| d.json())
}

/// SHA-1 (lower-case hex) of the first `size` bytes of `r`, read in blocks of 1 MB.
pub fn sha1_hex<R: ReadAt>(r: &mut R, size: u64) -> Result<String> {
    sha1_of(r, size)
}

/// `sha1_hex` as one function for every reader: the engine of the site, which has a single reader of its own, carries one copy of the loop instead of one for each.
pub fn sha1_dyn(r: &mut dyn ReadAt, size: u64) -> Result<String> {
    sha1_of(r, size)
}

#[inline(always)]
fn sha1_of<R: ReadAt + ?Sized>(r: &mut R, size: u64) -> Result<String> {
    let mut h = Sha1::new();
    // one block of at most 1 MB, none for an empty member: an archive of small members does not allocate 1 MB for each
    let mut buf = vec![0u8; size.min(1 << 20) as usize];
    let mut at = 0u64;
    while at < size {
        let n = (size - at).min(buf.len() as u64) as usize;
        r.read_at(at, &mut buf[..n])?;
        h.update(&buf[..n]);
        at += n as u64;
    }
    Ok(hex(&h.finalize()))
}

/// SHA-1 (lower-case hex) of bytes already in memory.
pub fn sha1_hex_bytes(b: &[u8]) -> String {
    hex(&Sha1::digest(b))
}

fn hex(digest: &[u8]) -> String {
    let mut hex = String::with_capacity(2 * digest.len());
    for &b in digest {
        hex.push(char::from(b"0123456789abcdef"[usize::from(b >> 4)]));
        hex.push(char::from(b"0123456789abcdef"[usize::from(b & 15)]));
    }
    hex
}

/// `(file name, SHA-1)` of every `<sourceFile>` of an mzML header (as ProteoWizard writes it: the SHA-1 is the cvParam MS:1000569).
pub fn source_sha1s(head: &str) -> Vec<(String, String)> {
    let mut out = vec![];
    let mut rest = head;
    while let Some(p) = rest.find("<sourceFile ") {
        let t = &rest[p..];
        let end = t.find("</sourceFile>").unwrap_or(t.len());
        let block = &t[..end];
        let attr = |k: &str| {
            block
                .find(k)
                .and_then(|a| block[a + k.len()..].split('"').next())
                .map(String::from)
        };
        if let (Some(name), Some(a)) = (attr(" name=\""), block.find("MS:1000569"))
            && let Some(v) = block[a..]
                .find("value=\"")
                .and_then(|b| block[a + b + 7..].split('"').next())
        {
            out.push((name, v.to_ascii_lowercase()));
        }
        rest = &t[end..];
    }
    out
}

/// `sample=N` of the nativeID of an mzML id (ProteoWizard's SCIEX format: `sample=1 period=1 cycle=3 experiment=1`, or `SRM SIC … sample=1 …`).
pub fn sample_of_id(id: &str) -> Option<u32> {
    let p = id.find("sample=")?;
    id[p + 7..]
        .split(|c: char| !c.is_ascii_digit())
        .next()?
        .parse()
        .ok()
}

fn xml_escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
        .replace('\n', "&#10;")
        .replace('\r', "&#13;")
        .replace('\t', "&#9;")
}

/// The entities that `xml_escape` and the mzML writer (`mzmlwrite::esc`) produce, replaced back.
pub fn xml_unescape(s: &str) -> String {
    s.replace("&#9;", "\t")
        .replace("&#13;", "\r")
        .replace("&#10;", "\n")
        .replace("&lt;", "<")
        .replace("&gt;", ">")
        .replace("&quot;", "\"")
        .replace("&amp;", "&")
}

/// The `<userParam>` that carries the document in the `<run>` of an mzML.
pub fn userparam_xml(doc: &str) -> String {
    format!(
        "<userParam name=\"{USERPARAM}\" type=\"xsd:string\" value=\"{}\"/>",
        xml_escape(doc)
    )
}

/// The document an mzML carries (`None` when its header has none): what `userparam_xml` wrote.
pub fn from_userparam(head: &str) -> Option<String> {
    let p = head.find(&format!("name=\"{USERPARAM}\""))?;
    let t = &head[p..head[p..].find("/>").map_or(head.len(), |e| p + e)];
    let v = &t[t.find("value=\"")? + 7..];
    Some(xml_unescape(&v[..v.rfind('"')?]))
}

#[cfg(test)]
#[path = "method_tests.rs"]
mod tests;
