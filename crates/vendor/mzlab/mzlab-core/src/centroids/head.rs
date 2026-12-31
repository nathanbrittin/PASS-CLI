//! The header of the centroid copy of an mzML: the instrument, the sources, the programs and the run of the original, as `Header` can say them.

use std::io::Read;

use crate::error::Result;
use crate::mzmlwrite::{generic_term, generic_user_name, Header};
use crate::spechead::tags::{items, Item, Kind, Tag};
use crate::spechead::{groups, Groups};

/// The most bytes read to find the first list of the run.
const HEAD_MAX: usize = 64 << 20;

/// The text of the file up to its first spectrum or chromatogram list.
pub(super) fn head_text(mut r: impl Read) -> Result<String> {
    let mut head: Vec<u8> = Vec::new();
    let mut piece = vec![0u8; 1 << 16];
    let end = loop {
        let from = head.len().saturating_sub(32);
        let n = r.read(&mut piece).map_err(crate::mzmlwrite::io)?;
        head.extend_from_slice(&piece[..n]);
        let list = [&b"spectrumList"[..], b"chromatogramList"]
            .iter()
            .filter_map(|w| head[from..].windows(w.len()).position(|x| x == *w))
            .min();
        match list {
            // the tag is open: the scanner stops before it
            Some(p) => break from + p,
            None if n == 0 || head.len() > HEAD_MAX => break head.len(),
            None => {}
        }
    };
    head.truncate(end);
    let start = head.clone();
    let head = crate::mzml::in_utf8(head, &start[..start.len().min(1024)]);
    Ok(String::from_utf8_lossy(&head).into_owned())
}

/// The header of the copy and the ids of the instrument configurations, in the order of `Header::configs`.
#[derive(Default)]
pub(super) struct Original {
    pub(super) header: Header,
    ids: Vec<String>,
    default: Option<String>,
}

impl Original {
    /// The number of the configuration `id` (the one of the run when the scan names none) as `SpectrumExtra::ic`: 0 with a single one.
    pub(super) fn config(&self, id: Option<&str>) -> u8 {
        if self.header.configs.len() < 2 {
            return 0;
        }
        let id = id.or(self.default.as_deref());
        self.ids
            .iter()
            .position(|x| Some(x.as_str()) == id)
            .map_or(1, |i| u8::try_from(i + 1).unwrap_or(0))
    }

    /// A cvParam, or a userParam (no accession), inside `parent`.
    fn param(&mut self, parent: &str, acc: &str, name: &str, value: &str) {
        let h = &mut self.header;
        let text = |t: &mut (String, String)| {
            if let Some(cv) = generic_term(&t.0)
                && t.1 == cv
                && generic_user_name(cv) == name
            {
                t.1 = value.to_string();
            }
        };
        let term = || (acc.to_string(), name.to_string());
        let user = acc.is_empty();
        match parent {
            "run" if user => h.run_params.push((name.into(), value.into())),
            "fileContent" if !user => match acc {
                "MS:1000579" => h.no_ms1 = false,
                "MS:1000127" | "MS:1000128" => {}
                _ => h.content.push(term()),
            },
            "sourceFile" if acc == "MS:1000569" => h.source_sha1.push(value.into()),
            "sourceFile" if !user && h.sources.len() == 1 => h.source_cv.push(term()),
            "instrumentConfiguration" if self.ids.len() == 1 => match &mut h.instrument {
                _ if acc == "MS:1000529" => {
                    h.serial = Some(value.to_string()).filter(|s| !s.is_empty())
                }
                Some(i) if user => text(i),
                None if !user => h.instrument = Some(term()),
                _ => {}
            },
            "source" | "analyzer" | "detector" if !user => {
                if let Some(c) = h.configs.last_mut() {
                    c.push((parent.into(), acc.into(), name.into()));
                }
            }
            "software" => match h.extra_software.last_mut() {
                Some(s) if s.0.is_empty() && !user => {
                    // an unregistered program: its name is the value of the term
                    let own = acc == "MS:1000799" && !value.is_empty();
                    (s.0, s.1) = (acc.into(), if own { value } else { name }.into());
                }
                Some(s) if user => {
                    let mut t = (s.0.clone(), s.1.clone());
                    text(&mut t);
                    s.1 = t.1;
                }
                _ => {}
            },
            _ => {}
        }
    }

    fn open(&mut self, t: &Tag, parent: &str, groups: &Groups) {
        let get = |k: &str| t.get(k).unwrap_or("").to_string();
        let h = &mut self.header;
        match t.name {
            "fileContent" => h.no_ms1 = true,
            "sourceFile" => h.sources.push(get("name")),
            "sample" if h.sample.is_none() => h.sample = Some((get("id"), get("name"))),
            "software" => h
                .extra_software
                .push((String::new(), String::new(), get("version"))),
            "instrumentConfiguration" => {
                self.ids.push(get("id"));
                h.configs.push(Vec::new());
            }
            "run" => {
                h.acquired = Some(get("startTimeStamp")).filter(|t| !t.is_empty());
                self.default = t
                    .get("defaultInstrumentConfigurationRef")
                    .map(str::to_string);
            }
            "referenceableParamGroupRef" => {
                for x in groups.get(&get("ref")).into_iter().flatten() {
                    self.param(parent, &x.acc, &x.name, &x.value);
                }
            }
            "cvParam" => self.param(parent, &get("accession"), &get("name"), &get("value")),
            "userParam" => self.param(parent, "", &get("name"), &get("value")),
            _ => {}
        }
    }
}

/// The header of the centroid mzML of the file `name`, whose text up to its lists is `head`.
pub(super) fn header_of(head: &str, name: &str) -> Original {
    let mut o = Original::default();
    let groups = groups(head);
    let mut stack: Vec<&str> = Vec::new();
    for t in items(head) {
        let Item::Tag(t) = t else { continue };
        if t.kind == Kind::Close {
            stack.pop();
            continue;
        }
        o.open(&t, stack.last().copied().unwrap_or(""), &groups);
        if t.kind == Kind::Open {
            stack.push(t.name);
        }
    }
    let h = &mut o.header;
    h.run = name
        .trim_end_matches(".mzML")
        .trim_end_matches(".mzml")
        .to_string();
    if h.sources.is_empty() {
        h.sources.push(name.to_string());
    }
    h.extra_software.retain(|s| !s.0.is_empty());
    h.software = ("mzLab".into(), env!("CARGO_PKG_VERSION").into());
    h.centroided = true;
    // the profile scans became centroids and the others were
    h.content
        .push(("MS:1000127".into(), "centroid spectrum".into()));
    if h.configs.len() == 1 {
        h.components = h.configs.remove(0);
    }
    o
}
