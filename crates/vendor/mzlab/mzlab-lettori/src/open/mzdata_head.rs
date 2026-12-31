//! What the header of an mzData file says (before the first spectrum): instrument, sample, programs, files and the components; used by `mzdata`.

use super::mzxml_scan::{attr, name, tags};

/// What the header of the file says (before the first spectrum).
#[derive(Default)]
pub(super) struct Cabin {
    pub(super) model: Option<String>,
    pub(super) sample: Option<String>,
    pub(super) software: Vec<(String, String)>,
    pub(super) files: Vec<String>,
    pub(super) source: Option<String>,
    pub(super) analyzer: Option<String>,
    pub(super) detector: Option<String>,
}

pub(super) fn cabin(head: &str) -> Cabin {
    let mut c = Cabin::default();
    let mut in_sw = false;
    let mut sw: (String, String) = Default::default();
    let body = |after: usize| {
        let t = head.get(after..).and_then(|x| x.split('<').next());
        super::mzml_header::unescape(t.unwrap_or("").trim())
    };
    let mut section = "";
    tags(head, &mut |g, after| {
        let n = name(g);
        match n {
            "instrumentName" => c.model = Some(body(after)).filter(|v| !v.is_empty()),
            "sampleName" => c.sample = Some(body(after)).filter(|v| !v.is_empty()),
            "nameOfFile" => c.files.push(body(after)),
            "software" => in_sw = true,
            "/software" => {
                if !sw.0.is_empty() {
                    c.software.push(std::mem::take(&mut sw));
                }
                in_sw = false;
            }
            "name" if in_sw => sw.0 = body(after),
            "version" if in_sw => sw.1 = body(after),
            "source" | "analyzerList" | "detector" => section = n,
            "cvParam" | "userParam" => {
                let v = super::mzml_header::unescape(attr(g, "value").trim());
                let slot = match (section, attr(g, "name")) {
                    ("source", "InterfaceType" | "IonizationType") => Some(&mut c.source),
                    ("analyzerList", "AnalyzerType") => Some(&mut c.analyzer),
                    ("detector", "DetectorType") => Some(&mut c.detector),
                    _ => None,
                };
                if let Some(s) = slot.filter(|s| s.is_none() && !v.is_empty()) {
                    *s = Some(v);
                }
            }
            _ => {}
        }
        true
    });
    c
}
