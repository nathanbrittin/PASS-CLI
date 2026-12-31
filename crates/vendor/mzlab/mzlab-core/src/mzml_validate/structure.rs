//! The pass over the file: a stack of the open elements (for the paths and the `count` of each list), the spectrum or chromatogram being read, and the
//! checks that need the whole element (arrays against `defaultArrayLength`, order of m/z, required terms).

use std::collections::HashSet;
use std::io::Read;

use quick_xml::events::Event;
use quick_xml::Reader;

use super::array::{Arr, Kind};
use super::elements::{push, Attrs};
use super::index::{Idx, Tee};
use super::{ChromInfo, Item, Problem, Report, Severity, SpecInfo};
use crate::error::Result;
use crate::mzmlarray::Inflate;

mod base;
mod closes;
mod opens;
#[cfg(test)]
mod req_tests;

/// The pass stops after this many errors: a file that is wrong everywhere says so in the first thousand lines. Warnings never stop it, or a fault
/// after them would go unread and the file would pass as valid: past this number they are only counted.
const MAX_PROBLEMS: usize = 1000;

/// Children each element must have (the schema's `minOccurs="1"` ones that a writer can forget).
const REQUIRED: [(&str, &[&str]); 4] = [
    (
        "mzML",
        &[
            "cvList",
            "fileDescription",
            "softwareList",
            "instrumentConfigurationList",
            "dataProcessingList",
            "run",
        ],
    ),
    ("indexedmzML", &["mzML"]),
    ("fileDescription", &["fileContent"]),
    ("binaryDataArray", &["binary"]),
];

/// Required-child bit for `(parent, child)`; `0` for elements without required children or non-required children.
pub(super) fn required_bit(parent: &str, child: &str) -> u8 {
    let Some((_, needed)) = REQUIRED.iter().find(|(p, _)| *p == parent) else {
        return 0;
    };
    needed
        .iter()
        .position(|r| *r == child)
        .map_or(0, |i| 1u8 << i)
}

struct Frame {
    name: String,
    /// `name`, or `name[index]` for a spectrum and a chromatogram.
    label: String,
    /// Children that count for `count` (everything but the parameters).
    kids: usize,
    declared: Option<usize>,
    /// Bitmask of required children seen on this parent (`bit i` maps to `REQUIRED[parent][i]`).
    seen_req: u8,
}

/// The spectrum or chromatogram being read.
#[derive(Default)]
struct Cur {
    chrom: bool,
    terms: Vec<String>,
    declared: Option<usize>,
    /// (kind, values, `arrayLength` of the array) of each array that decoded.
    arrays: Vec<(Kind, Vec<f64>, Option<usize>)>,
    failed: bool,
    spec: SpecInfo,
    chromatogram: ChromInfo,
}

struct Walk<'a> {
    probs: Vec<Problem>,
    /// Findings already counted by `limit`, the errors and the warnings among them, and the warnings left out.
    counted: usize,
    errors: usize,
    warnings: usize,
    unlisted: usize,
    stack: Vec<Frame>,
    cvs: HashSet<String>,
    ids: HashSet<String>,
    cur: Option<Cur>,
    arr: Option<Arr>,
    idx: Idx,
    inf: Inflate,
    text: String,
    cap: bool,
    spectra: usize,
    chroms: usize,
    root: Option<String>,
    sink: &'a mut dyn FnMut(Item),
}

fn too_large(limit: usize) -> crate::error::Error {
    crate::error::Error::new("err.file.mzmlInvalid")
        .with("detail", format!("XML event or text exceeds {limit} bytes"))
}

// All fragments of a captured field share one decoded byte budget.
fn append(field: &mut String, limit: usize, fragment: &str) -> Result<()> {
    if fragment.len() > limit.saturating_sub(field.len()) {
        return Err(too_large(limit));
    }
    field.push_str(fragment);
    Ok(())
}

pub(super) fn run<R: Read>(
    reader: R,
    sink: &mut dyn FnMut(Item),
    event_limit: usize,
) -> Result<Report> {
    let mut xml = Reader::from_reader(Tee::new(reader));
    let mut buf = Vec::new();
    let mut w = Walk::new(sink);
    let mut stopped = false;
    let mut doc = super::wellformed::Doc::default();
    loop {
        let pos = xml.buffer_position();
        xml.get_mut().begin_event(event_limit);
        let event = xml.read_event_into(&mut buf);
        if xml.get_ref().exceeded {
            return Err(too_large(event_limit));
        }
        let ev = match event {
            Ok(ev) => ev,
            Err(e) => {
                w.fatal(format!("{e} at byte {}", xml.buffer_position()));
                stopped = true;
                break;
            }
        };
        match super::wellformed::check(&ev, w.stack.len(), &mut doc) {
            Ok(Some(c)) if w.cap => append(&mut w.text, event_limit, c.encode_utf8(&mut [0; 4]))?,
            Ok(_) => {}
            Err(why) => {
                w.fatal(format!("not well-formed XML: {why} (byte {pos})"));
                stopped = true;
                break;
            }
        };
        match ev {
            Event::Eof => break,
            Event::Start(ref e) | Event::Empty(ref e) => {
                let name = e.name().into_inner();
                if name == "fileChecksum" {
                    w.idx.computed = Some(xml.get_ref().hex());
                    w.idx.computed_pwiz = Some(xml.get_ref().hex_before_last());
                }
                w.start(name, &Attrs::of(e), pos);
                if matches!(ev, Event::Empty(_)) {
                    w.end(name);
                }
            }
            Event::End(ref e) => w.end(e.name().into_inner()),
            Event::Text(ref t) => {
                let text = t.xml10_content();
                if w.idx.list_at.is_none() && text.chars().all(char::is_whitespace) {
                    w.idx.list_ws_at = Some(pos); // an `indexListOffset` may point at the start of that line
                }
                if w.cap {
                    append(&mut w.text, event_limit, &text)?;
                }
            }
            Event::CData(ref t) if w.cap => append(&mut w.text, event_limit, &t.xml10_content())?,
            _ => {}
        }
        buf.clear();
        if w.limit() {
            push(
                &mut w.probs,
                Severity::Warning,
                "",
                "limit",
                format!("stopped after {MAX_PROBLEMS} errors"),
            );
            stopped = true;
            break;
        }
    }
    Ok(w.finish(stopped))
}
