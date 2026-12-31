//! The items of a Chromeleon sequence (docs/agenti/traces.md): its `.cmd` is a protocol-buffer message with the headers of the items (field 18) and then their bodies (field 19).
//! A body names its item, and a sequence that keeps its history has the older versions of a body after the current one. Only the fields named here are read.
use crate::traces::About;
use mzlab_core::sortc;

/// An injection: its channels, and what the sequence says of it.
#[derive(Default)]
pub(super) struct Injection {
    id: Vec<u8>,
    pub(super) name: String,
    pub(super) channels: Vec<Channel>,
    /// The spectra of its diode arrays.
    pub(super) fields: Vec<Channel>,
    /// The `.raw` of its mass spectrometer.
    pub(super) masses: Option<Channel>,
    /// Raw data of a kind that is not read.
    pub(super) unread: Vec<String>,
    pub(super) about: About,
}

pub(super) struct Channel {
    pub(super) name: String,
    /// The id of its raw data, the date and the time of day: `2024\01\02\101112013.raw`.
    pub(super) raw: String,
    pub(super) points: usize,
    pub(super) unit: String,
    /// What it measures: `Absorbance`, `Current`, `Pressure`.
    pub(super) quantity: String,
}

impl Channel {
    /// A curve of the instrument (a pressure, a temperature), not of a detector.
    fn service(&self) -> bool {
        let of = |t: &str| self.quantity.contains(t);
        self.unit == "°C" || of("Pressure") || of("Temperature") || of("Flow")
    }
}

enum Value<'a> {
    Int(u64),
    Bytes(&'a [u8]),
}

/// A message: its fields one after the other, to the first that is not one.
struct Message<'a>(&'a [u8]);

fn varint(b: &mut &[u8]) -> Option<u64> {
    let mut v = 0;
    for k in 0..10 {
        let (&c, rest) = b.split_first()?;
        *b = rest;
        v |= u64::from(c & 0x7f) << (7 * k);
        if c < 0x80 {
            return Some(v);
        }
    }
    None
}

impl<'a> Iterator for Message<'a> {
    type Item = (u64, Value<'a>);

    fn next(&mut self) -> Option<Self::Item> {
        let key = varint(&mut self.0)?;
        let n = match key & 7 {
            0 => return Some((key >> 3, Value::Int(varint(&mut self.0)?))),
            1 => 8,
            2 => usize::try_from(varint(&mut self.0)?).ok()?,
            5 => 4,
            _ => return None,
        };
        let (value, rest) = self.0.split_at_checked(n)?;
        self.0 = rest;
        Some((key >> 3, Value::Bytes(value)))
    }
}

/// The bytes at the fields `path`, one inside the other.
fn at<'a>(b: &'a [u8], path: &[u64]) -> Option<&'a [u8]> {
    path.iter().try_fold(b, |b, field| {
        Message(b).find_map(|(f, v)| match v {
            Value::Bytes(v) if f == *field => Some(v),
            _ => None,
        })
    })
}

fn text(b: &[u8], path: &[u64]) -> String {
    let t = at(b, path).unwrap_or_default();
    String::from_utf8_lossy(t).trim().to_string()
}

fn integer(b: &[u8], path: &[u64], field: u64) -> Option<u64> {
    Message(at(b, path)?).find_map(|(f, v)| match v {
        Value::Int(v) if f == field => Some(v),
        _ => None,
    })
}

const ORIGIN: &str = "chromeleon";

/// The channel of a signal or of a field of spectra, whose description is the field `about` of its data.
fn channel(body: &[u8], raw: String, about: u64, values: u64) -> Channel {
    let name = text(body, &[28]);
    // `WVL:254 nm`
    let nm = text(body, &[5, about, 7]);
    let nm = nm.strip_prefix("WVL:").filter(|_| about == SIGNAL);
    // not twice, as in `EXT450NM`
    let nm = nm.filter(|nm| !name.contains(nm.split(' ').next().unwrap_or_default()));
    Channel {
        name: nm.map_or(name.clone(), |nm| format!("{name} {nm}")),
        raw,
        points: integer(body, &[5, about], 4).unwrap_or(0) as usize,
        unit: text(body, &[5, about, values, 3]),
        quantity: text(body, &[5, about, values, 4]),
    }
}

const SIGNAL: u64 = 3;
const SPECTRA: u64 = 4;

/// The headers of the items, each with the current version of its body.
fn paired<'a>(heads: &[&'a [u8]], bodies: &[&'a [u8]]) -> Vec<(&'a [u8], &'a [u8])> {
    let id = |body: &&'a [u8]| Some((at(body, &[25])?, *body));
    let mut of: Vec<(&[u8], &'a [u8])> = bodies.iter().filter_map(id).collect();
    // stable: of the versions of an item the first one stays first
    sortc::slice_by_key(&mut of, |b| b.0);
    let current = |id: &[u8]| {
        let k = of.partition_point(|b| b.0 < id);
        of.get(k).filter(|b| b.0 == id).map(|b| b.1)
    };
    let same = heads.len() == bodies.len();
    let one = |(k, head): (usize, &&'a [u8])| {
        let named = at(head, &[5]).and_then(current);
        // without its name the body is the one in the same place
        let placed = || bodies.get(k).copied().filter(|_| same);
        Some((*head, named.or_else(placed)?))
    };
    heads.iter().enumerate().filter_map(one).collect()
}

/// The injections of the `.cmd`, in the order of their times, with the name of the sequence and its instrument.
pub(super) fn read(cmd: &[u8]) -> Vec<Injection> {
    let part = |field: u64| {
        Message(cmd).filter_map(move |(f, v)| match v {
            Value::Bytes(v) if f == field => Some(v),
            _ => None,
        })
    };
    let heads: Vec<&[u8]> = part(18).collect();
    let bodies: Vec<&[u8]> = part(19).collect();
    let items = paired(&heads, &bodies);
    let kind = |head: &[u8]| text(head, &[3, 3]);
    let mut run: Vec<(&str, String)> = Vec::new();
    let mut out: Vec<Injection> = Vec::new();
    for (head, body) in &items {
        match kind(head).as_str() {
            "Sequence" => {
                run.push(("sequence", text(body, &[28])));
                run.push(("instrument", text(body, &[21, 2])));
                run.push(("Chromeleon", text(body, &[27, 1])));
            }
            "Injection" => out.push(injection(head, body)),
            _ => {}
        }
    }
    for (head, body) in &items {
        let kind = kind(head);
        let raw = text(body, &[5, 6]);
        let owner = at(head, &[6]).and_then(|id| out.iter_mut().find(|i| i.id == id));
        let Some(owner) = owner.filter(|_| !raw.is_empty()) else {
            continue;
        };
        match kind.as_str() {
            "Signal" => owner.channels.push(channel(body, raw, SIGNAL, 6)),
            "SpectralField" => owner.fields.push(channel(body, raw, SPECTRA, 7)),
            "MSRawItem" if owner.masses.is_none() => {
                owner.masses = Some(channel(body, raw, SIGNAL, 6));
            }
            // a log, and what the program computed from the data
            "AuditTrail" | "CustomRawItem" => {}
            _ => {
                let name = text(body, &[28]);
                owner.unread.push(format!("{name} ({kind})"));
            }
        }
    }
    for i in &mut out {
        // the detectors first; the file has no order of its own
        let key = |c: &Channel| (c.service(), c.name.clone());
        sortc::slice_by_key(&mut i.channels, key);
        let run = run.iter().filter(|r| !r.1.is_empty());
        i.about.fields.splice(
            0..0,
            run.map(|(k, v)| (ORIGIN, k.to_string(), v.clone(), String::new())),
        );
        i.about.model = (run_instrument(&i.about.fields)).filter(|m| !m.is_empty());
    }
    sortc::slice_by(&mut out, |a, b| {
        let key = |i: &Injection| (i.about.acquired.is_none(), i.about.acquired.clone());
        key(a).cmp(&key(b))
    });
    out
}

fn run_instrument(fields: &[(&str, String, String, String)]) -> Option<String> {
    let found = fields.iter().find(|f| f.1 == "instrument");
    found.map(|f| f.2.clone())
}

fn injection(head: &[u8], body: &[u8]) -> Injection {
    let name = text(body, &[28]);
    let volume = at(body, &[19, 6]).and_then(|v| Some(f64::from_le_bytes(v.try_into().ok()?)));
    let volume = volume.filter(|v| v.is_finite());
    let mut fields = Vec::new();
    let mut add = |k: &str, v: String, unit: &str| {
        if !v.is_empty() {
            fields.push((ORIGIN, k.to_string(), v, unit.to_string()));
        }
    };
    add("type", text(body, &[19, 3, 3]), "");
    add("position", text(body, &[19, 5]), "");
    add(
        "injection volume",
        volume.map_or_else(String::new, |v| v.to_string()),
        "µL",
    );
    for (field, value) in Message(body) {
        if let (40, Value::Bytes(m)) = (field, value) {
            let method = Message(m).any(|v| matches!(v, (1, Value::Int(1))));
            let what = if method {
                "instrument method"
            } else {
                "processing method"
            };
            add(what, text(m, &[2, 5]), "");
        }
    }
    let acquired = Some(text(body, &[19, 7, 1])).filter(|t| t.len() > 9);
    Injection {
        id: at(head, &[5]).unwrap_or_default().to_vec(),
        about: About {
            manufacturer: "Thermo Fisher Scientific",
            term: ("MS:1000483", "Thermo Fisher Scientific instrument model"),
            sample: Some(name.clone()).filter(|n| !n.is_empty()),
            acquired,
            fields,
            ..About::default()
        },
        name,
        ..Injection::default()
    }
}
