//! The LC program of a LabSolutions `.lcd`: `GUMM_Information/ShimadzuLC.N/GUC.N.METHOD`, UTF-16 XML. One `<UP Name="PUMP">` or `"OVEN"` for each
//! unit with its settings, and one `<TP>` with the time program of the controller. A number is an `f32` written as eight hexadecimal digits.

use mzlab_core::method::{num, obj, text, V};
use mzlab_core::ole::Ole;

/// The event codes of the time program that are known; the others are told as they are.
const TOTAL_FLOW: u32 = 4;
const B_CONC: u32 = 5;
const STOP: u32 = 97;

#[derive(Default, Debug, PartialEq)]
pub(super) struct Program {
    /// Minutes, %B and total flow of each point, from the settings of the pump at 0 min.
    pub gradient: Vec<(f64, Option<f64>, Option<f64>)>,
    pub flow: Option<f64>,
    pub b0: Option<f64>,
    pub oven: Option<f64>,
    pub stop: Option<f64>,
    /// Time, code and value of the events with a code that is not known.
    pub others: Vec<(f64, u32, f64)>,
    /// The stream it was read from.
    pub at: String,
}

pub(super) fn read(ole: &Ole) -> Option<Program> {
    let path = ole.paths_list().find(|p| {
        p.starts_with("GUMM_Information/ShimadzuLC.")
            && p.rsplit('/')
                .next()
                .is_some_and(|n| n.starts_with("GUC.") && n.ends_with(".METHOD"))
    })?;
    let bytes = ole.read(path)?;
    let units: Vec<u16> = bytes
        .chunks_exact(2)
        .map(|c| u16::from_le_bytes([c[0], c[1]]))
        .collect();
    let mut p = parse(&String::from_utf16_lossy(&units))?;
    p.at = path.to_string();
    Some(p)
}

/// The text between `a` and `b`, and what follows it.
fn between<'a>(s: &'a str, a: &str, b: &str) -> Option<(&'a str, &'a str)> {
    let s = &s[s.find(a)? + a.len()..];
    let end = s.find(b)?;
    Some((&s[..end], &s[end + b.len()..]))
}

/// The elements `<name …>…</name>` of `s`, each from its attributes on.
fn elements<'a>(s: &'a str, name: &str) -> Vec<&'a str> {
    let (open, close) = (format!("<{name} "), format!("</{name}>"));
    let (mut out, mut rest) = (Vec::new(), s);
    while let Some((one, next)) = between(rest, &open, &close) {
        out.push(one);
        rest = next;
    }
    out
}

fn value<'a>(s: &'a str, id: &str) -> Option<&'a str> {
    let (_, rest) = s.split_once(&format!("ID=\"{id}\"><Val>"))?;
    rest.split('<').next()
}

/// An `f32` from its bytes in hexadecimal, as the shortest decimal (0.35, not 0.3499999940395355).
fn real(s: &str, id: &str) -> Option<f64> {
    let x = value(s, id).filter(|x| x.len() == 8)?;
    let v = f32::from_bits(u32::from_str_radix(x, 16).ok()?.swap_bytes());
    v.is_finite().then(|| v.to_string().parse().ok())?
}

pub(super) fn parse(xml: &str) -> Option<Program> {
    let units = elements(xml, "UP");
    let named = |n: &'static str| {
        let head = format!("Name=\"{n}\"");
        units.iter().filter(move |u| u.starts_with(&head))
    };
    let mut p = Program::default();
    // Mode 1 is the binary gradient, the only one seen on a pump in use; a second pump that is idle has mode 0.
    if let Some(pump) = named("PUMP").find(|u| value(u, "PUMPpumpMode") == Some("1")) {
        p.flow = real(pump, "BGE$tflow");
        p.b0 = real(pump, "BGE$bconc");
    }
    p.oven = named("OVEN")
        .find(|u| real(u, "OVEN$use") == Some(1.0))
        .and_then(|u| real(u, "OVEN$ovent"));
    let mut events: Vec<(f64, u32, Option<f64>)> = elements(xml, "TP")
        .iter()
        .find(|t| t[..t.find('>').unwrap_or(0)].contains("PgN=\"SCL$TIMEPROG\""))
        .map(|t| elements(t, "TPLD"))
        .unwrap_or_default()
        .iter()
        .filter_map(|e| {
            Some((
                real(e, "TMPGtime")?,
                value(e, "TMPGcode")?.parse().ok()?,
                real(e, "TMPGdata"),
            ))
        })
        .collect();
    mzlab_core::sortc::slice_by(&mut events, |a, b| a.0.total_cmp(&b.0));
    let (mut b, mut flow) = (p.b0, p.flow);
    if b.is_some() || flow.is_some() {
        p.gradient.push((0.0, b, flow));
    }
    for (t, code, v) in events {
        match code {
            TOTAL_FLOW if v.is_some() => flow = v,
            B_CONC if v.is_some() => b = v,
            STOP => {
                p.stop = Some(t);
                break;
            }
            _ => {
                p.others.push((t, code, v.unwrap_or(0.0)));
                continue;
            }
        }
        match p.gradient.last_mut() {
            Some(l) if l.0 == t => *l = (t, b, flow),
            _ => p.gradient.push((t, b, flow)),
        }
    }
    (!p.gradient.is_empty() || p.oven.is_some()).then_some(p)
}

/// The `lc` section of the `method/1` document.
pub(super) fn section(p: &Program) -> Option<V> {
    let rows = p.gradient.iter().filter_map(|&(t, b, flow)| {
        obj(vec![
            ("t_min", num(Some(t))),
            ("B_pct", num(b)),
            ("flow_mL_min", num(flow)),
        ])
    });
    let read = |has: bool, what: &str| {
        let at = text(&format!("shimadzu:{} / {what}", p.at));
        obj(vec![("kind", text("read")), ("at", at)]).filter(|_| has)
    };
    obj(vec![
        ("gradient", Some(V::Arr(rows.collect()))),
        ("flow_mL_min", num(p.flow)),
        ("B_start_pct", num(p.b0)),
        ("oven_C", num(p.oven)),
        ("duration_min", num(p.stop)),
        (
            "sources",
            obj(vec![
                (
                    "gradient",
                    read(!p.gradient.is_empty(), "PUMP and SCL$TIMEPROG"),
                ),
                ("flow", read(p.flow.is_some(), "PUMP BGE$tflow")),
                ("run_time", read(p.stop.is_some(), "SCL$TIMEPROG (Stop)")),
                ("oven", read(p.oven.is_some(), "OVEN$ovent")),
            ]),
        ),
    ])
}

#[cfg(test)]
#[path = "lc_program_tests.rs"]
mod tests;
