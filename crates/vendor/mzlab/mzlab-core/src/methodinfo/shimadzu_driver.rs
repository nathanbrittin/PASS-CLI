//! LC method of the Shimadzu and ExionLC pumps that Analyst drives itself (`DeviceMethod1/ShimadzuVendorMethod`): the plain
//! text of the older driver (`Text`) or the XML of the newer one (`LCMimic2Method`). Both are UTF-16; there is no `VendorAppMethod` then.

use super::lc::{num, pump_program};
use super::{round, GPoint, Lc, Pda, Src};
use crate::ole::Ole;
use crate::xmltree::{self, El};

fn utf16(b: &[u8]) -> String {
    let units: Vec<u16> = b
        .chunks_exact(2)
        .map(|c| u16::from_le_bytes([c[0], c[1]]))
        .collect();
    String::from_utf16_lossy(&units)
        .trim_matches(['\0', '\u{feff}'])
        .to_string()
}

pub(super) fn read(ole: &Ole, base: &str) -> Option<Lc> {
    let part = |name: &str| {
        ole.read(&format!("{base}DeviceMethod1/ShimadzuVendorMethod/{name}"))
            .map(|b| utf16(&b))
    };
    part("LCMimic2Method")
        .and_then(|t| from_xml(&t))
        .or_else(|| part("Text").and_then(|t| from_text(&t)))
}

/// The first number of a value with its unit (`0.3000 mL/min`, `35 deg. C`).
fn first(x: &str) -> Option<f64> {
    num(x.split_whitespace().next()?)
}

/// The older driver: titles underlined with `=`, `Name: value` lines, and the Time Program as columns.
pub(super) fn from_text(text: &str) -> Option<Lc> {
    let lines: Vec<&str> = text.lines().map(str::trim).collect();
    let (mut title, mut values, mut events) = ("", Vec::new(), Vec::new());
    for (i, line) in lines.iter().enumerate() {
        if lines
            .get(i + 1)
            .is_some_and(|n| n.len() > 2 && n.bytes().all(|b| b == b'='))
        {
            title = line;
        } else if title == "Time Program" {
            // Time, module, event and parameter; the names hold single spaces, the columns are at least two apart.
            let cells: Vec<&str> = line
                .split("  ")
                .map(str::trim)
                .filter(|c| !c.is_empty())
                .collect();
            if let (Some(t), Some(name)) = (cells.first().and_then(|c| num(c)), cells.get(2)) {
                events.push((t, name.to_string(), cells.get(3).and_then(|c| first(c))));
            }
        } else if let Some((name, value)) = line.split_once(':') {
            values.push((title, name.trim(), value.trim()));
        }
    }
    let value = |title: &str, name: &str| {
        let v = values.iter().find(|v| v.0 == title && v.1 == name)?;
        Some(v.2)
    };
    let pump = |name: &str| value("Pumps", name).and_then(first);
    let (mut flow, mut b0) = (pump("Total Flow"), pump("Pump B Conc"));
    // In the isocratic mode each pump has its own constant flow, and the share of B follows from the two.
    let two = pump("Pump A Flow").zip(pump("Pump B Flow"));
    let shares = two.filter(|(a, b)| flow.is_none() && a + b > 0.0);
    if let Some((a, b)) = shares {
        flow = Some(round(a + b, 4));
        b0 = Some(round(100.0 * b / (a + b), 2));
    }
    crate::sortc::any_by(&mut events, |a, b| a.0.total_cmp(&b.0));
    let (gradient, run_time) = pump_program(events, flow, b0);
    let oven = value("Oven", "Temperature")
        .filter(|_| value("Oven", "Temperature Control") != Some("Disabled"))
        .and_then(first);
    if gradient.is_empty() && flow.is_none() {
        return None;
    }
    let (grad_src, flow_src) = if shares.is_some() {
        (
            Src::inferred("share of Pump B Flow in the sum of Pump A Flow and Pump B Flow"),
            Src::inferred("sum of Pump A Flow and Pump B Flow"),
        )
    } else {
        (
            Src::read("ShimadzuVendorMethod/Text/Time Program (events Pump B Conc. and Total Flow) with Pumps/Pump B Conc and Total Flow as the point at 0 min"),
            Src::read("ShimadzuVendorMethod/Text/Pumps/Total Flow"),
        )
    };
    Some(found(
        gradient,
        (flow, b0, run_time, oven),
        [
            grad_src,
            flow_src,
            Src::read("ShimadzuVendorMethod/Text/Time Program (the Stop event)"),
            Src::read("ShimadzuVendorMethod/Text/Oven/Temperature"),
        ],
    ))
}

/// The newer driver: one `ModuleMethod` for each module, whose own method is XML inside a text.
pub(super) fn from_xml(text: &str) -> Option<Lc> {
    let root = xmltree::parse(text)?;
    let methods: Vec<El> = root
        .findall("ModuleMethod")
        .filter_map(|m| xmltree::parse(m.findtext("UCMethodXml")?))
        .collect();
    let method = |name: &str| methods.iter().find(|m| m.name == name);
    let pump = method("PumpMethod")?;
    let at = |e: &El, name: &str| e.findtext(name).and_then(num);
    let (flow, b0) = (at(pump, "Flow"), at(pump, "PercentB"));
    let mut gradient = Vec::new();
    let rows: Vec<&El> = pump
        .find("FlowProgram")
        .map(|p| p.findall("FlowProgramData").collect())
        .unwrap_or_default();
    let point = |t: f64, e: &El| GPoint {
        t,
        b: at(e, "PercentB"),
        flow: at(e, "Flow"),
    };
    if b0.is_some() && rows.first().and_then(|r| at(r, "Time")) != Some(0.0) {
        gradient.push(point(0.0, pump));
    }
    gradient.extend(
        rows.iter()
            .filter_map(|r| at(r, "Time").map(|t| point(t, r))),
    );
    if gradient.is_empty() && flow.is_none() {
        return None;
    }
    let oven = method("OvenMethod")
        .filter(|o| o.findtext("UseTemperatureControl") != Some("false"))
        .and_then(|o| at(o, "Temperature"));
    Some(found(
        gradient,
        (flow, b0, at(pump, "StopTime"), oven),
        [
            Src::read("ShimadzuVendorMethod/LCMimic2Method/PumpMethod/FlowProgram (Time, Flow and PercentB of each row) with the pump's own PercentB and Flow as the point at 0 min"),
            Src::read("ShimadzuVendorMethod/LCMimic2Method/PumpMethod/Flow"),
            Src::read("ShimadzuVendorMethod/LCMimic2Method/PumpMethod/StopTime"),
            Src::read("ShimadzuVendorMethod/LCMimic2Method/OvenMethod/Temperature"),
        ],
    ))
}

type Settings = (Option<f64>, Option<f64>, Option<f64>, Option<f64>);

/// `settings` = flow, %B at the start, run time and oven; `src` = the source of the gradient, flow, run time and oven.
fn found(gradient: Vec<GPoint>, settings: Settings, src: [Src; 4]) -> Lc {
    let (flow, b0, run_time, oven) = settings;
    let has = [
        ("gradient", !gradient.is_empty()),
        ("flow", flow.is_some()),
        ("run_time", run_time.is_some()),
        ("oven", oven.is_some()),
    ];
    Lc {
        gradient,
        flow,
        b0,
        run_time,
        pda: Pda::default(),
        channels: Vec::new(),
        oven,
        src: has
            .into_iter()
            .zip(src)
            .filter(|((_, there), _)| *there)
            .map(|((name, _), s)| (name, s))
            .collect(),
    }
}

#[cfg(test)]
#[path = "shimadzu_driver_tests.rs"]
mod tests;
