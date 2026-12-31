//! The LC/MS part of the `method/1` document of an Agilent `.D`: the sections that `AcqData/AcqMethod.xml` (`lcmethod.rs`) fills for a QqQ or a
//! Q-TOF run: `ms` (source, one experiment per time segment with its MRM transitions, dMRM windows, Q-TOF precursor lists), `lc` (flow, oven, gradient),
//! `autosampler`, `detectors` (DAD) and the modules of `Devices.xml`, and the fields of the method as `fields` items. Only what the method says: a cell that is not
//! a number stays a text in `fields`, an empty cell is absent.

use super::doc::param;
use super::lcmethod::{LcMethod, MsTable, Rc};
use super::lcmodules::{detectors, lc, sampler};
use super::srm_method::{plain_rows, rows_of};
use super::{meta, AgilentD};
use crate::method::{num, obj, text, V};

pub(super) const RC_ORIGIN: &str = "AcqData/AcqMethod.xml#RC";
pub(super) const MS_ORIGIN: &str = "AcqData/AcqMethod.xml#MS";
const SAMPLE_INFO: &str = "AcqData/sample_info.xml";

/// A whole text that is a number.
pub(super) fn whole(s: &str) -> Option<f64> {
    s.trim()
        .replace(',', ".")
        .parse::<f64>()
        .ok()
        .filter(|v| v.is_finite())
}

/// The number a text starts with (`4 nm`, `Flow: 0.5 mL/min` is not one).
pub(super) fn lead(s: &str) -> Option<f64> {
    whole(s.split_whitespace().next()?)
}

pub(super) fn unit_of(name: &str) -> (&str, &str) {
    match name.strip_suffix(')').and_then(|n| n.rsplit_once(" (")) {
        Some((label, unit)) => (label, unit),
        None => (name, ""),
    }
}

pub(super) fn rc_value(r: &Rc) -> Option<String> {
    let v = r.value.as_deref()?;
    Some(match r.unit.as_deref() {
        Some(u) => format!("{v} {u}"),
        None => v.to_string(),
    })
}

pub(super) fn rc_name(r: &Rc) -> String {
    match (&r.table, r.row) {
        (Some(t), Some(row)) => format!("{}/{t}[{row:04}]/{}", r.module, r.name),
        _ if !r.section.is_empty() && r.section != r.name => {
            format!("{}/{}/{}", r.module, r.section, r.name)
        }
        _ => format!("{}/{}", r.module, r.name),
    }
}

pub(super) fn seg_name(seg: u32) -> String {
    if seg == 0 {
        "global".to_string()
    } else {
        format!("segment{seg}")
    }
}

/// The columns of the transitions table that `transitions` carries: their cells are not repeated in `fields` (a dMRM method has thousands of rows).
const TRANSITION_COLUMNS: [&str; 14] = [
    "Prec Ion",
    "Prod Ion",
    "Dwell",
    "CE (V)",
    "Cpd Name",
    "Cpd Group",
    "ISTD?",
    "Frag (V)",
    "Cell Acc (V)",
    "Ret Time (min)",
    "Ret Window",
    "Polarity",
    "MS1 Res",
    "MS2 Res",
];

/// Every parameter and cell of the method as a metadata item, so that `fields` lists them (the row of a table in the name: `Timetable[0003]/Flow`); the cells of
/// the transitions are in `ms.periods[].experiments[].transitions` only.
pub(super) fn items(m: &LcMethod) -> Vec<meta::Item> {
    let mut out = Vec::new();
    for r in &m.rc {
        if let Some(value) = rc_value(r) {
            out.push(meta::Item {
                origin: RC_ORIGIN.into(),
                name: rc_name(r),
                value,
            });
        }
    }
    for p in &m.ms {
        if let Some(v) = &p.value {
            out.push(meta::Item {
                origin: MS_ORIGIN.into(),
                name: format!("{}/{}/{}", seg_name(p.seg), p.section, p.name),
                value: v.clone(),
            });
        }
    }
    for t in &m.tables {
        let mrm = t.column("Prec Ion").is_some() && t.column("Prod Ion").is_some();
        for (k, row) in t.rows.iter().enumerate() {
            for (c, cell) in row.iter().enumerate() {
                if mrm && TRANSITION_COLUMNS.contains(&t.columns[c].as_str()) {
                    continue;
                }
                if let Some(v) = cell {
                    out.push(meta::Item {
                        origin: MS_ORIGIN.into(),
                        name: format!("{}/{}[{k:04}]/{}", seg_name(t.seg), t.name, t.columns[c]),
                        value: v.clone(),
                    });
                }
            }
        }
    }
    out
}

/// The section that carries a field of the method (`mapped`).
pub(super) fn mapped(origin: &str, name: &str, value: &str) -> Option<&'static str> {
    let in_rc = |p: &str| name.starts_with(p);
    if origin == RC_ORIGIN {
        return if in_rc("Binary Pump/Timetable[") {
            Some("lc.gradient")
        } else if in_rc("Binary Pump/Solvent Composition[") {
            Some("lc.solvents")
        } else if name == "Binary Pump/Flow" {
            Some("lc.flow_mL_min")
        } else if in_rc("Binary Pump/") && name.ends_with("/Stoptime") {
            Some("lc.duration_min")
        } else if name == "Binary Pump/High Pressure Limit" {
            Some("lc.pressure_max")
        } else if in_rc("Column Comp.")
            && (name.ends_with("/Temperature") || name.ends_with("/Right temperature"))
        {
            Some("lc.oven_C")
        } else if in_rc("DAD/")
            && (name.contains("Signal table[")
                || name.contains("Spectrum Range WL")
                || name.ends_with("/Spectrum Step")
                || name.ends_with("/Peakwidth")
                || name.ends_with("/Slit")
                || name.ends_with("Lamp Required"))
        {
            Some("detectors")
        } else if (in_rc("HiP") || name.contains("Sampler") || name.contains("ALS"))
            && !name.contains('[')
            && whole(value).is_some()
        {
            Some("autosampler.parameters")
        } else {
            None
        };
    }
    if origin != MS_ORIGIN {
        return None;
    }
    if name.contains("/Scan Segments[") && (name.ends_with("/Prec Ion") || name.contains("/Prod")) {
        Some("ms.periods.experiments.transitions")
    } else if name.contains("/Scan Segments[") && name.ends_with("/Collision Energy") {
        Some("ms.periods.experiments.ce_eV")
    } else if name.contains("/Auto MS/MS Preferred/Exclude Table[") {
        Some("ms.periods.experiments.precursor_lists")
    } else if name.contains("/Reference Masses[")
        || (name.contains("Parameters[")
            && name
                .rsplit('/')
                .next()
                .is_some_and(|c| c.starts_with("Value"))
            && whole(value).is_some())
    {
        Some("ms.source.parameters")
    } else if name.matches('/').count() == 2 && whole(value).is_some() && !name.contains('[') {
        Some("ms.periods.experiments.parameters")
    } else {
        None
    }
}

pub(super) fn cell_num(t: &MsTable, row: usize, col: &str) -> Option<V> {
    num(t.cell(row, col).and_then(whole))
}

pub(super) fn cell_text(t: &MsTable, row: usize, col: &str) -> Option<V> {
    t.cell(row, col).and_then(text)
}

/// The transitions of a `Scan Segments` table of a QqQ method: precursor, product, and the settings of the row.
fn transitions(t: &MsTable) -> Vec<V> {
    if t.column("Prec Ion").is_none() || t.column("Prod Ion").is_none() {
        return vec![];
    }
    (0..t.rows.len())
        .filter_map(|k| {
            obj(vec![
                ("q1", cell_num(t, k, "Prec Ion")),
                ("q3", cell_num(t, k, "Prod Ion")),
                ("dwell_ms", cell_num(t, k, "Dwell")),
                ("ce_eV", cell_num(t, k, "CE (V)")),
                ("name", cell_text(t, k, "Cpd Name")),
                ("group", cell_text(t, k, "Cpd Group")),
                ("fragmentor_V", cell_num(t, k, "Frag (V)")),
                ("cell_acc_V", cell_num(t, k, "Cell Acc (V)")),
                ("rt_min", cell_num(t, k, "Ret Time (min)")),
                ("window_rt_min", cell_num(t, k, "Ret Window")),
                ("polarity", cell_text(t, k, "Polarity")),
                ("istd", cell_text(t, k, "ISTD?")),
                ("resolution_q1", cell_text(t, k, "MS1 Res")),
                ("resolution_q3", cell_text(t, k, "MS2 Res")),
            ])
        })
        .collect()
}

/// The inclusion/exclusion list of a Q-TOF method (`Auto MS/MS Preferred/Exclude Table`).
fn precursor_list(t: &MsTable) -> Vec<V> {
    (0..t.rows.len())
        .filter_map(|k| {
            obj(vec![
                ("mz", cell_num(t, k, "Mass")),
                ("charge", cell_num(t, k, "Charge")),
                ("type", cell_text(t, k, "Type")),
                ("rt_min", cell_num(t, k, "Retention Time (min)")),
                ("window_rt_min", cell_num(t, k, "Delta Ret. Time (min)")),
                ("delta_ppm", cell_num(t, k, "Delta Mass (ppm)")),
                ("isolation", cell_text(t, k, "Isolation Width")),
                ("ce_eV", cell_num(t, k, "Collision Energy")),
            ])
        })
        .collect()
}

/// The parameters of a segment that are numbers; the m/z range goes to `mz`.
fn segment_params(m: &LcMethod, seg: u32, first: bool) -> (Vec<V>, Option<(f64, f64)>) {
    let mut out = Vec::new();
    let (mut lo, mut hi) = (None, None);
    for p in
        m.ms.iter()
            .filter(|p| p.seg == seg || (first && p.seg == 0))
    {
        let Some(v) = p.value.as_deref().and_then(whole) else {
            continue;
        };
        match p.name.as_str() {
            "Min Range (m/z)" => lo = Some(v),
            "Max Range (m/z)" => hi = Some(v),
            n => {
                let (label, unit) = unit_of(n);
                out.extend(param(n, label, v, unit));
            }
        }
    }
    (out, lo.zip(hi))
}

fn source(m: &LcMethod) -> Option<V> {
    let mut params: Vec<V> = Vec::new();
    let mut seen: Vec<String> = Vec::new();
    for t in &m.tables {
        let is_ref = t.columns.first().is_some_and(|c| c == "Reference Masses");
        let is_par = (t.name.ends_with("Source Parameters") || t.name == "Instrument Parameters")
            && t.column("Parameter").is_some();
        if is_ref {
            for (k, row) in t.rows.iter().enumerate() {
                if let Some(v) = row.first().and_then(|c| c.as_deref()).and_then(whole) {
                    params.extend(param(
                        &format!("ref_mass_{}", k + 1),
                        "Reference mass",
                        v,
                        "m/z",
                    ));
                }
            }
        } else if is_par {
            for k in 0..t.rows.len() {
                let Some(name) = t.cell(k, "Parameter") else {
                    continue;
                };
                for col in t.columns.iter().filter(|c| c.starts_with("Value")) {
                    let id = match col.strip_prefix("Value") {
                        Some(s) if !s.trim().is_empty() => format!("{name} {}", s.trim()),
                        _ => name.to_string(),
                    };
                    if seen.contains(&id) {
                        continue;
                    }
                    if let Some(v) = t.cell(k, col).and_then(whole) {
                        let (label, unit) = unit_of(name);
                        params.extend(param(&id, label, v, unit));
                        seen.push(id);
                    }
                }
            }
        }
    }
    obj(vec![
        ("type", m.param("Ion Source").and_then(text)),
        ("parameters", Some(V::Arr(params))),
    ])
}

/// The `ms` section: the source and one experiment per time segment.
pub(super) fn ms(d: &AgilentD) -> Option<V> {
    let m = d.lcm.as_ref()?;
    let segments = m.segments();
    let mut experiments = Vec::new();
    for (n, &seg) in segments.iter().enumerate() {
        let list = m.table("Scan Segments", Some(seg));
        let trans = list.map(transitions).unwrap_or_default();
        let (params, range) = segment_params(m, seg, n == 0);
        let ce: Vec<V> = list
            .filter(|_| trans.is_empty())
            .map(|t| {
                (0..t.rows.len())
                    .filter_map(|k| cell_num(t, k, "Collision Energy"))
                    .collect()
            })
            .unwrap_or_default();
        let mode = m
            .modes
            .iter()
            .find(|(s, _)| *s == seg)
            .map(|(_, mode)| mode.as_str());
        let lists = m
            .table("Auto MS/MS Preferred/Exclude Table", Some(seg))
            .map(precursor_list)
            .unwrap_or_default();
        experiments.extend(obj(vec![
            ("index", Some(V::Num(seg as f64))),
            (
                "type",
                (!trans.is_empty())
                    .then(|| V::s("MRM"))
                    .or(mode.and_then(text)),
            ),
            ("mz", range.map(|(a, b)| V::Arr(vec![V::Num(a), V::Num(b)]))),
            ("ce_eV", Some(V::Arr(ce))),
            ("parameters", Some(V::Arr(params))),
            ("transitions", Some(V::Arr(trans))),
            ("precursor_lists", Some(V::Arr(lists))),
        ]));
    }
    obj(vec![
        ("source", source(m)),
        (
            "periods",
            obj(vec![("experiments", Some(V::Arr(experiments)))]).map(|p| V::Arr(vec![p])),
        ),
    ])
}

/// `lc`, `autosampler` and `detectors` of the method, in this order.
pub(super) fn sections(d: &AgilentD) -> Vec<(&'static str, Option<V>)> {
    let Some(m) = &d.lcm else { return vec![] };
    vec![
        ("lc", lc(m)),
        ("autosampler", sampler(m)),
        ("detectors", Some(V::Arr(detectors(m)))),
    ]
}

/// The other modules of `Devices.xml` besides the mass spectrometer (the first device): name, model, serial number, firmware.
pub(super) fn modules(d: &AgilentD) -> Option<V> {
    let list: Vec<V> = d
        .devices_all
        .iter()
        .skip(1)
        .filter_map(|v| {
            obj(vec![
                ("name", text(&v.name)),
                ("model", text(&v.model)),
                ("series", text(&v.serial)),
                ("firmware", text(&v.firmware)),
            ])
        })
        .collect();
    (!list.is_empty()).then_some(V::Arr(list))
}

/// The sections of an LC/MS run over the base ones: the sample from `sample_info.xml` when the folder has no sequence, the other modules in `instrument`, and
/// the method's own `ms` where the GC/MS one is empty.
pub(super) fn extend(
    d: &AgilentD,
    sample: Option<V>,
    instrument: Option<V>,
    acquisition: Option<V>,
) -> (Option<V>, Option<V>, Option<V>) {
    let instrument = match (instrument, modules(d)) {
        (Some(V::Obj(mut f)), Some(m)) => {
            f.push(("modules", m));
            Some(V::Obj(f))
        }
        (i, _) => i,
    };
    (
        sample.or_else(|| self::sample(d)),
        instrument,
        ms(d).or(acquisition),
    )
}

/// The sample from `sample_info.xml` when the folder has no `sequence.xml` (the case of a run started from the instrument).
pub(super) fn sample(d: &AgilentD) -> Option<V> {
    let f = |name: &str| d.field(SAMPLE_INFO, name).and_then(text);
    let name_of = |p: &str| p.rsplit(['\\', '/']).next().unwrap_or(p).to_string();
    obj(vec![
        ("name", f("Sample Name")),
        ("vial", f("Sample Position")),
        (
            "injection_uL",
            num(d.field(SAMPLE_INFO, "Inj Vol (µl)").and_then(whole)),
        ),
        (
            "method_file",
            d.field(SAMPLE_INFO, "Method")
                .and_then(|p| text(&name_of(p))),
        ),
        (
            "dilution",
            num(d.field(SAMPLE_INFO, "Dilution").and_then(whole)),
        ),
        ("type", f("Sample Type")),
    ])
}

impl AgilentD {
    /// The LC/MS files of the folder: the method report (its path and bytes: `AcqMethod.xml`, or the plain XML of a GC triple quadrupole; parsed into `lcm` and listed in `fields`), `Devices.xml` for every module, the other
    /// small files (`extras`: text and XML are flattened, binaries are kept as size and SHA-1) and the members read by size only, and the member that holds the
    /// points. A method report that cannot be read is kept as undecoded bytes.
    pub fn with_lc_files(
        mut self,
        method: Option<(&str, &[u8])>,
        devices: Option<&[u8]>,
        extras: &[(&str, &[u8])],
        sizes: &[(&str, u64)],
        data_file: &'static str,
    ) -> Self {
        use sha1::{Digest as _, Sha1};
        let hex =
            |b: &[u8]| -> String { Sha1::digest(b).iter().map(|x| format!("{x:02x}")).collect() };
        self.data_file = data_file;
        self.devices_all = devices.map(super::info::devices).unwrap_or_default();
        let mut listed: Vec<(&str, &[u8])> = extras.to_vec();
        if let Some((file, b)) = method {
            let text = super::method::decode(b);
            match LcMethod::parse(&text) {
                Some(m) => {
                    self.metadata.extend(items(&m));
                    self.transitions = rows_of(&m);
                    self.lcm = Some(m);
                }
                None => {
                    self.transitions = plain_rows(&text);
                    // an older plain-XML method: every element is in `fields`, the pump, the oven and the transitions in their sections
                    self.lcm = super::lcplain::parse(&text);
                    self.metadata.push(meta::Item {
                        origin: file.into(),
                        name: "undecoded bytes".into(),
                        value: b.len().to_string(),
                    });
                    listed.push((file, b));
                }
            }
            self.file_sha1.push((file.into(), hex(b)));
        }
        let found = super::module_traces::read(extras);
        listed.retain(|(n, b)| {
            !(n.ends_with(".xml") && !super::shallow(b) || found.files.iter().any(|f| f == n))
        });
        self.traces.extend(found.traces);
        self.notes.extend(found.notes);
        self.traces_damaged = found.damaged;
        self.metadata.extend(meta::collect(&listed));
        self.file_sha1
            .extend(extras.iter().map(|(n, b)| (n.to_string(), hex(b))));
        for (name, size) in sizes {
            self.metadata.push(meta::Item {
                origin: name.to_string(),
                name: "undecoded bytes".into(),
                value: size.to_string(),
            });
        }
        self
    }
}

#[cfg(test)]
#[path = "lcdoc_tests.rs"]
mod tests;
