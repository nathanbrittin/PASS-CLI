//! The opt-in ion scale of `peak table --ions` (`manint::table_text_ions`): after the cps columns, per row the area, height and noise in ions, the
//! Poisson S/N and the factor with its source. The factor is per trace (`ionscale::factor`): the seconds the trace supplies itself (`trace xic --ions`
//! writes them), else the scan type of the sample with the method values (a `--set` value or the dwell the caller read from the file) and, where the
//! method gives no time, the ion quantum of the trace. It lives apart from `manint` so the cps table (the `rotte` module) never links it.

use super::*;
use crate::ionfill::Exposure;
use crate::ionscale::{Facts, ScanKind, Source};
use crate::ionstat::{measure, FloorAsk, FloorParams, OneIon};
use crate::ionstat_ions::{measure_ions, IonsAsk};
use crate::json::{round, Out};
use crate::quant_ions::cycle_s;

/// The header cells added with `--ions`, after every other column.
pub const IONS_HEAD: &str =
    ",area_ions,height_ions,noise_ions,sn_ions,ions_per_cps,ion_source,ion_scan_type";

/// What the caller says about one trace of a sample.
#[derive(Clone, Copy)]
enum Given {
    /// Seconds one point accumulates ions, from the trace itself (`trace xic --ions` evidence).
    Seconds(f64),
    /// The dwell (ms) of this transition, used where the sample has no `dwell_ms` of its own.
    Dwell(f64),
}

struct SampleIons {
    kind: Option<ScanKind>,
    from: String,
    facts: Facts,
    traces: Vec<Option<Given>>,
    /// The scans behind the traces were filled for different times: what each has of the factor, for the sample and for a trace with its own.
    exposure: Option<Exposure>,
    own: Vec<Option<Exposure>>,
    /// No scan behind the traces can be counted (`ionscale::UNCOUNTED`).
    uncounted: bool,
}

/// The ion-scale request of a table: one entry per sample, in the order of the files.
pub(super) struct Ions(Vec<SampleIons>);

fn pos(v: &Value, k: &str) -> Option<f64> {
    v.get(k)
        .and_then(Value::f64)
        .filter(|x| x.is_finite() && *x > 0.0)
}

/// `"exposure": {"rt": [min], "weight": [..]}` of a sample or of a trace.
fn exposure(v: &Value) -> Option<Exposure> {
    let e = v.get("exposure")?;
    let list = |k: &str| e.get(k).map_or(&[][..], Value::arr).iter();
    let (rt, weight) = list("rt")
        .zip(list("weight"))
        .filter_map(|(t, w)| t.f64().zip(w.f64()))
        .unzip();
    Some(Exposure { rt, weight })
}

impl Ions {
    /// `{"samples":[{"scan_type"?, "scan_from"?, "fill_ms"?, "dwell_ms"?, "scan_s"?, "step_da"?, "mass_lo"?, "mass_hi"?,
    /// "traces"?: [{"ions_per_cps", "exposure"?} | {"dwell_ms"} | null, ...], "exposure"?: {"rt", "weight"}, "uncounted"?: true}]}`; an unknown scan type is an error, never ignored.
    pub(super) fn parse(text: &str) -> Result<Ions> {
        let doc = parse(text.as_bytes())?;
        let mut out = Vec::new();
        for s in doc.get("samples").map_or(&[][..], Value::arr) {
            let kind = match s.get("scan_type").and_then(Value::str) {
                None => None,
                Some(k) => Some(
                    ScanKind::parse(k)
                        .ok_or_else(|| Error::new("err.manint.ions").with("scan_type", k))?,
                ),
            };
            let list = s.get("traces").map_or(&[][..], Value::arr);
            let traces = list
                .iter()
                .map(|t| {
                    pos(t, "ions_per_cps")
                        .map(Given::Seconds)
                        .or_else(|| pos(t, "dwell_ms").map(Given::Dwell))
                })
                .collect();
            out.push(SampleIons {
                kind,
                from: s
                    .get("scan_from")
                    .and_then(Value::str)
                    .unwrap_or("")
                    .to_string(),
                facts: Facts {
                    fill_ms: pos(s, "fill_ms"),
                    dwell_ms: pos(s, "dwell_ms"),
                    scan_s: pos(s, "scan_s"),
                    step_da: pos(s, "step_da"),
                    mass_lo: pos(s, "mass_lo"),
                    mass_hi: pos(s, "mass_hi"),
                },
                traces,
                exposure: exposure(s),
                own: list.iter().map(exposure).collect(),
                uncounted: matches!(s.get("uncounted"), Some(Value::Bool(true))),
            });
        }
        Ok(Ions(out))
    }
}

/// The factor of one row's trace and the noise at it.
struct At {
    kind: ScanKind,
    /// The factor of the trace, of its peak and of the scan of the apex: one number unless the fill time changes from scan to scan.
    factor: Option<f64>,
    over: Option<f64>,
    seconds: Option<f64>,
    source: &'static str,
    noise_cps: Option<f64>,
    sn: Option<f64>,
}

impl Ions {
    fn at(&self, t: &Trace, r: &Row) -> At {
        let none = At {
            kind: ScanKind::Other,
            factor: None,
            over: None,
            seconds: None,
            source: "",
            noise_cps: None,
            sn: None,
        };
        let Some(s) = self.0.get(r.file) else {
            return none;
        };
        let ask = FloorAsk {
            from: None,
            to: None,
            peak: Some((r.a, r.b)),
        };
        let given = s.traces.get(r.tr).copied().flatten();
        let kind = s.kind.unwrap_or(ScanKind::Other);
        if s.uncounted {
            return At { kind, ..none };
        }
        if let Some(Given::Seconds(sec)) = given {
            let own = s.own.get(r.tr).and_then(Option::as_ref);
            let (over, apex) = own
                .or(s.exposure.as_ref())
                .map_or((1.0, 1.0), |e| e.of_peak(&t.t, &t.y, (r.a, r.b)));
            let p = FloorParams {
                one_ion: OneIon::Cps(1.0 / (sec * apex)),
                ..FloorParams::default()
            };
            let m = measure(&t.t, &t.y, ask, p).ok();
            return At {
                kind,
                factor: Some(sec),
                over: Some(sec * over),
                seconds: Some(sec * apex),
                source: "trace",
                noise_cps: m.as_ref().map(|m| m.floor.noise),
                sn: m.and_then(|m| m.peak).and_then(|p| p.sn),
            };
        }
        let mut facts = s.facts;
        if let (Some(Given::Dwell(d)), None) = (given, facts.dwell_ms) {
            facts.dwell_ms = Some(d);
        }
        let ask_ions = IonsAsk {
            kind: Some(kind),
            facts,
        };
        match measure_ions(&t.t, &t.y, ask, FloorParams::default(), Some(ask_ions)) {
            Ok((_, Some(o))) => {
                let m = o.at_factor.as_ref();
                let seconds = o.factor.as_ref().map(|f| f.seconds);
                At {
                    kind,
                    factor: seconds,
                    over: seconds,
                    seconds,
                    source: match o.factor.as_ref().map(|f| f.source) {
                        Some(Source::Method) => "method",
                        Some(Source::Data) => "data",
                        None => "",
                    },
                    noise_cps: m.map(|m| m.floor.noise),
                    sn: m.and_then(|m| m.peak.as_ref()).and_then(|p| p.sn),
                }
            }
            _ => none,
        }
    }
}

impl csv::Extra for Ions {
    fn head(&self) -> String {
        IONS_HEAD.to_string()
    }
    fn width(&self) -> usize {
        7
    }
    /// Area and height in ions summed where every row has the same factor (and so the same scale); noise and S/N do not add and stay empty, and so does
    /// the factor when the apexes are in scans filled for different times.
    /// Rows with different or missing factors leave the cells empty except `ion_source` = `mixed` (the CLI logs it).
    fn sum_cells(&self, rows: &[(&Trace, &Row)]) -> String {
        let mut height = 0.0;
        let mut apex: Vec<f64> = Vec::new();
        let at: Vec<(Option<f64>, &str, &str, Option<f64>)> = rows
            .iter()
            .map(|(t, r)| {
                let a = self.at(t, r);
                let area = a
                    .over
                    .zip(cycle_s(&t.t, r.a, r.b))
                    .map(|(s, dt)| r.area / dt * s);
                if let Some(s) = a.seconds {
                    height += r.height * s;
                    apex.push(s);
                }
                (a.factor, a.source, a.kind.name(), area)
            })
            .collect();
        let same = at.first().and_then(|f| f.0).is_some_and(|s0| {
            at.iter()
                .all(|x| x.0.is_some_and(|s| (s - s0).abs() <= 1e-9 * s0))
                && at.iter().all(|x| x.1 == at[0].1 && x.2 == at[0].2)
        });
        if !same {
            return ",,,,,mixed,".to_string();
        }
        let area: Option<f64> = at.iter().map(|x| x.3).sum();
        let one =
            (apex.first().copied()).filter(|s0| apex.iter().all(|s| (s - s0).abs() <= 1e-9 * s0));
        let cell = |v: Option<f64>| {
            v.filter(|x| x.is_finite())
                .map_or(String::new(), |x| sci(x, 5))
        };
        format!(
            ",{},{},,,{},{},{}",
            cell(area),
            cell(Some(height)),
            one.map_or(String::new(), |s| format!("{}", round(s, 9))),
            at[0].1,
            at[0].2
        )
    }
    fn cells(&self, t: &Trace, r: &Row) -> String {
        let a = self.at(t, r);
        let cell = |v: Option<f64>| {
            v.filter(|x| x.is_finite())
                .map_or(String::new(), |x| sci(x, 5))
        };
        let s = a.seconds;
        // ions in the peak = the sum of the points x the seconds each accumulates; the area is that sum x the cycle
        let area = (a.over)
            .zip(cycle_s(&t.t, r.a, r.b))
            .map(|(s, dt)| r.area / dt * s);
        format!(
            ",{},{},{},{},{},{},{}",
            cell(area),
            cell(s.map(|s| r.height * s)),
            cell(s.zip(a.noise_cps).map(|(s, n)| n * s)),
            a.sn.filter(|v| v.is_finite())
                .map_or(String::new(), |v| format!("{v:.1}")),
            s.map_or(String::new(), |s| format!("{}", round(s, 9))),
            a.source,
            a.kind.name()
        )
    }
}

/// What the call did per sample, as JSON `[{"sample", "scan_type", "scan_type_from", "facts", "trace_factors"}]`: the scan type and where it came
/// from, the method values the sample was given and how many of its traces brought their own factor. The factor of each row is in its columns.
pub fn choices_text(files: &str, ions: &str) -> Result<String> {
    let (samples, _) = samples_and_keys(files)?;
    let ions = Ions::parse(ions)?;
    let mut o = Out::default();
    o.raw("[");
    for (i, (name, _, _, _, _)) in samples.iter().enumerate() {
        let s = ions.0.get(i);
        o.raw(if i > 0 {
            ",{\"sample\":"
        } else {
            "{\"sample\":"
        })
        .str(name);
        let kind = s.and_then(|s| s.kind).unwrap_or(ScanKind::Other);
        o.raw(",\"scan_type\":").str(kind.name());
        o.raw(",\"scan_type_from\":").str(match s {
            Some(s) if !s.from.is_empty() => &s.from,
            _ => "not named: the traces carry no scans",
        });
        let f = s.map(|s| s.facts).unwrap_or_default();
        o.raw(",\"facts\":{");
        let mut first = true;
        for (k, v) in [
            ("fill_ms", f.fill_ms),
            ("dwell_ms", f.dwell_ms),
            ("scan_s", f.scan_s),
            ("step_da", f.step_da),
            ("mass_lo", f.mass_lo),
            ("mass_hi", f.mass_hi),
        ] {
            if let Some(v) = v {
                o.raw(if first { "\"" } else { ",\"" })
                    .raw(k)
                    .raw("\":")
                    .num(v);
                first = false;
            }
        }
        let own = s.map_or(0, |s| {
            s.traces
                .iter()
                .filter(|g| matches!(g, Some(Given::Seconds(_))))
                .count()
        });
        o.raw("},\"trace_factors\":").int(own as i64);
        o.raw(",\"needs\":").str(kind.needs());
        if s.is_some_and(|s| s.uncounted) {
            o.raw(",\"no_ions\":").str(crate::ionscale::UNCOUNTED);
        }
        o.raw("}");
    }
    o.raw("]");
    Ok(o.0)
}
