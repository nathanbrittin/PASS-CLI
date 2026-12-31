//! What a series lacks, as stable codes (the pages put the words), and what the TP path needs: indices by role and the minutes of
//! `feature_pipeline/3` (`parent.minutes`: the time of a sample or a time zero, null otherwise; the infusion is never a control).

use super::Sample;
use crate::json::Out;

/// One finding: `code` (`timeMissing`, `noT0`, ...), `severity` (`error` blocks mzFinder, `warning`, `info`), the file (index) or the series.
#[derive(Debug, Clone, PartialEq)]
pub struct Warning {
    pub code: &'static str,
    pub severity: &'static str,
    pub file: Option<usize>,
    pub series: String,
    /// The free column a finding is about (`missingValue`, `typeMismatch`); empty otherwise.
    pub column: String,
    /// The experiment and the reactor a series finding is about; empty when the files do not name them.
    pub experiment: String,
    pub reactor: String,
}

/// The files a series check reads: one series of one experiment on one reactor. An empty key of a file is shared by every group.
#[derive(Clone, PartialEq)]
pub(super) struct Scope {
    pub series: String,
    pub experiment: String,
    pub reactor: String,
}

impl Scope {
    fn of(c: &Sample) -> Scope {
        Scope {
            series: c.series.clone(),
            experiment: c.experiment_id.clone(),
            reactor: c.reactor_id.clone(),
        }
    }

    fn is_empty(&self) -> bool {
        self.series.is_empty() && self.experiment.is_empty() && self.reactor.is_empty()
    }

    /// A file with an empty key is shared; an empty key of the group takes every file only when it is the one group.
    pub(super) fn takes(&self, c: &Sample, alone: bool) -> bool {
        let fits =
            |group: &str, own: &str| own.is_empty() || own == group || (group.is_empty() && alone);
        fits(&self.series, &c.series)
            && fits(&self.experiment, &c.experiment_id)
            && fits(&self.reactor, &c.reactor_id)
    }
}

fn push(
    out: &mut Vec<Warning>,
    code: &'static str,
    severity: &'static str,
    file: Option<usize>,
    series: &str,
) {
    out.push(Warning {
        code,
        severity,
        file,
        series: series.to_string(),
        column: String::new(),
        experiment: String::new(),
        reactor: String::new(),
    });
}

/// The checks of one file: a sample needs a confirmed time, a time zero has no other time.
fn file_checks(out: &mut Vec<Warning>, i: usize, c: &Sample) {
    match c.role() {
        "sample" if c.time_min.is_none() => push(out, "timeMissing", "error", Some(i), &c.series),
        "sample" if !c.time_confirmed => push(out, "timeUnconfirmed", "error", Some(i), &c.series),
        "t0" if c.kind == "t0" && c.time_min.is_some_and(|t| t != 0.0) => {
            push(out, "t0WithTime", "error", Some(i), &c.series)
        }
        "t0" if c.kind == "sample" && !c.time_confirmed => {
            push(out, "timeUnconfirmed", "error", Some(i), &c.series)
        }
        _ => {}
    }
}

/// A finding about one group of files.
fn scoped(out: &mut Vec<Warning>, code: &'static str, severity: &'static str, g: &Scope) {
    out.push(Warning {
        code,
        severity,
        file: None,
        series: g.series.clone(),
        column: String::new(),
        experiment: g.experiment.clone(),
        reactor: g.reactor.clone(),
    });
}

/// The checks of one group: its files and the ones that name no series, experiment or reactor (shared by all). `own[i]` is false for a
/// re-injection that stands behind a first injection: it is no time point and no replicate.
fn series_checks(out: &mut Vec<Warning>, cs: &[Sample], own: &[bool], g: &Scope, alone: bool) {
    let member = |c: &&Sample| g.takes(c, alone);
    let has = |role: &str| cs.iter().filter(member).any(|c| c.role() == role);
    let treated: Vec<&Sample> = cs
        .iter()
        .zip(own)
        .filter(|(c, o)| **o && member(c))
        .map(|(c, _)| c)
        .filter(|c| c.role() == "sample" && c.time_min.is_some_and(|t| t > 0.0))
        .collect();
    let mut times: Vec<f64> = treated.iter().filter_map(|c| c.time_min).collect();
    super::keep_first(&mut times);
    if times.len() == 1 {
        scoped(out, "onePoint", "warning", g);
    }
    // a wash only cleans the system: it is no reference to subtract
    let reference = cs
        .iter()
        .filter(member)
        .any(|c| c.role() == "blank" && c.blank_kind.as_deref() != Some("wash"));
    let wash = cs.iter().filter(member).any(|c| c.role() == "blank");
    let (t0, dark) = (has("t0"), has("dark"));
    if !t0 && !reference && !dark {
        scoped(out, "noControls", "error", g);
    } else {
        if !t0 {
            scoped(out, "noT0", "warning", g);
        }
        if !reference {
            scoped(
                out,
                if wash { "washBlankOnly" } else { "noBlank" },
                "warning",
                g,
            );
        }
        if !dark {
            scoped(out, "noDark", "info", g);
        }
    }
    let level = |s: &Sample| (s.time_min, s.conc, s.conc_unit().map(String::from));
    let same = |a: &Sample, b: &Sample| level(a) == level(b);
    if treated
        .iter()
        .enumerate()
        .any(|(i, a)| treated[..i].iter().any(|b| same(a, b)))
    {
        scoped(out, "replicates", "info", g);
    }
    super::validate_design::group_checks(out, cs, g, alone);
}

/// The groups of the treated files: each series, experiment and reactor named by a sample, once, in the order of the files. The group that
/// names nothing is left out when another exists.
fn groups(cs: &[Sample]) -> Vec<Scope> {
    let mut all: Vec<Scope> = Vec::new();
    for c in cs.iter().filter(|c| c.role() == "sample") {
        let g = Scope::of(c);
        if !all.contains(&g) {
            all.push(g);
        }
    }
    if all.len() > 1 {
        all.retain(|g| !g.is_empty());
    }
    all
}

/// The findings of a series of files, errors first per file, then per group, then for the whole set.
pub fn validate(cs: &[Sample]) -> Vec<Warning> {
    let mut out = Vec::new();
    for (i, c) in cs.iter().enumerate() {
        file_checks(&mut out, i, c);
        super::validate_design::file_checks(&mut out, i, c);
    }
    let groups = groups(cs);
    if groups.is_empty() {
        push(&mut out, "noTreated", "error", None, "");
        if !cs
            .iter()
            .any(|c| matches!(c.role(), "t0" | "blank" | "dark"))
        {
            push(&mut out, "noControls", "error", None, "");
        }
    }
    let flags: Vec<(bool, Option<&str>)> = cs
        .iter()
        .map(|c| {
            (
                c.reinjection,
                Some(c.sample_id.as_str()).filter(|s| !s.is_empty()),
            )
        })
        .collect();
    let own: Vec<bool> = super::injections(&flags)
        .iter()
        .map(|i| *i == super::Injection::Own)
        .collect();
    for g in &groups {
        series_checks(&mut out, cs, &own, g, groups.len() == 1);
    }
    if !cs.iter().any(|c| c.kind == "infusion") {
        push(&mut out, "noInfusion", "info", None, "");
    }
    out
}

/// `{"warnings":[{"code","severity","file","series"[,"column"][,"experiment"][,"reactor"]}],"blocking"}`: `blocking` when one finding is an error (mzFinder does not start).
pub fn validate_json(a: &[Warning]) -> String {
    let mut j = Out::default();
    j.raw("{\"warnings\":[");
    for (i, x) in a.iter().enumerate() {
        j.raw(if i > 0 { ",{\"code\":" } else { "{\"code\":" })
            .str(x.code);
        j.raw(",\"severity\":").str(x.severity).raw(",\"file\":");
        match x.file {
            Some(f) => j.int(f as i64),
            None => j.raw("null"),
        };
        j.raw(",\"series\":").str(&x.series);
        if !x.column.is_empty() {
            j.raw(",\"column\":").str(&x.column);
        }
        if !x.experiment.is_empty() {
            j.raw(",\"experiment\":").str(&x.experiment);
        }
        if !x.reactor.is_empty() {
            j.raw(",\"reactor\":").str(&x.reactor);
        }
        j.raw("}");
    }
    let blocks = a.iter().any(|x| x.severity == "error");
    j.raw("],\"blocking\":")
        .raw(if blocks { "true" } else { "false" })
        .raw("}");
    j.0
}

/// Indices (0-based, in the order of the files) by role, and the minutes of `feature_pipeline/3`.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PerTp {
    /// Samples with a time over zero.
    pub treated: Vec<usize>,
    pub t0: Vec<usize>,
    pub blank: Vec<usize>,
    pub dark: Vec<usize>,
    pub infusion: Vec<usize>,
    /// Standards and calibration.
    pub std: Vec<usize>,
    pub qc: Vec<usize>,
    /// Samples without a usable time (`validate` reports them).
    pub untimed: Vec<usize>,
    /// The time of a treated file or 0 for a time zero; None for every other file (controls, infusion, standards, QC, untimed).
    pub minutes: Vec<Option<f64>>,
}

pub fn per_tp(cs: &[Sample]) -> PerTp {
    let mut p = PerTp::default();
    for (i, c) in cs.iter().enumerate() {
        let mut minutes = None;
        let list = match c.role() {
            "sample" if c.time_min.is_some_and(|t| t > 0.0) => {
                minutes = c.time_min;
                &mut p.treated
            }
            "sample" => &mut p.untimed,
            "t0" => {
                minutes = Some(0.0);
                &mut p.t0
            }
            // a wash cleans the system: it is no reference and no sample, so it takes part like a standard
            "blank" if c.blank_kind.as_deref() == Some("wash") => &mut p.std,
            "blank" => &mut p.blank,
            "dark" => &mut p.dark,
            "infusion" => &mut p.infusion,
            "qc" | "pool" => &mut p.qc,
            _ => &mut p.std,
        };
        list.push(i);
        p.minutes.push(minutes);
    }
    p
}

/// The role no file has and `tp.link` needs (`TpRoles::check` of mzlab-feat): `treated`, `control` (a time zero, a blank or a dark control), or empty.
pub fn missing_role(list: &[Sample]) -> &'static str {
    let r = per_tp(list);
    if r.treated.is_empty() && r.untimed.is_empty() {
        "treated"
    } else if r.t0.is_empty() && r.blank.is_empty() && r.dark.is_empty() {
        "control"
    } else {
        ""
    }
}

fn ints(j: &mut Out, key: &str, v: &[usize]) {
    j.raw(",\"").raw(key).raw("\":[");
    for (i, x) in v.iter().enumerate() {
        j.raw(if i > 0 { "," } else { "" }).int(*x as i64);
    }
    j.raw("]");
}

/// `{"schema":"samples/1","treated":[...],...,"minutes":[...]}`.
pub fn per_tp_json(p: &PerTp) -> String {
    let mut j = Out::default();
    j.raw("{\"schema\":\"samples/1\"");
    for (k, v) in [
        ("treated", &p.treated),
        ("t0", &p.t0),
        ("blank", &p.blank),
        ("dark", &p.dark),
        ("infusion", &p.infusion),
        ("std", &p.std),
        ("qc", &p.qc),
        ("untimed", &p.untimed),
    ] {
        ints(&mut j, k, v);
    }
    j.raw(",\"minutes\":[");
    for (i, m) in p.minutes.iter().enumerate() {
        j.raw(if i > 0 { "," } else { "" }).opt(*m);
    }
    j.raw("]}");
    j.0
}
