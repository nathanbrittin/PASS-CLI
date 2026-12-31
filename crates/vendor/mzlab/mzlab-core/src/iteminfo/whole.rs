//! What an item says about the whole file, the same for each part of a mixed one: worked out once for all of them, since a run can hold a million scans.

use super::parts::KINDS;
use super::{mass_profile, median, write_profile, Facts, Profile};
use crate::idxread::{Scan, LOCK};
use crate::infusion::Infusione;
use crate::json::{round, Out, Value};

pub(crate) struct Whole {
    /// The number of MS1 scans, and of all the others.
    pub surveys: usize,
    pub more: usize,
    pub msn: Option<Infusione>,
    /// The mass profile and the median resolving power of the MS1 scans and of the product ions.
    pub(super) p1: Profile,
    pub(super) p2: Profile,
    pub res1: Option<f64>,
    pub res2: Option<f64>,
    /// `acquisition::of_file`.
    pub why: Option<(&'static str, &'static str)>,
    pub dda: bool,
    pub modes: Vec<&'static str>,
    pub sim_only: bool,
    pub max_level: i64,
    /// Ion mobility: a scan attribute in the scan table (its unit, range and number of scans), or mobility arrays in the first spectrum (the unit only).
    pub ims_unit: Option<&'static str>,
    pub mobility: (f64, f64),
    pub mobs: usize,
    /// Electron ionisation: the header or a scan filter says it (`ei.rs`).
    pub ei: bool,
    /// `profile` or `centroid`, of the first MS1 scans and of the first product ions.
    pub mode1: Option<&'static str>,
    pub mode2: Option<&'static str>,
}

fn is_sim(s: &Scan) -> bool {
    s.filter
        .split_whitespace()
        .any(|w| w.eq_ignore_ascii_case("sim"))
}

fn resolution(v: &[&Scan]) -> Option<f64> {
    let mut r: Vec<f64> = v
        .iter()
        .filter_map(|s| s.res)
        .filter(|r| *r != 0.0)
        .collect();
    median(&mut r)
}

fn spectrum_mode(v: &[&Scan]) -> Option<&'static str> {
    if v.iter().take(50).any(|s| s.profile) {
        Some("profile")
    } else if !v.is_empty() {
        Some("centroid")
    } else {
        None
    }
}

/// What the file is, from its scans: MS1, SIM, DDA / DIA / AIF / PRM, MSn. `why` = the rule `acquisition::of_file` found for the same scans.
fn acq(sc1: &[&Scan], sc2: &[&Scan], why: Option<&'static str>) -> Vec<&'static str> {
    let mut out = vec![];
    if !sc1.is_empty() {
        out.push("MS1");
    }
    if sc1.iter().any(|s| is_sim(s)) {
        out.push("SIM");
    }
    if sc2.is_empty() {
        return out;
    }
    // the scan types (precursor ion, neutral loss/gain, EPI) outrank the generic MS2; the ordinary scans left over are classified as before
    for (code, _) in KINDS {
        if sc2.iter().any(|s| s.kind_name() == Some(code)) {
            out.push(code);
        }
    }
    // a rule of the file was found on these same ordinary MS2 scans
    if let Some(mode) = why.filter(|w| *w != LOCK) {
        out.push(mode);
        return out;
    }
    let plain: Vec<&Scan> = sc2
        .iter()
        .copied()
        .filter(|s| crate::acquisition::is_plain(s))
        .collect();
    let Some(level) = plain.iter().map(|s| s.level).max() else {
        return out;
    };
    if level >= 3 {
        out.push("MSn");
        return out;
    }
    out.push(
        match crate::acquisition::classify(!sc1.is_empty(), &plain) {
            Some((mode, _)) => mode,
            None => "AIF",
        },
    );
    out
}

impl Whole {
    /// `name` = the name of the file (a part's `name#tag` says the same).
    pub fn of(scans: &[Scan], facts: &Facts, name: &str) -> Whole {
        let one: Vec<&Scan> = scans.iter().filter(|s| s.level == 1).collect();
        let two: Vec<&Scan> = scans.iter().filter(|s| s.level > 1).collect();
        let (why, dda) = crate::acquisition::of_file(&one, &two);
        let (mut unit, mut mobility, mut mobs) = (None, (f64::INFINITY, f64::NEG_INFINITY), 0);
        for (v, u) in scans.iter().filter_map(Scan::mobility) {
            unit = unit.or(Some(u));
            mobility = (mobility.0.min(v), mobility.1.max(v));
            mobs += 1;
        }
        let ims_unit = unit.or(facts.ims);
        let mut modes = acq(&one, &two, why.map(|w| w.0));
        if ims_unit.is_some() {
            modes.push("IMS");
        }
        Whole {
            surveys: one.len(),
            more: scans.len() - one.len(),
            msn: crate::infusion::infusione(scans, facts.lc, name),
            p1: mass_profile(&one),
            p2: mass_profile(&two),
            res1: resolution(&one),
            res2: resolution(&two),
            why,
            dda,
            modes,
            sim_only: !one.is_empty() && one.iter().all(|s| is_sim(s)),
            max_level: scans.iter().map(|s| i64::from(s.level)).max().unwrap_or(1),
            ims_unit,
            mobility,
            mobs,
            ei: facts.ei || scans.iter().any(|s| crate::ei::in_filter(&s.filter)),
            mode1: spectrum_mode(&one),
            mode2: spectrum_mode(&two),
        }
    }

    /// The file is one item of kind `infusion`, also when it has more than one part.
    pub fn infusion(&self) -> bool {
        self.msn.as_ref().is_some_and(|m| m.reason != "constant_rt")
    }

    /// The `kind` of the file as one item.
    pub fn kind(&self, facts: &Facts) -> &'static str {
        match () {
            () if self.infusion() => "infusion",
            () if self.more > 0 => "ms2",
            () if self.surveys > 0 => "full",
            () if facts.srm > 0 => "mrm",
            () if facts.pda => "pda",
            () if !facts.analog.is_empty() => "analog",
            () => "empty",
        }
    }

    /// The members of the item JSON that speak of the whole file. `kind` = the one of the item, `scan_type` = the one of its part.
    pub(super) fn json(
        &self,
        o: &mut Out,
        facts: &Facts,
        run: &Value,
        kind: &str,
        scan_type: Option<&str>,
    ) {
        o.raw(",\"prof1\":");
        write_profile(o, &self.p1);
        o.raw(",\"prof2\":");
        write_profile(o, &self.p2);
        o.raw(",\"instrument\":")
            .str(&facts.instrument)
            .raw(",\"res1\":")
            .opt(self.res1)
            .raw(",\"res2\":")
            .opt(self.res2);
        o.raw(",\"nce\":")
            .raw(if run.get("nce").and_then(|v| v.bool()).unwrap_or(false) {
                "true"
            } else {
                "false"
            });
        o.raw(",\"dda\":")
            .raw(if self.dda { "true" } else { "false" })
            .raw(",\"infusion\":")
            .raw(if self.msn.is_some() { "true" } else { "false" });
        crate::infusion::json(o, self.msn.as_ref());
        o.raw(",\"max_level\":")
            .int(self.max_level)
            .raw(",\"acq\":[");
        for (i, a) in self.modes.iter().enumerate() {
            o.raw(if i > 0 { "," } else { "" }).str(a);
        }
        o.raw("]");
        // one word for the acquisition mode, the same for every maker (the group of the side list)
        o.raw(",\"mode\":").str(match scan_type {
            Some(crate::idxread::LOCK) => "scan",
            _ => crate::acquisition::mode(kind, self.dda, &self.modes, self.sim_only, self.p2.hr),
        });
        let fixes = crate::functions::corrections(run);
        let by_user = fixes
            .iter()
            .any(|c| c.read == crate::functions::Reading::Lock);
        crate::acquisition::why_json(
            o,
            self.why.map(|(m, r)| {
                (
                    m,
                    if by_user && m == crate::idxread::LOCK {
                        "set_by_user"
                    } else {
                        r
                    },
                )
            }),
        );
        if !fixes.is_empty() {
            o.raw(",\"functions\":")
                .str(&crate::functions::text(&fixes));
        }
        if let Some(state) = crate::lock_mass::of_run(run) {
            o.raw(",\"lock_mass\":").str(state);
        }
        self.write_mobility(o);
        // only for electron ionisation, so every other file keeps its bytes: Flow reads the polarity from it when no scan declares one
        if self.ei {
            o.raw(",\"ei\":true");
        }
        o.raw(",\"mode1\":");
        match self.mode1 {
            Some(m) => o.str(m),
            None => o.raw("null"),
        };
        o.raw(",\"mode2\":");
        match self.mode2 {
            Some(m) => o.str(m),
            None => o.raw("null"),
        };
    }

    fn write_mobility(&self, o: &mut Out) {
        if let Some(u) = self.ims_unit {
            o.raw(",\"ims\":{\"unit\":").str(u);
            if self.mobs > 0 {
                let (lo, hi) = self.mobility;
                o.raw(",\"min\":")
                    .num(round(lo, 6))
                    .raw(",\"max\":")
                    .num(round(hi, 6))
                    .raw(",\"n\":")
                    .int(self.mobs as i64);
            }
            o.raw("}");
        }
    }

    /// The survey or the product ions are read as high resolution.
    pub fn hr(&self) -> bool {
        self.p1.hr || self.p2.hr
    }
}
