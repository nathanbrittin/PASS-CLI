//! `flow auto`: the plan of the Flow button, compiled from the selected files. The files are split into groups that may be processed together (same LC method,
//! polarity, resolution and acquisition), each group gets the preset of `data/flow-presets-1.json` that fits it, its roles come from the user or from the file names, and the
//! result is one `mzflow/2` plan per group, checked against the step descriptors, with every value written and where it came from.
//! Pure: the caller reads the files (`Facts`), the engine, the site and the CLI all call `compile` and get the same bytes.

use std::collections::BTreeMap;

use super::auto_roles::roles;
use super::{apply_sets, auto_plan, auto_tp, Plan};
use crate::error::{Error, Result};
use crate::json::{self, Value};
use crate::step::Step;

/// The presets file (`flow-presets/1`).
pub const PRESETS: &str = include_str!("../../data/flow-presets-1.json");

/// What is known about one file before the plan is made (the caller reads it from the file).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Facts {
    pub name: String,
    pub sha256: String,
    pub bytes: Option<u64>,
    /// `raw` (a vendor file) or `mzml`.
    pub kind: String,
    /// `full`, `dda`, `dia`, `mrm`, `sim`, `epi`, `ms2-targeted`; anything else is not planned (`msn`, `uv`, `empty`, ...).
    pub acquisition: String,
    /// `hr`, `lr` or empty when the file does not say.
    pub resolution: String,
    /// The polarities the file is planned in (1, -1): a few stray scans of the other one do not count.
    pub polarity: Vec<i8>,
    /// The file holds scans of both polarities, strays included: its group writes its own in every step that would read them all.
    pub mixed: bool,
    /// Where a polarity that no scan declares comes from: `ei` (electron ionisation makes positive ions), `user` (the answer of the user) or empty.
    pub polarity_from: String,
    /// The LC method the file was acquired with (empty: not known, all such files count as one method).
    pub lc: String,
    /// The DIA isolation windows are known and do not overlap in a broken way.
    pub windows_ok: bool,
    /// How many samples the container holds. Above 1 with an empty `sample`, only the first is planned and the group says so.
    pub samples: u32,
    /// The name of the sample these facts are of, when `name` is `FILE@ID` (one sample of a container with several); else empty.
    pub sample: String,
    /// The file of the maker it is a sample of, as the page names it (the CLI leaves it empty: there the samples of a file have its SHA-256).
    pub container: String,
    /// The readings of its Waters functions the user set (`2=ms2`, `functions::text`); empty: the automatic ones.
    pub functions: String,
    /// The lock mass correction of its reader: `applied`, `off` (the user left it out) or empty (`lock_mass`).
    pub lock_mass: String,
    /// When the run started, as the file says (ISO 8601); empty: not known.
    pub acquired: String,
    /// The role the user gave the file (`sample`, `t0`, `blank`, `qc`, ...; `samples::known_role`); empty: the file name decides.
    pub role: String,
    /// The sampling time the user gave a sample, in minutes (`Some(None)`: it has none); None: the file name decides.
    pub time_min: Option<Option<f64>>,
}

impl Facts {
    /// The answer of the user (1, -1) for a file whose scans declare no polarity; a file that declares one keeps it.
    pub fn answer_polarity(&mut self, p: i8) {
        if self.polarity.is_empty() || self.polarity_from == "ei" {
            (self.polarity, self.polarity_from) = (vec![p], "user".into());
        }
    }
}

/// A library file given to the compiler.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Library {
    pub name: String,
    pub sha256: String,
    pub bytes: Option<u64>,
}

/// What the caller asks for.
#[derive(Debug, Clone, Default)]
pub struct Options {
    /// `auto` or the id of a preset.
    pub preset: String,
    pub libraries: Vec<Library>,
    /// The suspect lists (`.mzsus` or CSV) to search in the high-resolution tables.
    pub suspects: Vec<Library>,
    /// The regulatory lists the names found are looked up in: the package (`.mzsus`), then the lists the user imported.
    pub lists: Vec<Library>,
    /// `INSTANCE.NAME=VALUE` edits of the user (they win over every other value).
    pub sets: Vec<String>,
    /// The TP option: one molecule whose transformation products are searched in every group.
    pub tp: Option<super::auto_tp::TpRequest>,
}

/// A file left out, with the stable key of the reason.
#[derive(Debug, Clone, PartialEq)]
pub struct Skipped {
    pub file: String,
    pub reason: &'static str,
    pub detail: String,
}

/// The role of a file, from the user or from its name; `doubtful`: nobody and no word of the name decided it, the file is a sample by default.
#[derive(Debug, Clone, PartialEq)]
pub struct Role {
    pub file: String,
    pub role: String,
    pub doubtful: bool,
    /// The user chose it.
    pub chosen: bool,
}

/// One value of the plan: where it comes from (`recipe`, `group`, `estimate` or `edit`) and why.
#[derive(Debug, Clone, PartialEq)]
pub struct Decision {
    pub instance: String,
    pub param: String,
    pub value: String,
    pub unit: String,
    pub origin: &'static str,
    pub reason: String,
}

/// A set of files that are processed together.
#[derive(Debug, Clone)]
pub struct Group {
    pub id: String,
    pub files: Vec<String>,
    pub acquisition: String,
    pub resolution: String,
    pub polarity: i8,
    pub lc: String,
    pub preset: String,
    pub reason: String,
    pub plan: Plan,
    pub samples_json: String,
    pub roles: Vec<Role>,
    pub decisions: Vec<Decision>,
    pub notes: Vec<String>,
    /// What the TP option does in this group (None: the option is off).
    pub tp: Option<super::auto_tp::GroupTp>,
    /// `flow::check` against the descriptors: `instance`, `error_key`.
    pub problems: Vec<(String, String)>,
}

/// The answer of `compile`.
#[derive(Debug, Clone)]
pub struct Auto {
    pub preset: String,
    pub files: usize,
    pub groups: Vec<Group>,
    pub skipped: Vec<Skipped>,
    /// How the molecule of the TP option was read (None: the option is off).
    pub tp: Option<super::auto_tp::Parent>,
    /// The set of reactions the user chose for the TP option (empty: the default one); `parent.json` carries it.
    pub tp_profile: String,
}

/// One preset of the file.
pub struct PresetDef {
    pub id: String,
    pub auto: bool,
    pub acquisition: Vec<String>,
    pub resolution: Vec<String>,
    pub needs_windows: bool,
    pub steps: Vec<Value>,
}

/// The presets of `flow-presets/1`.
pub fn presets() -> Result<Vec<PresetDef>> {
    let doc = json::parse(PRESETS.as_bytes())?;
    let words = |v: Option<&Value>| -> Vec<String> {
        v.map(|a| {
            a.arr()
                .iter()
                .filter_map(|x| x.str().map(String::from))
                .collect()
        })
        .unwrap_or_default()
    };
    Ok(doc
        .get("presets")
        .map(|a| a.arr())
        .unwrap_or_default()
        .iter()
        .map(|p| PresetDef {
            id: p.get("id").and_then(|v| v.str()).unwrap_or("").to_string(),
            auto: matches!(p.get("auto"), Some(Value::Bool(true))),
            acquisition: words(p.get("acquisition")),
            resolution: words(p.get("resolution")),
            needs_windows: p.get("needs").and_then(|v| v.str()) == Some("windows"),
            steps: p.get("steps").map(|a| a.arr().to_vec()).unwrap_or_default(),
        })
        .collect())
}

fn skip(file: &str, reason: &'static str, detail: &str) -> Skipped {
    Skipped {
        file: file.into(),
        reason,
        detail: detail.into(),
    }
}

/// A file with scans of both polarities as two files of one: each group detects the scans of its own polarity (`@polarity` of the preset).
fn by_polarity(f: &Facts) -> Vec<Facts> {
    let one = |p: &i8| Facts {
        polarity: vec![*p],
        ..f.clone()
    };
    match f.acquisition.as_str() {
        "mrm" => vec![f.clone()],
        _ if f.polarity.len() < 2 => vec![f.clone()],
        _ => f.polarity.iter().map(one).collect(),
    }
}

/// What a group says of its files that hold both polarities.
fn both_note(members: &[&Facts], pol: i8) -> Option<String> {
    let n = members.iter().filter(|f| f.mixed).count();
    let sign = if pol < 0 { "negative" } else { "positive" };
    (pol != 0 && n > 0).then(|| {
        format!(
            "{n} of {} files hold scans of both polarities: this group reads the {sign} ones",
            members.len()
        )
    })
}

/// Why a file cannot be planned, or its polarity (0 for an MRM file, which has none to choose).
fn plannable(f: &Facts) -> std::result::Result<i8, Skipped> {
    match f.acquisition.as_str() {
        "msn" | "uv" | "empty" | "infusion" => Err(skip(&f.name, "not_lc_ms", &f.acquisition)),
        "full" | "dda" | "dia" | "sim" | "epi" | "ms2-targeted" => match f.polarity.as_slice() {
            [p] if f.resolution.is_empty() => Err(skip(
                &f.name,
                "unknown_resolution",
                &format!("polarity {p}"),
            )),
            [p] => Ok(*p),
            [] => Err(skip(&f.name, "unknown_polarity", "")),
            // `by_polarity` left one
            [p, ..] => Ok(*p),
        },
        "mrm" => Ok(0),
        other => Err(skip(&f.name, "unknown_acquisition", other)),
    }
}

/// The preset of a group and the reason, or the reason it has none. `want` is `auto` or the id the user chose.
fn pick<'a>(
    defs: &'a [PresetDef],
    want: &str,
    acq: &str,
    res: &str,
    windows: bool,
) -> std::result::Result<(&'a PresetDef, String, bool), (&'static str, String)> {
    let by = |id: &str| defs.iter().find(|d| d.id == id && !d.auto);
    let named = if want == "auto" {
        match (acq, res) {
            ("mrm", _) => "mrm",
            ("dia", _) => "dia",
            (_, "lr") => "q1",
            (_, "hr") => "hrms",
            _ => return Err(("no_preset", format!("{acq} at unknown resolution"))),
        }
    } else {
        want
    };
    let def = by(named).ok_or_else(|| ("preset_unknown", named.to_string()))?;
    // the windows are looked at only for a DIA file: any other file is a mismatch, as for every other preset
    if def.needs_windows && acq == "dia" && !windows {
        let hrms = by("hrms").ok_or(("preset_unknown", "hrms".to_string()))?;
        return Ok((
            hrms,
            "DIA without valid isolation windows: MS1 only".into(),
            true,
        ));
    }
    // the reading of the file can be wrong or not what the user wants: named, the full-scan preset takes a DIA file and leaves its MS2 scans out
    if want == "hrms" && acq == "dia" && res == "hr" {
        return Ok((
            def,
            "preset hrms chosen on a DIA file: MS1 only".into(),
            true,
        ));
    }
    let fits = def.acquisition.iter().any(|a| a == acq) && def.resolution.iter().any(|r| r == res);
    if !fits {
        let word = |r: &str| if r.is_empty() { "unknown" } else { r }.to_string();
        let resolutions: Vec<_> = def.resolution.iter().map(|r| word(r)).collect();
        return Err((
            "preset_mismatch",
            format!(
                "preset {named} does not take {acq} at {} resolution; it takes {} at {} resolution",
                word(res),
                def.acquisition.join(", "),
                resolutions.join(" or ")
            ),
        ));
    }
    let why = if want == "auto" {
        format!("{acq} at {res} resolution")
    } else {
        format!("preset {named} chosen")
    };
    Ok((def, why, false))
}

/// The dataset and the sample id of a plan input: `FILE@ID`, else the name alone.
pub(super) fn split(name: &str) -> (&str, u32) {
    name.rsplit_once('@')
        .and_then(|(n, id)| Some((n, id.parse().ok()?)))
        .unwrap_or((name, 0))
}

/// The order of the files of a plan: by dataset, then by sample id as a number, so `@10` follows `@9`.
fn in_order(files: &mut Vec<&Facts>) {
    crate::sortc::any_by(files, |a, b| {
        let key = |f: &Facts| (split(&f.name).0.to_string(), split(&f.name).1);
        (key(a), &a.name, &a.sha256).cmp(&(key(b), &b.name, &b.sha256))
    });
}

/// A blank often has no MS2 (mode `full`) while the samples of its series are DDA: with the same LC method, polarity and resolution it belongs to that group, so it
/// moves into the one DDA group that fits (none or several: it stays apart).
fn fold_blanks(keyed: &mut BTreeMap<String, Vec<&Facts>>) {
    let blank = |files: &[&Facts]| {
        let (_, roles, _) = roles(files);
        roles.iter().all(|r| r.role == "blank")
    };
    let apart: Vec<String> = keyed
        .iter()
        .filter(|(k, v)| k.ends_with("|full") && blank(v))
        .map(|(k, _)| k.clone())
        .collect();
    for key in apart {
        let stem = &key[..key.len() - "full".len()];
        let hosts: Vec<String> = keyed
            .keys()
            .filter(|k| k.starts_with(stem) && k.ends_with("|dda"))
            .cloned()
            .collect();
        if let [host] = hosts.as_slice()
            && let Some(files) = keyed.remove(&key)
        {
            let at = keyed.entry(host.clone()).or_default();
            at.extend(files);
            in_order(at);
        }
    }
}

/// Two names of one file: the same bytes and, in a container, the same sample.
fn same_bytes(a: &Facts, b: &Facts) -> bool {
    !a.sha256.is_empty() && a.sha256 == b.sha256 && split(&a.name).1 == split(&b.name).1
}

/// The file that stands for its group (mode, resolution, polarity): a folded blank (mode `full`) never decides it, the first file that is not a full scan does.
pub(super) fn lead<'a>(members: &[&'a Facts]) -> &'a Facts {
    members
        .iter()
        .find(|f| f.acquisition != "full")
        .copied()
        .unwrap_or(members[0])
}

/// Compiles the plans of `files` (any order: the result does not depend on it).
/// Two libraries or suspect lists with one file name, or a name the plan keeps for its own inputs, would overwrite each other in the folder of a plan.
fn check_library_names(opts: &Options) -> Result<()> {
    let mut names: Vec<&str> = vec!["samples.json", "parent.json"];
    let lists = opts.suspects.iter().chain(&opts.lists);
    for l in opts.libraries.iter().chain(lists) {
        if names.contains(&l.name.as_str()) {
            return Err(Error::new("err.flow.auto.library").with("name", l.name.clone()));
        }
        names.push(&l.name);
    }
    Ok(())
}

/// An edit goes to the groups that hold its step; when no group does, the edit fails with the error of `--set`.
fn check_sets(groups: &[Group], sets: &[String], reg: &[Step]) -> Result<()> {
    let Some(first) = groups.first() else {
        return Ok(());
    };
    for set in sets {
        let id = set.split_once('.').map_or("", |(i, _)| i);
        // every preset has the row filter and the trend: their edits were checked when each group was planned, and a group may have left the step out
        if super::auto_rows::LEFT_OUT.contains(&id) {
            continue;
        }
        if !groups
            .iter()
            .any(|g| g.plan.steps.iter().any(|x| x.id == id))
        {
            apply_sets(&mut first.plan.clone(), reg, std::slice::from_ref(set))?;
        }
    }
    Ok(())
}

/// No isolation windows: only the MS1 level is planned, so the group is a full scan for the plan (no MS2 link, no library match).
fn as_full_scan(members: &[&Facts]) -> Vec<Facts> {
    members
        .iter()
        .map(|f| Facts {
            acquisition: "full".into(),
            ..(*f).clone()
        })
        .collect()
}

/// The files in the order given, without the ones that repeat the name or the bytes of an earlier one; those are `skipped` with their reason.
fn without_copies<'a>(sorted: Vec<&'a Facts>, skipped: &mut Vec<Skipped>) -> Vec<&'a Facts> {
    let mut seen: Vec<&Facts> = Vec::new();
    for f in sorted {
        if let Some(o) = seen.iter().find(|o| o.name == f.name || same_bytes(o, f)) {
            let reason = if o.name == f.name {
                "duplicate_name"
            } else {
                "duplicate"
            };
            skipped.push(skip(&f.name, reason, &o.name));
            continue;
        }
        seen.push(f);
    }
    seen
}

pub fn compile(files: &[Facts], opts: &Options, reg: &[Step]) -> Result<Auto> {
    let defs = presets()?;
    let want = if opts.preset.is_empty() {
        "auto"
    } else {
        opts.preset.as_str()
    };
    if !defs.iter().any(|d| d.id == want) {
        return Err(Error::new("err.flow.auto.preset").with("preset", want));
    }
    check_library_names(opts)?;
    let mut sorted: Vec<&Facts> = files.iter().collect();
    in_order(&mut sorted);
    let (mut skipped, mut keyed) = (Vec::new(), BTreeMap::<String, Vec<&Facts>>::new());
    let seen = without_copies(sorted, &mut skipped);
    let planned: Vec<Facts> = seen.iter().flat_map(|f| by_polarity(f)).collect();
    for f in &planned {
        match plannable(f) {
            Err(s) => skipped.push(s),
            Ok(p) => {
                let key = format!("{}|{:+}|{}|{}", f.lc, p, f.resolution, f.acquisition);
                keyed.entry(key).or_default().push(f);
            }
        }
    }
    fold_blanks(&mut keyed);
    let tp = opts.tp.as_ref().map(auto_tp::resolve);
    let mut groups: Vec<Group> = Vec::new();
    for members in keyed.values() {
        let first = lead(members);
        let windows = members.iter().all(|f| f.windows_ok);
        let pol = plannable(first).unwrap_or(0);
        match pick(&defs, want, &first.acquisition, &first.resolution, windows) {
            Err((reason, detail)) => {
                skipped.extend(members.iter().map(|f| skip(&f.name, reason, &detail)));
            }
            Ok((def, why, ms1_only)) => {
                let n = groups.len() + 1;
                let owned = if ms1_only {
                    as_full_scan(members)
                } else {
                    Vec::new()
                };
                let as_ms1: Vec<&Facts> = owned.iter().collect();
                let mut group = auto_plan::group(
                    &format!("g{n}"),
                    (def, &why),
                    if ms1_only { &as_ms1 } else { members },
                    pol,
                    opts,
                    tp.as_ref(),
                    reg,
                )?;
                group.notes.extend(both_note(members, pol));
                groups.push(group);
            }
        }
    }
    check_sets(&groups, &opts.sets, reg)?;
    crate::sortc::any_by(&mut skipped, |a, b| a.file.cmp(&b.file));
    skipped.dedup(); // both halves of a file, out for the same reason
    Ok(Auto {
        preset: want.into(),
        files: files.len(),
        groups,
        skipped,
        tp,
        tp_profile: opts
            .tp
            .as_ref()
            .map_or_else(String::new, |t| t.profile.clone()),
    })
}
