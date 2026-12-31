//! Where the spectra are. The four kinds of file are told by what they hold, not by the name.

use super::props::Props;
use super::run::{Law, Piece, Points, Run, Stored};
use super::tree::{Node, Tree, ROOT};
use super::{broken, u32_at, u64_at};
use mzlab_core::error::Result;
use mzlab_core::readers::Limits;
use mzlab_core::sortc::SortC as _;

/// Seconds of a channel of the flight time, when the file does not say it.
const CHANNEL: f64 = 5e-11;
/// The length of a row of `MacroChannelInfo`.
const MACRO_ROW: usize = 24;
/// Electronvolts and unified mass units of a kilogram and a joule.
const CHARGE: f64 = 1.602_176_634e-19;
const DALTON: f64 = 1.660_539_066_60e-27;

/// The runs the file holds, one for each analyser. None: a file of this maker without spectra (settings, reports).
pub fn read(tree: &mut Tree, limits: &Limits) -> Result<Vec<Run>> {
    // a damaged first folder is an error, not a file of another program
    tree.children(ROOT)?;
    if let Some(raw) = tree.child(ROOT, "rawdata") {
        return raw_runs(tree, raw);
    }
    if let Some(at) = tree.find(ROOT, "filterdata/TofCorrection/Spectrum/Reduced Data") {
        return Ok(vec![analysis(tree, at)?]);
    }
    let Some(at) = tree.child(ROOT, "CommonDataObjects") else {
        return Ok(Vec::new());
    };
    if let Some(set) = tree.child(at, "SIMSDataSet") {
        let mut runs = vec![data_set(tree, set, None, limits)?];
        // a run with both analysers has the spectra of the second here
        if let Some(more) = tree.child(at, "AdditionalDatasets") {
            for set in tree.children(more)? {
                let general = (runs[0].start.clone(), runs[0].end.clone());
                runs.push(data_set(tree, set.at, Some(general), limits)?);
            }
        }
        in_turn(&mut runs);
        return Ok(runs);
    }
    match tree.child(at, "DataViewCollection") {
        Some(views) => data_views(tree, views),
        None => Ok(Vec::new()),
    }
}

/// The times of the data sets of a run, from the shots of each spectrum: in each scan the analysers work one after the other.
fn in_turn(runs: &mut [Run]) {
    let cycle = runs[0].number("Measurement.CycleTime");
    let Some(cycle) = cycle.filter(|c| *c > 0.0) else {
        return;
    };
    let scans = runs[0].scans as usize;
    let whole = |r: &Run| {
        let same = r.scans as usize == scans && r.shots.len() >= r.spectra;
        same && scans > 0 && r.spectra.is_multiple_of(scans)
    };
    if !runs.iter().all(whole) {
        // the scans do not match: each analyser by its own shots
        for r in runs {
            let shots = std::mem::take(&mut r.shots);
            r.times_of(&shots);
        }
        return;
    }
    let mut done = 0u64;
    for scan in 0..scans {
        for r in runs.iter_mut() {
            let each = r.spectra / scans;
            for k in scan * each..(scan + 1) * each {
                r.times.push(done as f64 * cycle / 60.0);
                done += u64::from(r.shots[k]);
            }
        }
    }
}

fn settings(tree: &mut Tree, at: u64, names: &[&str]) -> Props {
    for name in names {
        if let Some(folder) = tree.child(at, name) {
            match Props::read(tree, folder) {
                Ok(p) if !p.0.is_empty() => return p,
                _ => {}
            }
        }
    }
    Props::default()
}

/// The law of the folder at `at`, for channels of `unit` seconds.
fn law(tree: &mut Tree, at: u64, unit: f64) -> Option<Law> {
    let (sf, k0) = (tree.f64(at, "sf")?, tree.f64(at, "k0")?);
    // the width is in picoseconds
    let width = tree.f64(at, "channelwidth").filter(|w| *w > 0.0);
    let step = width.map_or(1.0, |w| w * 1e-12 / unit);
    // 100 ps over 50 ps is 2, whatever the rounding says
    let whole = step.round();
    let step = if (step - whole).abs() < 1e-6 {
        whole
    } else {
        step
    };
    (sf > 0.0 && step > 0.0).then_some(Law { sf, k0, step })
}

fn unit(p: &Props) -> f64 {
    let t = p.number("Registration.TimeResolution");
    t.filter(|t| *t > 0.0).unwrap_or(CHANNEL)
}

/// The columns of the image do not start their ions at the same distance from the analyser: the primary ions come at 45 degrees and reach one side later.
/// The maker's program takes this away before it adds the columns; here the same, in whole channels, from the size of the image and the speed of the primary ions.
fn columns(p: &Props, unit: f64) -> Vec<i32> {
    let of = |name: &str| p.number(name).filter(|v| *v > 0.0);
    let all = (
        of("Registration.Raster.Resolution"),
        of("Registration.Raster.FieldOfView"),
        of("Instrument.PrimaryGun.Energy"),
        of("Instrument.PrimaryGun.MassPerCharge"),
    );
    let (Some(n), Some(field), Some(volts), Some(mass)) = all else {
        return Vec::new();
    };
    if n > 65536.0 {
        return Vec::new();
    }
    let speed = (2.0 * volts * CHARGE / (mass * DALTON)).sqrt();
    let each = field / n / speed / unit * std::f64::consts::FRAC_1_SQRT_2;
    (0..n as u32)
        .map(|x| (each * (f64::from(x) - (n - 1.0) / 2.0) + 0.5).floor() as i32)
        .collect()
}

/// The first words of mark `62`, before a spectrum of the Orbitrap: column, row, scan, number of the spectrum; then its shots.
struct Shot {
    pixel: (u32, u32),
    shots: u32,
    /// The clock of the run when the spectrum was written.
    clock: Option<u64>,
}

fn shot(b: &[u8], clock: Option<u64>) -> Option<Shot> {
    Some(Shot {
        pixel: (u32_at(b, 0)?, u32_at(b, 4)?),
        shots: u32_at(b, 24)?,
        clock,
    })
}

/// The minutes of spectra written in groups, each group when its last one was over: back from there by the shots of each one. Empty when the file does not say them.
fn counted_back(shots: &[Shot], cycle: Option<f64>) -> Vec<f64> {
    let Some(cycle) = cycle.filter(|c| *c > 0.0) else {
        return Vec::new();
    };
    let mut out: Vec<f64> = Vec::with_capacity(shots.len());
    for group in shots.chunk_by(|a, b| a.clock == b.clock) {
        let Some(end) = group[0].clock else {
            return Vec::new();
        };
        let after = out.last().copied().unwrap_or(0.0);
        let mut left: u64 = group.iter().map(|s| u64::from(s.shots)).sum();
        for s in group {
            let t = end as f64 / 6e10 - left as f64 * cycle / 60.0;
            out.push(t.max(after));
            left -= u64::from(s.shots);
        }
    }
    out
}

fn raw_runs(tree: &mut Tree, raw: u64) -> Result<Vec<Run>> {
    let start = settings(tree, ROOT, &["propstart"]);
    let end = settings(tree, ROOT, &["propend"]);
    let list = tree.children(raw)?;
    // the ions of each scan, and the time of its start: written after the mark of the scan by the time of flight, before it by the Orbitrap
    let mut scans: Vec<Vec<u64>> = Vec::new();
    let (mut packets, mut shots) = (Vec::new(), Vec::new());
    let (mut after, mut before) = (Vec::new(), Vec::new());
    let mut last = None;
    for Node { name, at, .. } in list {
        match name.as_str() {
            "6" => {
                scans.push(Vec::new());
                before.push(last);
                after.push(None);
            }
            "18" => {
                last = tree.value(at).ok().and_then(|v| u64_at(&v, 0));
                if let Some(t @ None) = after.last_mut() {
                    *t = last;
                }
            }
            "14" => {
                if scans.is_empty() {
                    scans.push(Vec::new());
                    after.push(None);
                }
                if let Some(s) = scans.last_mut() {
                    s.push(at);
                }
            }
            "62" => shots.push(tree.value(at).ok().and_then(|v| shot(&v, last))),
            "64" => packets.push(at),
            _ => {}
        }
    }
    // nanoseconds from the start of the run
    let minutes = |t: &[Option<u64>], n: usize| -> Vec<f64> {
        let t: Option<Vec<u64>> = t.get(..n).and_then(|t| t.iter().copied().collect());
        let t = t.unwrap_or_default();
        t.iter().map(|&ns| ns as f64 / 6e10).collect()
    };
    let mut runs = Vec::new();
    // the scan that was starting when the run ended has nothing
    let scans_seen = scans.len();
    while scans.last().is_some_and(Vec::is_empty) {
        scans.pop();
    }
    if !scans.is_empty() || packets.is_empty() {
        let width = unit(&start);
        let shift = columns(&start, width);
        let n = scans.len();
        let points = Points::Ions(scans, shift);
        let mut run = Run::new(points, n, start.clone(), end.clone());
        run.times = minutes(&after, n);
        let scale = tree.child(ROOT, "MassScale");
        let law = scale.and_then(|at| law(tree, at, width));
        run.laws = vec![law.ok_or_else(|| broken("no MassScale"))?];
        runs.push(run);
    }
    if !packets.is_empty() {
        let n = packets.len();
        let mut run = Run::new(Points::Packets(packets), n, start, end);
        let shots: Option<Vec<Shot>> = shots.into_iter().take(n).collect();
        let shots = shots.filter(|s| s.len() == n).unwrap_or_default();
        if shots.iter().any(|s| s.pixel != (0, 0)) {
            run.pixels = shots.iter().map(|s| s.pixel).collect();
        }
        // one spectrum for each scan, or many: then the scans do not give the times
        match n <= scans_seen && run.pixels.is_empty() {
            true => run.times = minutes(&before, n),
            false => run.times = counted_back(&shots, run.number("Measurement.CycleTime")),
        }
        run.orbitrap_method(None);
        runs.push(run);
    }
    Ok(runs)
}

fn analysis(tree: &mut Tree, reduced: u64) -> Result<Run> {
    let start = settings(tree, ROOT, &["propstart"]);
    let end = settings(tree, ROOT, &["propend"]);
    let width = unit(&start);
    let array = tree.child(reduced, "IITFSpecArray");
    let array = array.ok_or_else(|| broken("no IITFSpecArray"))?;
    let (mut spectra, mut shots) = (Vec::new(), Vec::new());
    if let Some(at) = tree.child(array, "ScanSpectra") {
        for n in tree.children(at)? {
            match n.name.as_str() {
                "ScanSpectrum" => spectra.push((n.at, false)),
                "ScanHeader" => {
                    let head = tree.value(n.at).ok();
                    shots.extend(head.and_then(|v| u32_at(&v, 0)));
                }
                _ => {}
            }
        }
    }
    // the older versions keep only the total
    if spectra.is_empty() {
        shots.clear();
        spectra.extend(tree.child(array, "Data").map(|at| (at, true)));
    }
    let n = spectra.len();
    let mut run = Run::new(Points::Bins(spectra), n, start, end);
    run.times_of(&shots);
    let scales = [
        tree.child(reduced, "IMassScaleSFK0"),
        tree.child(ROOT, "MassScale"),
    ];
    let law = scales
        .into_iter()
        .flatten()
        .find_map(|at| law(tree, at, width));
    run.laws = vec![law.ok_or_else(|| broken("no mass scale"))?];
    Ok(run)
}

fn words(b: &[u8]) -> Vec<u32> {
    b.chunks_exact(4).filter_map(|c| u32_at(c, 0)).collect()
}

/// The shots of each spectrum, eight bytes each: the low half is enough.
fn shots(tree: &mut Tree, set: u64, name: &str) -> Vec<u32> {
    let all = tree.get(set, name).unwrap_or_default();
    words(&all).into_iter().step_by(2).collect()
}

/// `general`: the settings of the run, which only its first data set has.
fn data_set(
    tree: &mut Tree,
    set: u64,
    general: Option<(Props, Props)>,
    limits: &Limits,
) -> Result<Run> {
    let (start, end) = general.unwrap_or_else(|| {
        let start = settings(tree, set, &["propstart"]);
        (start, settings(tree, set, &["Header", "propend"]))
    });
    if let Some(ends) = tree.get(set, "RawData-pixelOffsets") {
        let ends = words(&ends);
        let shots = shots(tree, set, "VoxelData.AnalysisShots");
        let mut part = |name: &str| {
            let at = tree.child(set, name);
            Stored::open(tree, at.ok_or_else(|| broken(name))?, limits)
        };
        let (mass, height) = (
            part("RawData-massValues")?,
            part("RawData-intensityValues")?,
        );
        let n = ends.len();
        let mut run = Run::new(Points::Lists { mass, height, ends }, n, start, end);
        let law = (tree.f64(set, "massScaleSF"), tree.f64(set, "massScaleK0"));
        let (Some(sf), Some(k0)) = law else {
            return Err(broken("no massScaleSF"));
        };
        run.laws = vec![Law { sf, k0, step: 1.0 }];
        run.scans = tree.u32(set, "sizeZ").unwrap_or(0);
        run.shots = shots;
        let side = |name: &str, tree: &mut Tree| tree.u32(set, name).unwrap_or(1);
        let (x, y) = (side("sizeX", tree), side("sizeY", tree));
        // one spectrum for each pixel, the columns first
        if x > 1 || y > 1 {
            let one = side("injectionsPerVoxel", tree) == 1;
            let all = u64::from(x) * u64::from(y) * u64::from(side("sizeZ", tree));
            if one && x > 0 && y > 0 && all == n as u64 {
                run.pixels = (0..n as u32).map(|k| (k % x, k / x % y)).collect();
            }
        }
        let phase = tree.u32(set, "subphaseIndex");
        run.orbitrap_method(phase);
        return Ok(run);
    }
    let shots = shots(tree, set, "numAnalysisShots");
    let scans = tree.u32(set, "sizeZ").unwrap_or(0);
    limits.ok_entries(u64::from(scans))?;
    let side = |name: &str, tree: &mut Tree| tree.u32(set, name).unwrap_or(0);
    let wide = side("sizeX", tree) > 256 || side("sizeY", tree) > 256;
    let data = tree.child(set, "SIMSData");
    let data = Stored::open(tree, data.ok_or_else(|| broken("no SIMSData"))?, limits)?;
    let info = tree.get(set, "MacroChannelInfo");
    let pieces = pieces(
        tree,
        &data,
        &info.ok_or_else(|| broken("no MacroChannelInfo"))?,
        limits,
    )?;
    let points = Points::Events {
        data,
        pieces,
        event: if wide { 4 } else { 2 },
    };
    let mut run = Run::new(points, scans as usize, start, end);
    run.scans = scans;
    run.shots = shots;
    let width = run
        .number("Registration.TimeResolution")
        .filter(|t| *t > 0.0)
        .unwrap_or(CHANNEL);
    let scale = tree.child(set, "MassScale");
    let law = scale.and_then(|at| law(tree, at, width));
    run.laws = vec![law.ok_or_else(|| broken("no MassScale"))?];
    Ok(run)
}

/// The index of `SIMSData`: each block of channels starts with the scans that have ions in it and where they are.
fn pieces(tree: &mut Tree, data: &Stored, info: &[u8], limits: &Limits) -> Result<Vec<Piece>> {
    let mut out = Vec::new();
    for (block, row) in info.chunks_exact(MACRO_ROW).enumerate() {
        let (Some(at), Some(size), Some(scans)) = (u64_at(row, 0), u64_at(row, 8), u32_at(row, 16))
        else {
            continue;
        };
        if scans == 0 {
            continue;
        }
        limits.ok_entries(out.len() as u64 + u64::from(scans))?;
        let table = words(&data.part(tree, at, u64::from(scans) * 8)?);
        for (i, p) in table.chunks_exact(2).enumerate() {
            let next = table.get(2 * i + 3).map_or(size, |&n| u64::from(n));
            let len = next.checked_sub(u64::from(p[1]));
            let len = len.and_then(|n| u32::try_from(n).ok());
            out.push(Piece {
                scan: p[0],
                block: block as u32,
                at: at.saturating_add(u64::from(p[1])),
                len: len.ok_or_else(|| broken("the index of SIMSData"))?,
            });
        }
    }
    out.sortc_by_key(|p| (p.scan, p.block));
    Ok(out)
}

/// The views of an `.itax`: each one with the total spectrum it was drawn from.
fn data_views(tree: &mut Tree, views: u64) -> Result<Vec<Run>> {
    let (mut spectra, mut laws) = (Vec::new(), Vec::new());
    let mut settings_of = Props::default();
    for view in tree.children(views)? {
        let path = "dataSource/simsDataCache/spectrum/uncorrectedData";
        let Some(at) = tree.find(view.at, path) else {
            continue;
        };
        let p = settings(tree, view.at, &["properties", "Header", "propstart"]);
        let scale = tree.find(view.at, "dataLimits/MassScale");
        if let Some(l) = scale.and_then(|at| law(tree, at, unit(&p))) {
            spectra.push((at, false));
            laws.push(l);
            if settings_of.0.is_empty() {
                settings_of = p;
            }
        }
    }
    if spectra.is_empty() {
        return Ok(Vec::new());
    }
    let n = spectra.len();
    let mut run = Run::new(Points::Bins(spectra), n, Props::default(), settings_of);
    run.laws = laws;
    Ok(vec![run])
}
