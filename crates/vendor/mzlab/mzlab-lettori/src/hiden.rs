//! Hiden MASsoft experiments: files with one stem. The `.dat` holds the values, the `.scn` says what they are, the `.exp` where each cycle starts, the `.env` the instrument.
//! A scan parked on one mass or gauge is a trace with its own clock. A sweep over the masses is a spectrum for each cycle.
mod bytes;
mod dat;
mod env;
mod scn;

use crate::exchange::run::{About, Layout, One, Points, Run, Scan as Shown};
use crate::exchange::{broken, by_mz, named};
use crate::refusal::hiden_alone::incomplete;
use dat::{Block, Walk};
use env::Env;
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::method_wiff::timestamp;
use mzlab_core::mzml::{ChromKind, Chromatogram};
use mzlab_core::readers::{Fiducia, FileSet, Limits, Member, Reader, ReaderEntry, CONTRATTO};
use scn::Scan;

const DAT: &str = ".dat";
const SCN: &str = ".scn";
const EXP: &str = ".exp";
const ENV: &str = ".env";
/// From 1 January 1901 to 1970, in seconds.
const EPOCH: i64 = 2_177_452_800;
const MINUTE: f64 = 60_000.0;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "hiden-massoft",
    contratto: CONTRATTO,
    // the others come along with it (`pair.rs`)
    estensioni: &[DAT],
    riconosci: recognize,
    open,
};

/// Each of these endings belongs to other makers too: only the content tells.
fn recognize(fs: &mut FileSet) -> Fiducia {
    let mark = [dat::MARK, dat::BLOCK].concat();
    for (ending, magic) in [(DAT, &mark[..]), (SCN, scn::MAGIC), (ENV, env::MAGIC)] {
        if let Some(i) = fs.find(ending)
            && fs.testa(i, magic.len()) == magic
        {
            return Fiducia::Si;
        }
    }
    match fs.find(EXP) {
        Some(i) if dat::is_exp(&fs.testa(i, 105)) => Fiducia::Si,
        _ => Fiducia::No,
    }
}

fn whole(file: &mut Member, limits: &Limits) -> Result<Vec<u8>> {
    limits.fits(file.dim)?;
    let mut b = vec![0; usize::try_from(file.dim).map_err(|_| broken("file size"))?];
    file.data.read_at(0, &mut b)?;
    Ok(b)
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let mut beside = |ending: &str| -> Result<Vec<u8>> {
        match fs.find(ending) {
            Some(i) => whole(&mut fs.members[i], limits),
            None => Ok(Vec::new()),
        }
    };
    let (scn, exp, env) = (beside(SCN)?, beside(EXP)?, beside(ENV)?);
    let Some(i) = fs.find(DAT) else {
        let name = fs.members.first().map_or("", |m| m.name.as_str());
        return Err(incomplete(name, DAT));
    };
    let mut file = fs.members.remove(i);
    if scn.is_empty() && exp.is_empty() {
        return Err(incomplete(&file.name, SCN));
    }
    let b = whole(&mut file, limits)?;
    let (one, sweeps) = read(&b, &scn, &exp, &env, limits).map_err(|e| named(e, &file.name))?;
    Ok(Run {
        id: ENTRY.id,
        not_carried: crate::not_carried::HIDEN,
        file,
        samples: vec![one],
        layout: Box::new(sweeps),
    }
    .boxed())
}

/// The blocks that are spectra, each with the scan it follows.
struct Sweeps {
    scans: Vec<Scan>,
    blocks: Vec<Block>,
}

fn points(b: &[u8], block: &Block, scan: &Scan) -> Points {
    let values = block.values(b).enumerate();
    let real = values.filter(|(_, y)| y.is_finite());
    by_mz(
        real.map(|(i, y)| (scan.x(block.offset, i), y as f32))
            .unzip(),
    )
}

impl Layout for Sweeps {
    fn points(&mut self, data: &mut dyn ReadAt, _: usize, k: usize) -> Result<Points> {
        let block = self.blocks.get(k);
        let block = block.ok_or_else(|| Error::new("error.badIndex").with("k", k))?;
        let mut b = vec![0; 8 * block.points];
        data.read_at(block.at as u64, &mut b)?;
        Ok(points(
            &b,
            &Block { at: 0, ..*block },
            &self.scans[block.scan],
        ))
    }
}

/// The scans of a cycle. Without a list that agrees with the data the values keep their place in the cycle and no mass.
fn plan(scn: &[u8], width: Option<usize>) -> Result<(Vec<Scan>, bool)> {
    let (scans, whole) = scn::read(scn);
    match width {
        Some(n) if n != scans.len() => Ok((vec![Scan::default(); n], false)),
        None if !whole || scans.is_empty() => Err(broken("the list of scans is damaged")),
        _ => Ok((scans, true)),
    }
}

fn read(b: &[u8], scn: &[u8], exp: &[u8], env: &[u8], limits: &Limits) -> Result<(One, Sweeps)> {
    let (cycles, again) = dat::cycles(exp);
    let (scans, known) = plan(scn, dat::width(b, &cycles))?;
    let Walk { blocks, mut lost } = dat::walk(b, scans.len(), &cycles);
    limits.ok_entries(blocks.len() as u64)?;
    let env = env::read(env);
    let positive = env.modes.iter().all(|m| m == "RGA") && !env.modes.is_empty();
    let mut out = One {
        about: about(&scans, known, &env, positive, blocks.first()),
        ..One::default()
    };
    let mut lines: Vec<(Vec<f64>, Vec<f64>)> = vec![Default::default(); scans.len()];
    let mut sweeps = Vec::new();
    // a run that is stopped ends its last cycle with blocks of no point
    for block in blocks.iter().filter(|b| b.points > 0) {
        let scan = &scans[block.scan];
        let time = block.elapsed / MINUTE;
        if scan.mass() && scan.sweeps() {
            out.scans.push(Shown {
                time: Some(time),
                polarity: i8::from(positive),
                ..spectrum(b, block, scan, &env)
            });
            sweeps.push(*block);
            continue;
        }
        let (at, values) = &mut lines[block.scan];
        let real: Vec<f64> = block.values(b).filter(|v| v.is_finite()).collect();
        lost += usize::from(real.len() < block.points);
        if scan.sweeps() && !real.is_empty() {
            // there is no axis for a sweep over another quantity than the mass
            at.push(time);
            values.push(real.iter().sum());
        } else {
            at.extend(real.iter().map(|_| time));
            values.extend(real);
        }
    }
    out.lost = lost;
    for (k, line) in lines.into_iter().enumerate() {
        if !line.0.is_empty() {
            out.traces.push(trace(k, &scans[k], &env, positive, line));
        }
    }
    if out.scans.is_empty() && out.traces.is_empty() {
        return Err(broken("no measurement in the .dat"));
    }
    if again > 0 {
        let note = format!(
            "{again} or more written over by MASsoft while it recorded: the files do not have them"
        );
        out.about
            .fields
            .push(("missing cycles".into(), note, false));
    }
    let back = |t: &Chromatogram| t.time.windows(2).any(|w| w[1] < w[0]);
    let scans_back = out.scans.windows(2).any(|w| w[1].time < w[0].time);
    if scans_back || out.traces.iter().any(back) {
        let note =
            "the time goes back where the run was started again: the order is that of the file";
        out.about.fields.push(("clock".into(), note.into(), false));
    }
    let blocks = sweeps;
    Ok((out, Sweeps { scans, blocks }))
}

fn unit<'a>(env: &'a Env, scan: &Scan) -> &'a str {
    env.units.get(&scan.input).map_or("", String::as_str)
}

fn spectrum(b: &[u8], block: &Block, scan: &Scan, env: &Env) -> Shown {
    let found = points(b, block, scan);
    let mut s = Shown {
        // steps of a whole mass are a bar for each ion
        profile: scan.step.abs() < 1.0,
        partial: found.0.len() < block.points,
        filter: format!("{} {} to {}", scan.input, scan.start, scan.stop),
        ..Shown::of(&found)
    };
    if !unit(env, scan).is_empty() {
        s.fields
            .push(("intensity unit".into(), unit(env, scan).into()));
    }
    if block.points < scan.points() {
        let said = format!("{} of {}", block.points, scan.points());
        s.fields.push(("points measured".into(), said));
    }
    s
}

fn trace(
    k: usize,
    scan: &Scan,
    env: &Env,
    positive: bool,
    (time, intensity): (Vec<f64>, Vec<f64>),
) -> Chromatogram {
    let parked = !scan.sweeps();
    let number = k + 1;
    let ion = scan.mass() && parked;
    let mut id = if ion {
        format!("SIM SIC Q1={} channel={number}", scan.start)
    } else if scan.input.is_empty() {
        format!("Channel {number}")
    } else if parked {
        format!("{} channel={number}", scan.input)
    } else {
        format!("{} over {} channel={number}", scan.input, scan.over)
    };
    if ion && !scan.dwell.1 {
        id += &format!(" dwell={}", scan.dwell.0);
    }
    if ion && positive {
        id += " polarity=positive";
    }
    // a name that only repeats the mass says nothing more
    if !scan.name.is_empty() && scan.name.parse() != Ok(scan.start) {
        id += &format!(" name={}", scan.name);
    }
    Chromatogram {
        index: k,
        id,
        kind: if ion {
            ChromKind::Sic
        } else {
            ChromKind::Analog
        },
        q1: ion.then_some(scan.start),
        q3: None,
        unit: unit(env, scan).into(),
        time,
        intensity,
    }
}

fn about(scans: &[Scan], known: bool, env: &Env, positive: bool, first: Option<&Block>) -> About {
    let part = |a: &str, b: &str, c: &str| (a.to_string(), b.to_string(), c.to_string());
    let mut components = Vec::new();
    if positive {
        components.push(part("source", "MS:1000389", "electron ionization"));
    }
    components.push(part("analyzer", "MS:1000081", "quadrupole"));
    for (input, acc, name) in [
        ("SEM", "MS:1000253", "electron multiplier"),
        ("Faraday", "MS:1000112", "faraday cup"),
    ] {
        if scans.iter().any(|s| s.input == input) {
            components.push(part("detector", acc, name));
        }
    }
    let mut fields = Vec::new();
    if let Some(s) = &env.serial {
        fields.push(("serial number".to_string(), s.clone(), false));
    }
    if !known {
        let note = "the .scn is missing or does not agree with the .dat: no mass is known";
        fields.push(("scans".into(), note.into(), false));
    }
    for (k, s) in scans.iter().enumerate().filter(|_| known) {
        fields.push((format!("scan {}", k + 1), s.said(), false));
    }
    let settings = env.settings.iter();
    fields.extend(settings.map(|(name, value)| (name.clone(), value.clone(), false)));
    About {
        acquired: first.map(|b| timestamp(i64::from(b.clock) - EPOCH) + "Z"),
        maker: Some("Hiden Analytical".into()),
        model: env.model.clone(),
        components,
        fields,
        ..About::default()
    }
}

impl Scan {
    /// The scan in words.
    fn said(&self) -> String {
        let time = |(v, percent)| format!("{v}{}", if percent { "%" } else { " ms" });
        let mut s = format!("{} of {}", self.input, self.over);
        s += &match self.sweeps() {
            true => format!(" {} to {} step {}", self.start, self.stop, self.step),
            false => format!(" {}", self.start),
        };
        s += &format!(", dwell {}, settle {}", time(self.dwell), time(self.settle));
        s += &format!(", sensitivity {} and {}", self.factors.0, self.factors.1);
        s
    }
}

#[cfg(test)]
#[path = "hiden/tests.rs"]
mod tests;
