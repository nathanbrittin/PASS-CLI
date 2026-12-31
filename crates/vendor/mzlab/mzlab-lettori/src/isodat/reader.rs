//! An Isodat file as a `Reader`: a run of traces, one per collector and gas.

use super::cups::{configurations, Cup};
use super::flow::{self, Table};
use super::{broken, info, inlet, scan, table};
use crate::not_carried;
use crate::tracerun::{iso, whole, Trace, TraceReader, TraceRun};
use mzlab_core::error::Result;
use mzlab_core::method_fields::Field;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};

const UNIT: &str = "mV";
/// What `recognize` reads of a file whose first bytes are not the ones of the format.
const HEAD: usize = 65_536;
const EXTENSIONS: &[&str] = &[".dxf", ".cf", ".did", ".caf", ".scn"];

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "thermo-isodat",
    contratto: CONTRATTO,
    estensioni: EXTENSIONS,
    riconosci: recognize,
    open,
};

/// The first bytes tell the format, whatever the name: a `.dxf` is also a drawing. A file with the right name and a damaged start is taken when what follows is of the
/// format.
fn recognize(fs: &mut FileSet) -> Fiducia {
    if fs.members.len() != 1 {
        return Fiducia::No;
    }
    if info::is_isodat(&fs.testa(0, 32)) {
        return Fiducia::Si;
    }
    let named = EXTENSIONS.iter().any(|e| fs.find(e).is_some());
    if named && info::looks_isodat(&fs.testa(0, HEAD)) {
        return Fiducia::Forse;
    }
    Fiducia::No
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    if fs.members.is_empty() {
        return Err(fs.not_accepted());
    }
    let mut file = fs.members.remove(0);
    let b = whole(&mut file, limits)?;
    let run = read(&b)?;
    Ok(Box::new(TraceReader::new(ENTRY.id, file, run)))
}

/// The mass of a collector and what the file says of it.
fn cup_fields(place: &str, k: usize, cup: Option<Cup>) -> Vec<Field> {
    let place = format!("isodat:{place}");
    let Some(c) = cup else {
        return Vec::new();
    };
    let mut v = Vec::new();
    let name = |what: &str| format!("collector {} {what}", k + 1);
    v.push(Field::new(&place, &name("m/z"), c.mz));
    if c.number > 0 {
        v.push(Field::new(&place, &name("cup"), c.number));
    }
    if let Some(r) = c.resistor {
        v.push(Field::new(&place, &name("resistor"), r).unit("ohm"));
    }
    v
}

fn cut(run: &mut TraceRun, place: String) {
    run.lost += 1;
    run.warnings.push(("meta.truncated", place));
}

/// The name of a trace whose mass is not known says which collector it is.
fn name(gas: &str, k: usize, known: bool) -> String {
    match (known, gas) {
        (true, g) => g.to_string(),
        (false, "") => format!("collector {}", k + 1),
        (false, g) => format!("{g} collector {}", k + 1),
    }
}

/// The gases of a continuous flow run, one trace per collector.
fn gases(run: &mut TraceRun, tables: Vec<Table>, dwell: Option<f64>) {
    for t in tables {
        let n = t.rows.x.len();
        if n < t.declared {
            cut(run, format!("{}: {n} of {} points", t.name, t.declared));
        }
        if n == 0 {
            continue;
        }
        let minutes: Vec<f64> = t.rows.x.iter().map(|s| s / 60.0).collect();
        for (k, (y, cup)) in t.rows.y.into_iter().zip(t.cups).enumerate() {
            run.fields.extend(cup_fields(&t.name, k, cup));
            run.traces.push(Trace {
                mz: cup.map(|c| c.mz),
                name: name(&t.name, k, cup.is_some()),
                not_time: false,
                unit: UNIT,
                dwell,
                time: minutes.clone(),
                y,
            });
        }
    }
}

/// The reads of a dual inlet run: the standard and the sample, one trace per collector each, at the minute of each read.
fn dual_inlet(run: &mut TraceRun, i: inlet::Inlet, dwell: Option<f64>) {
    if i.reads.len() < i.declared {
        cut(run, format!("{} of {} reads", i.reads.len(), i.declared));
    }
    for (k, cup) in i.cups.iter().enumerate() {
        run.fields.extend(cup_fields("collectors", k, *cup));
    }
    for (role, standard) in [("standard", true), ("sample", false)] {
        let mine = || i.reads.iter().filter(|r| r.standard == standard);
        if mine().next().is_none() {
            continue;
        }
        for (k, cup) in i.cups.iter().enumerate() {
            run.traces.push(Trace {
                mz: cup.map(|c| c.mz),
                name: name(role, k, cup.is_some()),
                not_time: false,
                unit: UNIT,
                dwell,
                time: mine().map(|r| f64::from(r.tick) / 60_000.0).collect(),
                y: mine().map(|r| r.y[k]).collect(),
            });
        }
    }
}

/// A scan: against the clock it is a run in time; against the voltage or the magnet the abscissa is written as it is, and the name says so.
fn moved(run: &mut TraceRun, s: scan::Scan) {
    let t = &s.points.table;
    if t.rows.x.len() < t.declared {
        cut(run, format!("{} of {} points", t.rows.x.len(), t.declared));
    }
    let in_time = s.is_time();
    let axis = match (s.against.as_str(), s.unit.as_str()) {
        ("", _) => "step".to_string(),
        (a, "") => a.to_string(),
        (a, u) => format!("{a} ({u})"),
    };
    if !in_time {
        let place = format!("the time axis of the traces holds: {axis}");
        run.warnings.push(("meta.notDecoded", place));
    }
    let time: Vec<f64> = if in_time {
        s.x.iter().map(|v| v / 60.0).collect()
    } else {
        s.x.clone()
    };
    for (k, y) in s.points.table.rows.y.into_iter().enumerate() {
        let cup = s.cups.get(k).copied().flatten();
        let mass = cup.and_then(|c| c.ok());
        run.fields.extend(cup_fields("collectors", k, mass));
        let (number, mz) = match cup {
            Some(Ok(c)) => (c.number, Some(c.mz)),
            Some(Err(n)) => (n, None),
            None => (0, None),
        };
        let who = match number {
            0 => format!("collector {}", k + 1),
            n => format!("cup {n}"),
        };
        let name = match mz {
            _ if in_time => who,
            Some(m) => format!("{who} m/z {m} against {axis}"),
            None => format!("{who} against {axis}"),
        };
        run.traces.push(Trace {
            mz,
            name,
            not_time: !in_time,
            unit: UNIT,
            dwell: None,
            time: time.clone(),
            y,
        });
    }
}

/// How the file ends.
enum Kind {
    Gases,
    Inlet,
    Unnamed,
    Older,
    Scan,
    Other,
}

fn read(b: &[u8]) -> Result<TraceRun> {
    let all = configurations(b);
    let dwell = info::integration(b);
    let mut run = TraceRun {
        instrument: ("Thermo Finnigan", None),
        term: Some(("MS:1000125", "Thermo Finnigan instrument model")),
        components: vec![
            ("source", "MS:1000389", "electron ionization"),
            ("analyzer", "MS:1000080", "magnetic sector"),
            ("detector", "MS:1000112", "faraday cup"),
        ],
        acquired: info::date(b).map(iso),
        gaps: not_carried::ISODAT,
        ..TraceRun::default()
    };
    // what is in the file tells its kind: the name can be wrong
    let i = inlet::read(b, &all);
    let (tables, announced) = flow::dxf(b, &all);
    let mut kind = Kind::Other;
    if !i.reads.is_empty() || i.declared > 0 {
        kind = if i.named { Kind::Inlet } else { Kind::Unnamed };
        dual_inlet(&mut run, i, dwell);
        run.fields.extend(table::cycles(b));
        run.fields.extend(table::peaks(b));
    } else if !tables.is_empty() || announced > 0 {
        kind = Kind::Gases;
        if tables.len() < announced {
            cut(&mut run, format!("{} of {announced} gases", tables.len()));
        }
        gases(&mut run, tables, dwell);
        run.fields.extend(table::peaks(b));
    } else {
        let tables = flow::cf(b, &all);
        if !tables.is_empty() {
            kind = Kind::Older;
            gases(&mut run, tables, dwell);
            run.fields.extend(table::peaks(b));
        } else if let Some(s) = scan::read(b).filter(|_| info::may_be_scan(b)) {
            kind = Kind::Scan;
            run.acquired = info::scan_date(b).map(iso);
            moved(&mut run, s);
        }
    }
    if run.traces.iter().all(|t| t.time.is_empty()) {
        return Err(broken("no points of any collector"));
    }
    let tail = match kind {
        // the last two numbers of every file seen
        Kind::Gases => b.ends_with(&[1, 0, 0, 0, 2, 0, 0, 0]),
        Kind::Inlet => b.ends_with(&[1, 0, 0, 0, 1, 0, 0, 0]),
        Kind::Older => info::has_grid(b),
        Kind::Scan => run.acquired.is_some(),
        // a `.caf` has nothing at its end to tell it from a cut one: its last row of results does
        Kind::Unnamed => table::whole(b),
        Kind::Other => true,
    };
    if !tail && run.lost == 0 {
        let place = "the end, with results or data of the sample";
        run.warnings.push(("meta.truncated", place.into()));
    }
    for (key, value) in info::sequence(b) {
        if key == "Identifier 1" && !value.trim().is_empty() {
            run.sample = Some(value.clone());
        }
        if !value.trim().is_empty() {
            // a number (the amount, the row) names nobody, unless the column is for names
            let plain = value.trim().parse::<f64>().is_ok() && !key.starts_with("Identifier");
            let f = Field::new("isodat:sequence", &key, value);
            run.fields.push(if plain { f } else { f.id() });
        }
    }
    let messages = info::messages(b).into_iter().enumerate();
    run.fields.extend(
        messages.map(|(k, m)| Field::new("isodat:messages", &format!("message {}", k + 1), m).id()),
    );
    if let Some(h) = info::h3(b) {
        run.fields.push(Field::new("isodat:run", "H3 factor", h));
    }
    if let Some(s) = dwell {
        let f = Field::new("isodat:run", "integration time", s);
        run.fields.push(f.unit("s"));
    }
    Ok(run)
}
