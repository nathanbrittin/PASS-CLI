//! The traces of the LC modules of a run (`AcqData/BinPump1.cd` and `.cg`, `TCC1`, `HiP-ALS1`, `DAD1`...): pump pressure and flow, solvent ratios, temperatures, the wavelengths a
//! diode array recorded. The `.cd` describes the signals and the `.cg` holds, for each, the first time, the step (minutes) and the values. A pressure is in pascal, as in the other readers.

use crate::mzml::{ChromKind, Chromatogram};
use crate::pressure_unit::{is_pressure, pascal_per};

/// The head both files begin with.
const HEAD: usize = 68;
/// After the count of points: evenly spaced times in minutes. The only axis seen; another one is not decoded.
const TIME_AXIS: [u8; 28] = [
    1, 0, 0, 0, 2, 0, 0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0xf0, 0x3f, 6, 0, 0, 0,
];
/// Before the unit of the values, and after it: `f64` values with a factor of 1.
const VALUES: [u8; 12] = [3, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0];
const VALUES_END: [u8; 16] = [0, 0, 0, 0, 0, 0, 0xf0, 0x3f, 6, 0, 0, 0, 2, 0, 0, 0];

/// The traces found in the side files of a folder.
#[derive(Default)]
pub(super) struct Found {
    pub(super) traces: Vec<Chromatogram>,
    /// The files the traces were read from, no longer listed as not decoded.
    pub(super) files: Vec<String>,
    /// What a cut or damaged `.cg` lost.
    pub(super) notes: Vec<String>,
    /// The signals that lost points, or all of them (`Losses::traces`).
    pub(super) damaged: usize,
}

/// Reads front to back; `None` past the end.
struct Cursor<'a>(&'a [u8]);

impl<'a> Cursor<'a> {
    fn take(&mut self, n: usize) -> Option<&'a [u8]> {
        let (a, b) = self.0.split_at_checked(n)?;
        self.0 = b;
        Some(a)
    }
    #[inline(never)]
    fn u32(&mut self) -> Option<u32> {
        Some(u32::from_le_bytes(self.take(4)?.try_into().ok()?))
    }
    fn u64(&mut self) -> Option<u64> {
        Some(u64::from_le_bytes(self.take(8)?.try_into().ok()?))
    }
    fn f64(&mut self) -> Option<f64> {
        self.u64().map(f64::from_bits)
    }
    /// One length byte and the text.
    #[inline(never)]
    fn text(&mut self) -> Option<String> {
        let n = usize::from(*self.take(1)?.first()?);
        Some(String::from_utf8_lossy(self.take(n)?).trim().to_string())
    }
    fn is(&mut self, want: &[u8]) -> Option<()> {
        (self.take(want.len())? == want).then_some(())
    }
}

/// One signal of a `.cd`.
struct Signal {
    channel: String,
    name: String,
    unit: String,
    at: usize,
    points: usize,
}

/// The signals of a `.cd`; `None` when it is not laid out as the ones known.
fn signals(cd: &[u8]) -> Option<Vec<Signal>> {
    let mut c = Cursor(cd.get(HEAD..)?);
    if c.u32()? != 1 {
        return None;
    }
    c.u32()?; // a number of the module
    let mut out = Vec::new();
    for _ in 0..c.u32()? {
        let (channel, name) = (c.text()?, c.text()?);
        c.u32()?; // 1 or 2, with the same layout
        let (at, points) = (usize::try_from(c.u64()?).ok()?, c.u32()? as usize);
        c.is(&TIME_AXIS)?;
        c.is(&VALUES)?;
        let unit = c.text()?;
        c.is(&VALUES_END)?;
        out.push(Signal {
            channel,
            name,
            unit,
            at,
            points,
        });
    }
    c.0.is_empty().then_some(out)
}

/// The times and the values of a signal (each times `k`), as many as a cut or damaged `.cg` still holds: a value no module writes, not finite or past an `f32`, is left out
/// here, or one such point would refuse the whole run (`readers_finite`).
fn points(cg: &[u8], s: &Signal, k: f64) -> (Vec<f64>, Vec<f64>) {
    let mut c = Cursor(cg.get(s.at..).unwrap_or(&[]));
    let (first, step) = (c.f64(), c.f64());
    let (mut time, mut y) = (Vec::new(), Vec::new());
    if let (Some(first), Some(step)) = (first, step) {
        for i in 0..s.points {
            let Some(v) = c.f64() else { break };
            let (t, v) = (first + i as f64 * step, v * k);
            if t.is_finite() && v.abs() <= f64::from(f32::MAX) {
                time.push(t);
                y.push(v);
            }
        }
    }
    (time, y)
}

fn trace(module: &str, s: Signal, cg: &[u8]) -> Chromatogram {
    let (mut kind, mut factor) = (ChromKind::Analog, None);
    if is_pressure(&s.name, &s.unit) {
        kind = ChromKind::Pressure;
        factor = pascal_per(&s.unit);
    } else if s.unit == "mAU" {
        kind = ChromKind::Pda;
    }
    let (time, intensity) = points(cg, &s, factor.unwrap_or(1.0));
    Chromatogram {
        index: 0,
        id: format!("{module} {}: {}", s.channel, s.name),
        kind,
        q1: None,
        q3: None,
        unit: if factor.is_some() {
            "pascal".into()
        } else {
            s.unit
        },
        time,
        intensity,
    }
}

/// The traces of every module whose two files are in `files` (path in the folder, bytes), in the order of the names.
pub(super) fn read(files: &[(&str, &[u8])]) -> Found {
    let mut found = Found::default();
    let mut described: Vec<_> = (files.iter())
        .filter_map(|(n, b)| {
            let (stem, ext) = n.rsplit_once('.')?;
            ext.eq_ignore_ascii_case("cd").then_some((*n, stem, *b))
        })
        .collect();
    crate::sortc::slice_by(&mut described, |a, b| a.0.cmp(b.0));
    for (cd_name, stem, cd) in described {
        let data = (files.iter()).find(|(n, _)| {
            n.rsplit_once('.')
                .is_some_and(|(s, e)| s == stem && e.eq_ignore_ascii_case("cg"))
        });
        let (Some((cg_name, cg)), Some(list)) = (data, signals(cd)) else {
            continue;
        };
        let module = stem.rsplit('/').next().unwrap_or(stem);
        let (mut have, mut want) = (0, 0);
        for s in list {
            let points = s.points;
            want = points.saturating_add(want);
            let t = trace(module, s, cg);
            found.damaged += usize::from(t.time.len() < points);
            have += t.time.len();
            if !t.time.is_empty() {
                found.traces.push(t);
            }
        }
        if have < want {
            found.notes.push(format!(
                "{cg_name}: {have} of {want} points of its traces read"
            ));
        }
        found.files.extend([cd_name.into(), (*cg_name).into()]);
    }
    found
}
