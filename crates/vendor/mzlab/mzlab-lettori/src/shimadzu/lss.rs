//! What the LC or the GC of a run measured beside its masses, or alone: the signals of its detectors and the status curves (`LSS Raw Data`), and the matrix of the
//! photodiode array (`pda`). `2D Data Item` is an XML list of the channels, each with its stream, step, unit and factors; a stream is one block coded as those
//! of the matrix, or plain `f64`. Written from the files themselves (docs/agenti/shimadzu.md) and checked against the text the maker's program exports.

use mzlab_core::error::Result;
use mzlab_core::mzml::{ChromKind, Chromatogram};
use mzlab_core::ole::Ole;
use mzlab_core::pressure_unit::pascal_per;
use mzlab_core::readers::{Limits, Losses};
use mzlab_core::wiff::dad::DadData;

use super::meta::Meta;
use super::pda::{self, Pda};

pub(super) const STORAGE: &str = "LSS Raw Data";
/// The bytes before the values of a block.
const HEAD: usize = 24;
/// `LC Checksum V1`: 16 bytes, then for each stream two entries of (sum, length) as `u64`, the status curves after 16 signals.
const SUMS: usize = 16;
const SUM_ENTRY: usize = 32;
const SIGNALS: usize = 16;

/// The detectors of a run.
#[derive(Default)]
pub(super) struct Lss {
    uv: Option<Pda>,
    signals: Vec<Chromatogram>,
    /// The signals not read whole.
    lost: usize,
}

/// The text of the first `<tag>` of `xml`.
fn tag<'a>(xml: &'a str, tag: &str) -> Option<&'a str> {
    let (_, rest) = xml.split_once(&format!("<{tag}>"))?;
    Some(rest.split_once("</")?.0.trim())
}

/// A number written as the 16 hexadecimal digits of the 8 bytes of a little-endian `f64`.
fn hex(text: &str) -> Option<f64> {
    let v = u64::from_str_radix(text, 16)
        .ok()
        .filter(|_| text.len() == 16)?;
    Some(f64::from_bits(v.swap_bytes())).filter(|v| v.is_finite())
}

/// A channel of `2D Data Item`.
struct Channel {
    stream: String,
    /// Its place in `LC Checksum V1`.
    entry: usize,
    name: String,
    /// Milliseconds: what comes before the first step, and the step.
    delay: f64,
    step: f64,
    factor: f64,
    unit: String,
    optical: bool,
}

impl Channel {
    fn of(item: &str) -> Option<Channel> {
        let status = tag(item, "DK")? == "2";
        let number: usize = tag(item, "CN")?.parse().ok().filter(|n| *n > 0)?;
        let number_of = |t| tag(item, t).and_then(hex);
        let step: f64 = tag(item, "Rate")?.parse().ok().filter(|s| *s > 0.0)?;
        // the axis of the values: its units, and which of them the maker's program shows
        let axis = item.split_once("<Axis ID=\"0\" DUS=\"")?.1;
        let (shown, axis) = axis.split_once('"')?;
        let axis = axis.split("</Axis>").next()?;
        let mut units = axis.split("<US ID=\"").skip(1);
        let unit = units.find(|u| u.split('"').next() == Some(shown));
        let one = unit.and_then(|u| tag(u, "VF")).and_then(hex);
        let unit = unit.and_then(|u| tag(u, "Unit")).unwrap_or_default();
        let one = one.filter(|v| *v != 0.0).unwrap_or(1.0);
        let gain = number_of("CF").unwrap_or(1.0) * number_of("GF").unwrap_or(1.0);
        let unit = if unit == "C" { "°C" } else { unit };
        Some(Channel {
            stream: format!(
                "{} Ch{number}",
                if status { "StatusLog" } else { "Chromatogram" }
            ),
            entry: number - 1 + if status { SIGNALS } else { 0 },
            name: name(item),
            delay: number_of("DLT").unwrap_or(0.0),
            step,
            factor: gain / one,
            unit: unit.into(),
            optical: !status && axis.contains("<Unit>mAU</Unit>"),
        })
    }

    /// The trace of the values: the first of them ends the first step (the export of the maker writes it at the start too).
    fn trace(self, y: &[f64]) -> Chromatogram {
        let pascal = pascal_per(&self.unit);
        let factor = self.factor * pascal.unwrap_or(1.0);
        let time = |k: usize| (self.delay + (k + 1) as f64 * self.step) / 60_000.0;
        let kind = match pascal {
            Some(_) => ChromKind::Pressure,
            None if self.optical => ChromKind::Pda,
            None => ChromKind::Analog,
        };
        let read = y.iter().enumerate().map(|(k, y)| (time(k), y * factor));
        let (time, intensity) = read.filter(|p| p.1.is_finite()).unzip();
        Chromatogram {
            index: 0,
            id: self.name,
            kind,
            q1: None,
            q3: None,
            unit: pascal.map_or(self.unit, |_| "pascal".into()),
            time,
            intensity,
        }
    }
}

/// The list of the channels and whether a copy of it is short of items. Its UTF-16 copy is the one read when it is
/// whole, because the other holds the names in the code page of the computer (Japanese, Chinese).
fn channel_list(wide: &[u8], narrow: &[u8]) -> (String, bool) {
    let units: Vec<u16> = wide
        .as_chunks::<2>()
        .0
        .iter()
        .map(|c| u16::from_le_bytes(*c))
        .collect();
    let utf16 = String::from_utf16_lossy(&units);
    let other = String::from_utf8_lossy(narrow).into_owned();
    let whole = |list: &str| {
        list.split("<DII ")
            .skip(1)
            .filter(|item| item.contains("</DII>"))
            .count()
    };
    let (w, n) = (whole(&utf16), whole(&other));
    let short = !wide.is_empty() && !narrow.is_empty() && w != n;
    (if w > 0 && w >= n { utf16 } else { other }, short)
}

/// The name of a channel, with the wavelength or the detector when the name lacks it.
fn name(item: &str) -> String {
    let get = |t| tag(item, t).unwrap_or_default();
    let mut name = get("DN").to_string();
    let more = [get("ADN"), get("UDDSN")];
    if let Some(m) = more.iter().find(|m| !m.is_empty())
        && !name.contains(m)
    {
        name = format!("{name} {m}");
    }
    name.trim()
        .replace("&amp;", "&")
        .replace("&lt;", "<")
        .replace("&gt;", ">")
}

/// The values of a stream and whether they are all there; a cut or damaged one gives those before the damage.
fn read(b: &[u8]) -> (Vec<f64>, bool) {
    let Some(n) = pda::u32_at(b, 8).map(|n| n as usize) else {
        return (Vec::new(), false);
    };
    // plain values: a coded one never takes eight bytes. The length in the head may leave the values out, and a few bytes may follow them
    let said = pda::length(b, 0).unwrap_or(0).max(b.len());
    if n.checked_mul(8)
        .is_some_and(|v| v > 0 && v <= said.saturating_sub(HEAD))
    {
        let values = b.get(HEAD..).unwrap_or_default().as_chunks::<8>().0;
        let y = values.iter().take(n).map(|v| f64::from_le_bytes(*v));
        return (y.collect(), values.len() >= n);
    }
    let mut y = Vec::new();
    let whole = pda::values(b, &mut y).is_some() && pda::length(b, 0) == Some(b.len());
    (y.iter().map(|v| *v as f64).collect(), whole)
}

/// Whether the stream `b` is not the one entry `k` of `sums` was made of.
fn altered(b: &[u8], sums: &[u8], k: usize) -> bool {
    let at = SUMS + k * SUM_ENTRY;
    let said = pda::u32_at(sums, at).zip(pda::u32_at(sums, at + 8));
    said.is_some_and(|(sum, len)| len != 0 && (len as usize != b.len() || sum != pda::sum(b)))
}

impl Lss {
    /// The detectors of `ole`; what of them cannot be read goes into the warnings of `meta`.
    pub(super) fn read(ole: &Ole, meta: &mut Meta, limits: &Limits) -> Result<Lss> {
        let mut found = Lss {
            uv: Pda::read(ole, meta, limits)?,
            ..Lss::default()
        };
        let get = |n: &str| ole.read(&format!("{STORAGE}/{n}")).unwrap_or_default();
        let (list, short) = channel_list(&get("2D Data Item U"), &get("2D Data Item"));
        if short {
            meta.warnings.push(format!(
                "{STORAGE}: one of the two lists of channels is incomplete, the other is read"
            ));
        }
        let sums = get("LC Checksum V1");
        for item in list.split("<DII ").skip(1) {
            let Some(channel) = Channel::of(item) else {
                continue;
            };
            let bytes = get(&channel.stream);
            let stream = format!("{STORAGE}/{}", channel.stream);
            if bytes.is_empty() {
                // most channels of a run are empty; one past the cut of the file is lost
                found.lost += usize::from(ole.is_lost(&stream));
                continue;
            }
            limits.fits((bytes.len() as u64).saturating_mul(24))?;
            let (y, whole) = read(&bytes);
            let changed = altered(&bytes, &sums, channel.entry);
            if !whole || changed {
                found.lost += 1;
                meta.warnings.push(if whole {
                    format!("{stream} does not agree with the checksum of the file")
                } else {
                    let of = pda::u32_at(&bytes, 8).unwrap_or(0);
                    format!("{stream}: {} of {of} points read", y.len())
                });
            }
            if y.is_empty() {
                continue;
            }
            let mut t = channel.trace(&y);
            if found.signals.iter().any(|s| s.id == t.id) {
                t.id = format!("{} #{}", t.id, found.signals.len() + 1);
            }
            found.signals.push(t);
        }
        Ok(found)
    }

    /// The traces, numbered after the `first` ones of the mass spectrometer: the total of the diode array, then the signals.
    pub(super) fn traces(&self, first: usize) -> Vec<Chromatogram> {
        let uv = self.uv.as_ref().map(|p| p.trace(first));
        let all = uv.into_iter().chain(self.signals.iter().cloned());
        let mut all: Vec<Chromatogram> = all.collect();
        for (k, t) in all.iter_mut().enumerate() {
            t.index = first + k;
        }
        all
    }

    /// The trace `id`, for a reader whose own trace is the TIC.
    pub(super) fn trace(&self, id: &str) -> Option<Chromatogram> {
        self.traces(1).into_iter().find(|t| t.id == id)
    }

    pub(super) fn is_empty(&self) -> bool {
        self.uv.is_none() && self.signals.is_empty()
    }

    pub(super) fn matrix(&self) -> Option<DadData> {
        self.uv.as_ref().map(|p| p.data.clone())
    }

    /// `l` with what the detectors lost.
    pub(super) fn told(&self, l: Losses, cut: bool) -> Losses {
        let l = pda::told(l, self.uv.as_ref(), cut);
        if self.lost > 0 {
            l.with_detectors(self.lost)
        } else {
            l
        }
    }
}
