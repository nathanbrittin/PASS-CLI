//! The first window on an mzML, from its prepared scan table (`upload::prepare`, `scans_json`) and before its index: a survey scan of the
//! provisional TIC and, in a file whose MS2 are tied to their surveys (DDA, or DIA windows cycled under each one), the products of that scan.
//! Only the byte range of the scan asked is read and decoded. The table is the one the index keeps, so the parent of a product and the
//! acquisition kind are the ones of the open file. Anything this path cannot say exactly as the index would gives `None`: the index answers.

use super::{fragmentation, nearest_rows, packet_with, Product};
use crate::acquisition;
use crate::idxread::{ReadAt, Scan};
use crate::mzml::{self, Item, Spectrum};
use crate::readers::ScanEntry;
use crate::source::Scansioni;
use crate::spechead::tags;
use crate::{Error, Result};

/// Bytes of the longest table read here. A caller that copies the table checks it first.
pub const MAX_TABLE: usize = 32 << 20;
const MAX_SPAN: u64 = 4 << 20;
const MAX_POINTS: usize = 250_000;

/// The scan table of one mzML of `size` bytes, kept to answer the scans asked while its index is built.
pub struct Table {
    size: u64,
    scans: Vec<Scan>,
    /// the MS2 of the file belong to its surveys: the page shows them together
    tied: bool,
}

impl Table {
    /// Reads `rows` (`scans_json`); `None` when it is longer than `MAX_TABLE` or holds a row that is not a scan.
    pub fn new(size: u64, rows: &[u8]) -> Option<Table> {
        if rows.len() > MAX_TABLE {
            return None;
        }
        Self::whole(size, rows)
    }

    /// [`Table::new`] of a table of any length, for a caller that keeps no copy of it.
    pub fn whole(size: u64, rows: &[u8]) -> Option<Table> {
        let scans = crate::scanrow::scans_of(rows, false).ok()?;
        let (one, more): (Vec<&Scan>, Vec<&Scan>) = scans
            .iter()
            .filter(|s| s.level > 0)
            .partition(|s| s.level == 1);
        let (why, dda) = acquisition::of_file(&one, &more);
        let dia = matches!(why, Some(("DIA", _))) && acquisition::tied(&more);
        Some(Table {
            size,
            tied: dda || dia,
            scans,
        })
    }

    /// The survey the page shows for the time `rt` (`early_scan::nearest`).
    pub fn nearest(&self, rt: f64) -> Option<usize> {
        let rows: Vec<_> = self.scans.iter().map(|s| (s.rt, s.level)).collect();
        nearest_rows(&rows, rt)
    }

    /// Survey `k` as `early_scan/1`.
    pub fn scan(&self, read: &mut impl ReadAt, k: usize) -> Option<Vec<u8>> {
        self.scans.get(k).filter(|s| s.level == 1)?;
        self.read(read, k, None)
    }

    /// Scan `k` of any level as `early_scan/1`, whatever its size: what `scan` leaves to the index is read by its offsets, as the index route reads it.
    pub fn row(&self, read: &mut impl ReadAt, k: usize) -> Result<Vec<u8>> {
        let r = self
            .scans
            .get(k)
            .ok_or_else(|| Error::new("err.scan.outside"))?;
        if let Some(b) = self.read(read, k, None) {
            return Ok(b);
        }
        let (mz, y) = read.spettro(r)?;
        let id = tags::unescape(&r.native, true).to_string();
        let s = Spectrum {
            id: id.clone(),
            rt: r.rt,
            level: r.level,
            polarity: r.polarity,
            profile: r.profile,
            mz,
            intensity: y.iter().map(|&v| v as f32).collect(),
            wide: Some(y),
            ..Default::default()
        };
        let entry = ScanEntry {
            id,
            rt: r.rt,
            livello: r.level,
            polarita: r.polarity,
            tic: r.tic,
            base_peak: None,
            filtro: r.filter.clone(),
            precursore: r.precursor,
            position: None,
        };
        Ok(super::bytes_of(&entry, k, self.scans.len(), &s))
    }

    /// The first MS2 of survey `parent`, or its MS2 number `k`, as `early_scan/1`.
    pub fn child(
        &self,
        read: &mut impl ReadAt,
        parent: usize,
        k: Option<usize>,
    ) -> Option<Vec<u8>> {
        let survey = self
            .scans
            .get(parent)
            .filter(|s| self.tied && s.level == 1)?;
        let mine = |s: &Scan| {
            s.level == 2 && s.parent == Some(parent as i64) && s.polarity == survey.polarity
        };
        let k = match k {
            Some(k) => k,
            None => parent + self.scans[parent..].iter().position(mine)?,
        };
        let s = self.scans.get(k).filter(|s| k > parent && mine(s))?;
        let product = Product {
            parent,
            source: "table",
            // as `/api/scan`: the centre of the window where the file names no ion
            prec: s
                .precursor
                .filter(|p| *p > 0.0)
                .or(s.iso.map(|(lo, hi)| (lo + hi) / 2.0))
                .filter(|p| *p > 0.0)?,
            isolation: s.iso.filter(|(lo, hi)| 0.0 < *lo && lo < hi),
        };
        self.read(read, k, Some(product))
    }

    fn read(&self, read: &mut impl ReadAt, k: usize, product: Option<Product>) -> Option<Vec<u8>> {
        let r = &self.scans[k];
        let len = r.end.checked_sub(r.start)?;
        if r.end > self.size || !(1..=MAX_SPAN).contains(&len) {
            return None;
        }
        modern(read, r.start)?;
        let mut bytes = vec![0; len as usize];
        read.read_at(r.start, &mut bytes).ok()?;
        let s = decoded(&bytes)?;
        drop(bytes);
        if s.level != r.level
            || s.rt != r.rt
            || s.polarity != r.polarity
            || s.profile != r.profile
            || tags::unescape(&r.native, true) != s.id
        {
            return None;
        }
        let entry = ScanEntry {
            id: s.id.clone(),
            rt: s.rt,
            livello: s.level,
            polarita: s.polarity,
            tic: r.tic,
            base_peak: None,
            filtro: r.filter.clone(),
            precursore: s.precursor,
            position: None,
        };
        let table = product.is_some();
        Some(packet_with(&entry, k, self.scans.len(), &s, product, |o| {
            if !table {
                return fragmentation(o, &entry.filtro);
            }
            o.raw(",\"act\":");
            match &r.act {
                Some(a) => o.str(a),
                None => o.raw("null"),
            };
            // the energy of a Thermo scan is normalized, as `run.nce` says from the same id format
            let nce = r.native.starts_with("controllerType=");
            o.raw(",\"ce\":")
                .opt(r.collision_energy)
                .raw(",\"nce\":")
                .raw(if nce { "true" } else { "false" });
        }))
    }
}

/// A standalone fragment cannot tell the decoder to byte-swap the arrays of a pre-1.0 draft.
fn modern(read: &mut impl ReadAt, start: u64) -> Option<()> {
    let mut prefix = vec![0; start.min(4096) as usize];
    read.read_at(0, &mut prefix).ok()?;
    // the cut can fall inside a character: the text before it is enough
    let text = match std::str::from_utf8(&prefix) {
        Ok(t) => t,
        Err(e) => std::str::from_utf8(&prefix[..e.valid_up_to()]).ok()?,
    };
    for item in tags::items(text) {
        if let tags::Item::Tag(t) = item {
            match t.name {
                "indexedmzML" => continue,
                "mzML" => {
                    return t
                        .get("version")
                        .is_none_or(|v| v.trim().starts_with("1."))
                        .then_some(())
                }
                _ => return None,
            }
        }
    }
    None
}

/// The one spectrum of `bytes`, whole and undamaged.
fn decoded(bytes: &[u8]) -> Option<Spectrum> {
    let n = point_count(bytes)?;
    let mut spectrum = None;
    let losses = mzml::parse_counted(bytes, |item| {
        if let Item::Spectrum(s) = item {
            spectrum = Some(s);
        }
    })
    .ok()?;
    spectrum.filter(|s| losses.damaged() == 0 && s.mz.len() == n && s.intensity.len() == n)
}

/// Bound zlib output before the core decoder runs. Accept one complete, self-contained spectrum only.
fn point_count(bytes: &[u8]) -> Option<usize> {
    // Limit tag and attribute allocations even if the purported binary data are really markup.
    if bytes.iter().filter(|&&b| b == b'<').take(513).count() > 512
        || bytes.iter().filter(|&&b| b == b'=').take(4097).count() > 4096
    {
        return None;
    }
    let mut tags = tags::items(std::str::from_utf8(bytes).ok()?);
    let tags::Item::Tag(first) = tags.next()? else {
        return None;
    };
    if first.name != "spectrum" || first.kind != tags::Kind::Open {
        return None;
    }
    let n: usize = first.get("defaultArrayLength")?.parse().ok()?;
    if !(1..=MAX_POINTS).contains(&n) {
        return None;
    }
    let (mut arrays, mut closed) = (0, false);
    for item in tags {
        let tags::Item::Tag(tag) = item else { continue };
        // a damaged tag: the whole read answers, with its warning
        if closed || tag.broken {
            return None;
        }
        match tag.name {
            "spectrum" if tag.kind == tags::Kind::Close => closed = true,
            "spectrum"
            | "chromatogram"
            | "spectrumList"
            | "chromatogramList"
            | "mzML"
            | "paramGroupRef"
            | "referenceableParamGroupRef" => return None,
            "binaryDataArray" if tag.kind != tags::Kind::Close => arrays += 1,
            _ => {}
        }
    }
    (closed && (2..=4).contains(&arrays)).then_some(n)
}

#[cfg(test)]
#[path = "mzml_tests.rs"]
mod tests;
