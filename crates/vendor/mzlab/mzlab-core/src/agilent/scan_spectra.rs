//! A record of `MSScan.bin` that holds several spectra: the xsd lists `SpectrumParamValues` once (it is unbounded) and a dual-mode Q-TOF writes one per kind of
//! data, so the file's records are longer than the xsd says (256 bytes where it gives 192). The layout is widened to the record size of the file.

use super::*;

/// The most spectra one record may hold (`SpectrumParamValues` is unbounded in the xsd; the files seen have one or two).
const MAX_SPECTRA: usize = 4;
/// Records that choose which spectrum of a record is read.
const SAMPLE_RECORDS: usize = 64;

impl Layout {
    /// The bytes of one `SpectrumParamValues` block (0 when the layout does not know it).
    pub(crate) fn block_len(&self) -> usize {
        self.block.map_or(0, |(a, b)| {
            self.fields[a..b].iter().map(|f| f.kind.size()).sum()
        })
    }

    /// How many spectra per record the file's own record length (`rest` bytes of records, `scans` announced when known) implies: 1 unless the xsd's one
    /// `SpectrumParamValues` block repeats (a dual-mode TOF keeps the profile and the peak list, 256 bytes where the xsd gives 192).
    pub(crate) fn spectra_of(&self, record_len: usize) -> Option<usize> {
        let blen = self.block_len();
        let extra = record_len.checked_sub(self.record_len)?;
        (blen > 0 && extra > 0 && extra % blen == 0 && extra / blen < MAX_SPECTRA)
            .then(|| 1 + extra / blen)
    }

    /// A record that holds several spectra: the xsd lists `SpectrumParamValues` once, the file repeats it (`record_len` of the file: `file_record_len`). The
    /// layout is widened to the size of the file and reads the spectrum whose points lie inside its data file, of `data_len` bytes (the peak list when
    /// both are there, a hundred times smaller than the profile of `MSProfile.bin`, which `profiles_of` then finds); the others are named in `skipped`, never guessed. A layout that does not
    /// repeat, or a file whose size the repeat does not explain, is returned as it is (`parse` names the numbers).
    pub fn with_spectra(
        self,
        bytes: &[u8],
        data_len: impl Fn(&ScanRec) -> u64,
        file_len: Option<usize>,
    ) -> Layout {
        let (Some(n), Some((a, b))) = (file_len, self.block) else {
            return self;
        };
        let Some(k) = self.spectra_of(n) else {
            return self;
        };
        let blen = self.block_len();
        let own = |r: std::ops::Range<usize>| -> Vec<(String, Kind)> {
            self.fields[r]
                .iter()
                .map(|f| (f.name.clone(), f.kind))
                .collect()
        };
        let skip = |len: usize| {
            (len > 0).then(|| {
                (
                    "SpectrumParamValues, not read".to_string(),
                    Kind::Skip(len as u16),
                )
            })
        };
        let build = |j: usize| -> Option<Layout> {
            let mut v = own(0..a);
            v.extend(skip(j * blen));
            v.extend(own(a..b));
            v.extend(skip((k - 1 - j) * blen));
            v.extend(own(b..self.fields.len()));
            Layout::new(&v, &[]).ok()
        };
        let start = data_start(bytes);
        let rows: Vec<&[u8]> = bytes
            .get(start..)
            .map(|r| r.chunks_exact(n).take(SAMPLE_RECORDS).collect())
            .unwrap_or_default();
        // records with points whose bytes lie inside the data file: the spectrum that is there
        let fits = |l: &Layout| {
            rows.iter()
                .map(|r| record(l, 0, r))
                .filter(|r| r.points > 0 && r.bytes > 0 && r.offset + r.bytes as u64 <= data_len(r))
                .count()
        };
        let mut found: Vec<(usize, usize, Layout)> = (0..k)
            .filter_map(|j| build(j).map(|l| (fits(&l), j, l)))
            .collect();
        let most = found.iter().map(|f| f.0).max().unwrap_or(0);
        // both spectra are there: the peak list, though a few of its scans can be empty
        let peaks = |l: &Layout| {
            let format = |r: &&[u8]| l.int(r, "SpectrumFormatID");
            rows.first().and_then(format) != Some(1)
        };
        let pick = found
            .iter()
            .position(|f| most > 0 && 2 * f.0 >= most && peaks(&f.2))
            .or_else(|| found.iter().position(|f| f.0 == most));
        let format = |l: &Layout| rows.first().and_then(|r| l.int(r, "SpectrumFormatID"));
        let Some((_, j, mut layout)) = pick.map(|at| found.swap_remove(at)) else {
            return self;
        };
        layout.skipped = self.skipped;
        // the profile beside a peak list: read on request, so only a third spectrum is left out
        let profile = found
            .into_iter()
            .find(|f| f.0 > 0 && format(&f.2) == Some(1));
        layout.profile = profile.map(|f| Box::new(f.2));
        if k > 1 + usize::from(layout.profile.is_some()) {
            let kind =
                format(&layout).map_or(String::new(), |f| format!(" (SpectrumFormatID {f})"));
            layout.skipped.push(format!(
                "MSScan.bin: each record holds {k} spectra (SpectrumParamValues repeated); spectrum {}{kind} is read, the others are not decoded",
                j + 1
            ));
        }
        layout
    }
}

/// Where the profile of a scan lies when the scan itself is the peak list of the maker (`Layout::with_spectra`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct ProfileAt {
    format: i32,
    offset: u64,
    bytes: u32,
    uncompressed: Option<u32>,
    points: u32,
    max_y: f64,
}

impl ProfileAt {
    /// The record of the scan with its profile in place of its peak list.
    pub(crate) fn of(&self, r: &ScanRec) -> ScanRec {
        ScanRec {
            format: self.format,
            offset: self.offset,
            bytes: self.bytes,
            uncompressed: self.uncompressed,
            points: self.points,
            max_y: self.max_y,
            ..r.clone()
        }
    }
}

/// The profile of each of the `records` (same order) in an `MSProfile.bin` of `len` bytes, `None` for a scan without one; and how many lie past its end.
/// Empty when the records hold one spectrum.
pub(crate) fn profiles_of(
    bytes: &[u8],
    layout: &Layout,
    records: &[ScanRec],
    len: u64,
) -> (Vec<Option<ProfileAt>>, usize) {
    let Some(l) = layout.profile.as_deref().filter(|_| len > 0) else {
        return (Vec::new(), 0);
    };
    let start = data_start(bytes);
    let mut cut = 0;
    let found = records.iter().map(|r| {
        let at = r.ordinal.checked_mul(l.record_len)?.checked_add(start)?;
        let p = record(l, r.ordinal, bytes.get(at..at.checked_add(l.record_len)?)?);
        if p.points == 0 || p.bytes == 0 {
            return None;
        }
        let end = p.offset.checked_add(u64::from(p.bytes));
        if end.is_none_or(|e| e > len) {
            cut += 1;
            return None;
        }
        Some(ProfileAt {
            format: p.format,
            offset: p.offset,
            bytes: p.bytes,
            uncompressed: p.uncompressed,
            points: p.points,
            max_y: p.max_y,
        })
    });
    let found = found.collect();
    (found, cut)
}

/// Where the records of `MSScan.bin` begin.
fn data_start(bytes: &[u8]) -> usize {
    bytes
        .get(DATA_OFFSET_AT..DATA_OFFSET_AT + 4)
        .map(|x| i32::from_le_bytes([x[0], x[1], x[2], x[3]]))
        .and_then(|s| usize::try_from(s).ok())
        .unwrap_or(HEADER_LEN)
}
