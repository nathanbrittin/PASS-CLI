//! The CRC-32 of every array of a section (`sections[i].crc32` of the meta, docs/agenti/rust-mzidx.md): an `Output` that hashes the bytes
//! written into each array while they arrive in order, and the JSON of the sections. An array written out of order gets no sum, so the
//! section is written without `crc32` (a reader checks only what it finds).

use super::{Info, Output, BLOCK};
use crate::error::Result;
use flate2::Crc;

/// The spans of a section: its ten arrays and `before`.
const EACH: usize = 11;

struct Span {
    start: u64,
    end: u64,
    next: u64,
    crc: Crc,
    ok: bool,
}

/// `out`, plus the sums of the ten arrays of each section (`NAMES` order of idxread.rs) and of the counts of one that shares its peaks (`share`).
pub(super) struct Summed<'a> {
    out: &'a mut dyn Output,
    spans: Vec<(usize, Span)>, // (section * EACH + array, span), by start then end
}

impl<'a> Summed<'a> {
    pub(super) fn new(out: &'a mut dyn Output, infos: &[Info]) -> Self {
        let mut spans = Vec::new();
        for (si, s) in infos.iter().enumerate() {
            let (n, np, w) = (s.ids.len() as u64, s.n_peaks, if s.f32 { 4 } else { 8 });
            let o = &s.off;
            let [mz_w, it_w] = s.stored_sizes();
            // the peaks of a section that shares them are summed with their table
            let (own, blocks) = match s.table.and_then(|t| infos.get(t)) {
                Some(t) => (0, t.n_peaks.div_ceil(BLOCK)),
                None => (np, 0),
            };
            let arrays = [
                (o.rt, 8 * n),
                (o.tic, 8 * n),
                (o.scan_ids, 8 * n),
                (o.sumint, 8 * n),
                (o.bp_mz, 8 * n),
                (o.bp_inten, 8 * n),
                (o.fence, w * np.div_ceil(BLOCK)),
                (o.mz, mz_w * own),
                (o.inten, it_w * own),
                (o.pos, 4 * own),
                (o.before, 8 * blocks),
            ];
            for (k, (start, len)) in arrays.into_iter().enumerate() {
                let crc = Crc::new();
                spans.push((
                    si * EACH + k,
                    Span {
                        start,
                        end: start + len,
                        next: start,
                        crc,
                        ok: true,
                    },
                ));
            }
        }
        crate::sortc::slice_by_key(&mut spans, |x| (x.1.start, x.1.end));
        Summed { out, spans }
    }

    /// The sums of section `si`, when each of its arrays was written whole and in order.
    fn sums(&self, si: usize) -> Option<[u32; EACH]> {
        let mut c = [0u32; EACH];
        for (id, s) in self.spans.iter().filter(|(id, _)| id / EACH == si) {
            if !s.ok || s.next != s.end {
                return None;
            }
            *c.get_mut(id % EACH)? = s.crc.sum();
        }
        Some(c)
    }
}

impl Output for Summed<'_> {
    fn write_at(&mut self, offset: u64, data: &[u8]) -> Result<()> {
        // the last span starting at or before `offset` (among equal starts the longest: an empty array shares its start with the next one)
        let i = self.spans.partition_point(|(_, s)| s.start <= offset);
        if let Some((_, s)) = i.checked_sub(1).and_then(|i| self.spans.get_mut(i))
            && !data.is_empty()
            && offset < s.end
        {
            if offset == s.next && offset + data.len() as u64 <= s.end {
                s.crc.update(data);
                s.next += data.len() as u64;
            } else {
                s.ok = false;
            }
        }
        self.out.write_at(offset, data)
    }
}

/// The `sections` array of the meta.
pub(super) fn sections_json(infos: &[Info], sums: &Summed) -> String {
    let mut j = String::from("[");
    for (i, s) in infos.iter().enumerate() {
        if i > 0 {
            j.push(',');
        }
        let o = &s.off;
        j.push_str(&format!(
            "{{\"level\":{},\"dtype\":\"{}\",\"n_scans\":{},\"n_peaks\":{},\"n_fence\":{},\"off\":{{\"rt\":{},\"tic\":{},\"scan_ids\":{},\"sumint\":{},\"bp_mz\":{},\"bp_inten\":{},\"fence\":{},\"mz\":{},\"inten\":{},\"pos\":{}}}",
            s.level,
            if s.f32 { "<f4" } else { "<f8" },
            s.ids.len(),
            s.n_peaks,
            s.n_peaks.div_ceil(BLOCK),
            o.rt, o.tic, o.scan_ids, o.sumint, o.bp_mz, o.bp_inten, o.fence, o.mz, o.inten, o.pos
        ));
        // the sums of the peaks are those of the table they are in
        let own = sums.sums(i);
        let whole = s.table.map_or(own, |t| sums.sums(t));
        let c = own.zip(whole).map(|(mut c, t)| {
            c.iter_mut()
                .zip(t)
                .skip(7)
                .take(3)
                .for_each(|(c, t)| *c = t);
            c
        });
        if let Some(c) = c {
            let names = crate::idxread::NAMES
                .iter()
                .zip(c)
                .map(|(n, v)| format!("\"{n}\":{v}"));
            j.push_str(&format!(
                ",\"crc32\":{{{}}}",
                names.collect::<Vec<_>>().join(",")
            ));
        }
        let narrow: Vec<&str> = (["\"mz\"", "\"inten\""].into_iter().zip(s.narrow))
            .filter_map(|(name, n)| n.then_some(name))
            .collect();
        if !narrow.is_empty() {
            j.push_str(&format!(",\"narrow\":[{}]", narrow.join(",")));
        }
        if let Some(t) = s.table {
            let sum = c.map_or(String::new(), |c| format!(",\"crc32\":{}", c[10]));
            j.push_str(&format!(
                ",\"shared\":{{\"table\":{t},\"before\":{}{sum}}}",
                o.before
            ));
        }
        j.push('}');
    }
    j.push(']');
    j
}
