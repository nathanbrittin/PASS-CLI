//! The sections of an index and where their arrays go in the file (as the reference builder, `mzlab/reader/mzidx.py`).

use super::{ammette, share, Group, Info, Offsets, ScanTable, ALIGN, BLOCK, HEADER};

/// The groups of scans (level x polarity), those with the same members in one section, and the section of each key.
#[allow(clippy::indexing_slicing)] // the indexes come from the table, checked against its scans
pub(super) fn sections(table: &ScanTable, groups: &[Group]) -> (Vec<Info>, Vec<(String, usize)>) {
    let n_scans = table.level.len();
    // the levels present, ascending: a presence table instead of sorting a copy of the level of every scan (no sort routine for bytes in the module)
    let mut seen = [false; 256];
    table
        .level
        .iter()
        .for_each(|&l| seen[usize::from(l)] = true);
    let levels: Vec<u8> = (0..=u8::MAX).filter(|&l| seen[usize::from(l)]).collect();
    let mut infos: Vec<Info> = Vec::new();
    let mut keys: Vec<(String, usize)> = Vec::new();
    for &level in &levels {
        for (kind, (pol, name)) in [
            (0u8, (None, "all")),
            (1, (Some(1i8), "+")),
            (2, (Some(-1i8), "-")),
        ] {
            let ids: Vec<usize> = (0..n_scans)
                .filter(|&i| {
                    table.level[i] == level
                        && pol.is_none_or(|p| table.polarity[i] == p || table.polarity[i] == 0)
                })
                .collect();
            let si = match infos.iter().position(|s| s.level == level && s.ids == ids) {
                Some(si) => si,
                None => {
                    let count = |kind| {
                        let of = |g: &&Group| g.level == level && ammette(kind, g.polarity);
                        groups.iter().filter(of).map(|g| g.n).sum()
                    };
                    let n_peaks = count(kind);
                    let narrow = [0, 1].map(|c| {
                        let of = |g: &&Group| g.level == level && ammette(kind, g.polarity);
                        n_peaks > 0 && groups.iter().filter(of).all(|g| g.exact[c])
                    });
                    // the section of all the scans of the level is made first
                    let whole = (infos.iter()).position(|s| s.level == level && s.kind == 0);
                    let source = whole.filter(|_| share::shares(n_peaks, count(0)));
                    infos.push(Info {
                        level,
                        kind,
                        ids,
                        f32: level == 1 && table.hr1,
                        n_peaks,
                        off: Offsets::default(),
                        // a section that shares its peaks reads them as the table stores them
                        narrow: source.map_or(narrow, |t| infos[t].narrow),
                        table: source,
                    });
                    infos.len() - 1
                }
            };
            keys.push((format!("{level}/{name}"), si));
        }
    }
    (infos, keys)
}

pub(super) fn pad(n: u64) -> u64 {
    (ALIGN - n % ALIGN) % ALIGN
}

/// Gives each array its place; the end of the last one, where the scan rows go.
#[allow(clippy::indexing_slicing)] // `table` is a section made before
pub(super) fn layout(infos: &mut [Info]) -> u64 {
    let mut pos = HEADER as u64;
    for si in 0..infos.len() {
        let whole = infos[si]
            .table
            .map(|t| (infos[t].off.clone(), infos[t].n_peaks));
        let s = &mut infos[si];
        let n = s.ids.len() as u64;
        let isz = if s.f32 { 4 } else { 8 };
        let [mz_sz, it_sz] = s.stored_sizes();
        let nf = s.n_peaks.div_ceil(BLOCK);
        let mut at = |size: u64| {
            pos += pad(pos);
            let o = pos;
            pos += size;
            o
        };
        s.off = Offsets {
            rt: at(8 * n),
            tic: at(8 * n),
            scan_ids: at(8 * n),
            sumint: at(8 * n),
            bp_mz: at(8 * n),
            bp_inten: at(8 * n),
            fence: at(isz * nf),
            ..Offsets::default()
        };
        if let Some((o, peaks)) = whole {
            (s.off.mz, s.off.inten, s.off.pos) = (o.mz, o.inten, o.pos);
            s.off.before = at(8 * peaks.div_ceil(BLOCK));
        } else {
            s.off.mz = at(mz_sz * s.n_peaks);
            s.off.inten = at(it_sz * s.n_peaks);
            s.off.pos = at(4 * s.n_peaks);
        }
    }
    pos + pad(pos)
}
