//! The build after pass 1: the layout, the arrays of the scans, the peaks (kept, or in rounds of buckets), the metadata and last the header.

use super::rounds::{Away, Place};
use super::{
    ammette, crc, round_cap, sections, slice_refusal, First, Group, Info, Output, Pass, ScanTable,
    Sec, Sect, Stats, HEADER, MEMBER_BYTES, NB,
};
use crate::error::{Error, Result};
use crate::mzidx_spill::align;
use crate::mzml::Spectrum;

/// Writes the scan rows at an offset of the index and says how long they are.
pub(crate) type RowsTo<'a> = &'a mut dyn FnMut(&mut dyn Output, u64) -> Result<u64>;

type Secs = Vec<Box<dyn Sect>>;

/// The rest of the build once pass 1 has run (`before`, which counted `table.level.len()` scans): the layout, the arrays of the scans and the peaks,
/// in rounds of buckets decoded again by `pass` when they did not fit. `rows` writes the scan rows at an offset, before the peaks are loaded, and returns their
/// length: a reader's rows are then freed instead of standing in `table.scans_json` (empty) through the build.
#[allow(clippy::too_many_arguments)]
#[allow(clippy::indexing_slicing)] // the indexes come from `sections`
pub(crate) fn build_after(
    table: &ScanTable,
    mut before: First,
    pass: &mut Pass,
    out: &mut dyn Output,
    budget: usize,
    nativo: bool,
    late_source: Option<&mut dyn FnMut() -> Result<String>>,
    rows: Option<RowsTo<'_>>,
) -> Result<Stats> {
    let n_scans = table.level.len();
    check(table, &before)?;
    if !table.hr1 && before.groups.iter().any(|g| g.f32) {
        // pass 1 guessed 32-bit MS1 peaks for a file that is not high-resolution: what it kept or spilled is rounded, so the rounds decode again
        before.keep = false;
        before.parts = None;
        before.spill = None;
        before.groups.iter_mut().for_each(Group::leave);
    }
    let (mut infos, keys) = sections::sections(table, &before.groups);
    let member = members(&infos, n_scans);
    let mut secs = tables(&infos, &before.groups);
    let scans_off = sections::layout(&mut infos);
    for s in &infos {
        if let Some(t) = s.table {
            secs[t].share(&infos[t].ids, &s.ids, s.off.clone());
        }
    }
    let out = &mut crc::Summed::new(out, &infos);
    scan_arrays(table, &infos, out)?;
    let early = rows.map(|write| write(out, scans_off)).transpose()?;

    let mut passes = 1usize;
    if before.keep {
        kept(&infos, &mut secs, &before.groups, n_scans, out)?;
    } else {
        // what the build holds whatever the round (table, member lists, per-scan arrays of the sections): `round_cap`
        let fixed = table.scans_json.len()
            + n_scans * (18 + MEMBER_BYTES)
            + infos.iter().map(|s| s.ids.len() * 33).sum::<usize>();
        let place = Place {
            infos: &infos,
            member: &member,
        };
        passes += in_rounds(&mut before, pass, (budget, fixed), &place, &mut secs, out)?;
    }
    for (s, sec) in (infos.iter().zip(secs.iter_mut())).filter(|x| own_table(x.0)) {
        sec.finish(out, &s.off)?;
    }

    let scans_len = match early {
        Some(n) => n,
        None => {
            out.write_at(scans_off, &table.scans_json)?;
            table.scans_json.len() as u64
        }
    };
    let bytes = metadata(
        table,
        (&infos, &keys),
        (scans_off, scans_len),
        nativo,
        late_source,
        out,
    )?;
    Ok(Stats {
        scans: n_scans,
        peaks: infos.iter().map(|s| s.n_peaks).sum(),
        sections: infos.len(),
        passes,
        bytes,
        missing: table.declared.saturating_sub(n_scans),
        short: 0,
        damaged: 0,
        damaged_traces: 0,
        rewidth: 0,
    })
}

/// The table has one value per scan, and pass 1 saw as many scans.
fn check(table: &ScanTable, before: &First) -> Result<()> {
    let n_scans = table.level.len();
    if table.polarity.len() != n_scans || table.rt.len() != n_scans || table.tic.len() != n_scans {
        return Err(Error::new("err.file.index").with("detail", "scan table"));
    }
    if before.visti != n_scans {
        return Err(Error::new("err.file.index").with(
            "detail",
            format!("{} spectra, {n_scans} scans", before.visti),
        ));
    }
    Ok(())
}

/// The section writes its peaks itself (`share`).
pub(super) fn own_table(s: &Info) -> bool {
    s.table.is_none()
}

/// The groups whose peaks go into the section.
fn groups_of<'a>(s: &'a Info, groups: &'a [Group]) -> impl Iterator<Item = &'a Group> {
    groups
        .iter()
        .filter(|g| own_table(s) && g.level == s.level && ammette(s.kind, g.polarity))
}

/// For each scan, the sections with a table of their own that hold it and its place there.
#[allow(clippy::indexing_slicing, clippy::cast_possible_truncation)] // the indexes come from the table, checked against `n_scans`
fn members(infos: &[Info], n_scans: usize) -> Vec<Vec<(usize, u32)>> {
    let mut member: Vec<Vec<(usize, u32)>> = vec![Vec::new(); n_scans];
    for (si, s) in infos.iter().enumerate().filter(|x| own_table(x.1)) {
        for (p, &i) in s.ids.iter().enumerate() {
            member[i].push((si, p as u32));
        }
    }
    member
}

/// The table of each section, with what pass 1 counted for it.
fn tables(infos: &[Info], groups: &[Group]) -> Secs {
    infos
        .iter()
        .map(|s| -> Box<dyn Sect> {
            let mut sec: Box<dyn Sect> = if s.f32 {
                Box::new(Sec::<f32>::new(s.ids.len()))
            } else {
                Box::new(Sec::<f64>::new(s.ids.len()))
            };
            groups_of(s, groups).for_each(|g| sec.assorbi(g));
            sec.set_narrow(s.narrow);
            sec
        })
        .collect()
}

fn f64_bytes(v: &[f64]) -> Vec<u8> {
    v.iter().flat_map(|x| x.to_le_bytes()).collect()
}

/// The arrays of the scans of each section: RT, TIC and number in the file.
#[allow(clippy::indexing_slicing)] // the indexes come from the table, checked against `n_scans`
pub(super) fn scan_arrays(table: &ScanTable, infos: &[Info], out: &mut dyn Output) -> Result<()> {
    for s in infos {
        let rt: Vec<f64> = s.ids.iter().map(|&i| table.rt[i]).collect();
        let tic: Vec<f64> = s.ids.iter().map(|&i| table.tic[i]).collect();
        let ids: Vec<u8> = s
            .ids
            .iter()
            .flat_map(|&i| (i as i64).to_le_bytes())
            .collect();
        out.write_at(s.off.rt, &f64_bytes(&rt))?;
        out.write_at(s.off.tic, &f64_bytes(&tic))?;
        out.write_at(s.off.scan_ids, &ids)?;
    }
    Ok(())
}

/// The peaks that pass 1 kept, one section after the other.
#[allow(clippy::indexing_slicing, clippy::cast_possible_truncation)] // the indexes come from the table, checked against `n_scans`
fn kept(
    infos: &[Info],
    secs: &mut Secs,
    groups: &[Group],
    n_scans: usize,
    out: &mut dyn Output,
) -> Result<()> {
    for (s, sec) in (infos.iter().zip(secs.iter_mut())).filter(|x| own_table(x.0)) {
        let da: Vec<&Group> = groups_of(s, groups).collect();
        let mut rank = vec![0u32; n_scans];
        for (p, &i) in s.ids.iter().enumerate() {
            rank[i] = p as u32;
        }
        sec.load(&da, &rank)?;
        sec.flush(out, &s.off)?;
    }
    Ok(())
}

/// The peaks in rounds of buckets, from the scratch file or decoded again by `pass`: how many times it ran.
#[allow(clippy::indexing_slicing)] // the buckets are below `NB`
fn in_rounds(
    before: &mut First,
    pass: &mut Pass,
    (budget, fixed): (usize, usize),
    place: &Place,
    secs: &mut Secs,
    out: &mut dyn Output,
) -> Result<usize> {
    let mut passes = 0;
    let (mut parts, mut spill) = (before.parts.take(), before.spill.take());
    if let (Some(p), Some(sp)) = (parts.as_mut(), spill.as_deref_mut()) {
        p.fine(sp)?;
    }
    let costs: Vec<usize> = (0..NB)
        .map(|b| secs.iter().map(|s| s.cost(b)).sum())
        .collect();
    let cost = |b: usize| costs[b];
    let round_cap = round_cap(budget, fixed, parts.is_some());
    let mut away = Away::new(spill.as_deref_mut().and_then(|s| s.rounds()));
    let round_cap = away.cap(round_cap);
    let mut lo = 0usize;
    while lo < NB {
        let (mut hi, mut used) = (lo, 0usize);
        while hi < NB && (used + cost(hi) <= round_cap || hi == lo && cost(hi) <= budget * 2) {
            used += cost(hi);
            hi += 1;
        }
        if hi == lo {
            return Err(slice_refusal(cost(lo), budget));
        }
        (hi, used) = align(parts.as_ref(), lo, hi, used, &cost);
        let lent = (away.window > 0 && used > 0)
            .then_some(())
            .and(parts.as_ref());
        if let (Some(p), Some(sp)) = (lent, spill.as_deref_mut()) {
            away.give((p, sp), (lo, hi), place, (secs, out))?;
        } else if used > 0 {
            for sec in secs.iter_mut() {
                sec.begin_round(lo, hi)?;
            }
            if let (Some(p), Some(sp)) = (parts.as_ref(), spill.as_deref_mut()) {
                place.fill((p, sp), (lo, hi), secs)?;
            } else {
                decode_again(pass, place, secs)?;
                passes += 1;
            }
            for (s, sec) in place.infos.iter().zip(secs.iter_mut()) {
                sec.flush(out, &s.off)?;
            }
        }
        lo = hi;
    }
    if let (Some(p), Some(sp)) = (parts.as_ref(), spill) {
        away.finish((p, sp), place, (secs, out))?;
    }
    Ok(passes)
}

/// Fills the round with a new decoding of the stream.
#[allow(clippy::indexing_slicing)] // the sections of `member` are those of `secs`
fn decode_again(pass: &mut Pass, place: &Place, secs: &mut Secs) -> Result<()> {
    let mut seen = 0usize;
    let mut on = |sp: Spectrum| {
        let Some(member) = place.member.get(seen) else {
            return;
        };
        for &(si, pos) in member {
            secs[si].fill(&sp, pos);
        }
        seen += 1;
    };
    pass(&mut on)
}

/// Writes the metadata after the scan rows and last the header: the bytes of the whole index.
fn metadata(
    table: &ScanTable,
    (infos, keys): (&[Info], &[(String, usize)]),
    (scans_off, scans_len): (u64, u64),
    nativo: bool,
    late_source: Option<&mut dyn FnMut() -> Result<String>>,
    out: &mut crc::Summed,
) -> Result<u64> {
    // only a file with a narrowed array, or a section that shares its peaks, needs a reader that knows of them
    let version: u32 = if infos.iter().any(|s| s.narrow != [false; 2]) {
        7
    } else if infos.iter().all(own_table) {
        5
    } else {
        6
    };
    let mut meta =
        format!("{{\"format\":\"mzidx\",\"version\":{version},\"block\":16384,\"source\":");
    match late_source {
        // the SHA-256 of the file may still be running: it is needed only here
        Some(late) => meta.push_str(&late()?),
        None => meta.push_str(&table.source_json),
    }
    meta.push_str(",\"run\":");
    meta.push_str(&table.run_json);
    meta.push_str(",\"keys\":{");
    for (i, (k, si)) in keys.iter().enumerate() {
        if i > 0 {
            meta.push(',');
        }
        meta.push_str(&format!("\"{k}\":{si}"));
    }
    meta.push_str("},\"sections\":");
    meta.push_str(&crc::sections_json(infos, out));
    meta.push('}');
    let meta_off = scans_off + scans_len;
    out.write_at(meta_off, meta.as_bytes())?;
    let total = meta_off + meta.len() as u64;
    let flags = if nativo {
        crate::idxread::READER_FLAG
    } else {
        0
    };
    let mut head = Vec::with_capacity(HEADER);
    head.extend_from_slice(b"MZIDX001");
    head.extend_from_slice(&version.to_le_bytes());
    head.extend_from_slice(&flags.to_le_bytes());
    for v in [meta_off, meta.len() as u64, scans_off, scans_len, total] {
        head.extend_from_slice(&v.to_le_bytes());
    }
    head.resize(HEADER, 0);
    out.write_at(0, &head)?;
    Ok(total)
}
