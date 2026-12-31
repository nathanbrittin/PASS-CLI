//! The files of format version 17 (LCQ, Xcalibur 1.x): [`read`] gives the same [`ScanHead`] as the later versions, from another container.
//!
//! In file order: the header (1356 bytes, as in every version), the summary of the run (`SampleInfo`, as in every version) and four file names, the row of the
//! sequence up to its path, the date and the labels without any address, the method, the scan data, the scan index, the instrument log. There is one
//! run and no stream of scan events or trailers: a row of the index is 288 bytes and holds all that a later file spreads over three streams.
//!
//! The row, by byte: `f64` TIC (0), `f32` m/z range (8, 12), `u32` scan number (16), `u32` start time in 0.1 ms (24), `u32` base intensity (32), `f32`
//! base m/z (36), `f32` injection time in ms (40), kind of scan (44), segment (46) and event (47) from 1, flags (52: 0x10 peaks, 0x40 profile; 53: bit 0
//! positive), charge that a zoom scan found for the next one (76), `u32` MS level (84), then ten `f32` each of precursor (88), energy (128), activation Q
//! (168) and isolation width (208), and the `u32` place (280) and size (284) of the record. Places past the level hold old values. The records are those of
//! `scan_legacy`. Checked against msconvert on a public run of 2175 scans, every spectrum, and on copies of it with one byte of a row changed.

use std::io::{Read, Seek};

use super::head::ScanHead;
use super::*;
use crate::generic_data::GenericDataDescriptor;
use crate::raw_file_info::RawFileInfoPreamble;
use crate::scan_event::{FractionCollector, Reaction, ScanEvent, ScanEventPreamble};
use crate::types::GenericType;

/// The format version of these files.
pub(super) const VERSION: u32 = 17;

/// Bytes of a row of the index.
const ROW: usize = 288;

/// The steps of an MSn scan a row has room for.
const STEPS: usize = 10;

/// A code no enumeration of the event preamble names.
const NO_CODE: u8 = 0xff;

fn u32_at(row: &[u8], at: usize) -> u32 {
    crate::bytes::read_u32_le(row, at).unwrap_or(0)
}

fn f32_at(row: &[u8], at: usize) -> f64 {
    f64::from(f32::from_bits(u32_at(row, at)))
}

/// Whether the row says its record is a profile.
fn is_profile(row: &[u8]) -> bool {
    row[52] & 0x50 == 0x40
}

fn level(row: &[u8]) -> u32 {
    u32_at(row, 84)
}

/// The scan type of the event preamble for the kind of a row: 1 to 3 are the scans of the method, 10 and more those that depend on another one.
fn scan_type(kind: u8, level: u32) -> u8 {
    match kind {
        1 | 10 | 11 | 12 | 14 => 0,
        3 | 15 | 16 => 1,
        2 if level < 2 => 2,
        2 => 3,
        _ => NO_CODE,
    }
}

fn index_entry(row: &[u8], k: usize) -> ScanIndexEntry {
    let mut tic = [0u8; 8];
    tic.copy_from_slice(&row[..8]);
    ScanIndexEntry {
        index: k as u32,
        scan_event: u16::from(row[47].saturating_sub(1)),
        scan_segment: u16::from(row[46].saturating_sub(1)),
        packet_type: if is_profile(row) {
            crate::scan_legacy::PROFILE
        } else {
            crate::scan_legacy::PACKET_TYPES[1]
        },
        data_size: u32_at(row, 284),
        start_time: f64::from(u32_at(row, 24)) / 600_000.0,
        total_current: f64::from_le_bytes(tic),
        base_intensity: f64::from(u32_at(row, 32)),
        base_mz: f32_at(row, 36),
        low_mz: f32_at(row, 8),
        high_mz: f32_at(row, 12),
        offset: u64::from(u32_at(row, 280)),
    }
}

/// The event of a row, in the preamble of the short layout (`ScanEventPreamble`, 32 bytes); a byte the row says nothing about has no code.
fn event(row: &[u8]) -> ScanEvent {
    let level = level(row);
    let mut bytes = vec![NO_CODE; 32];
    bytes[4] = row[53] & 1;
    bytes[5] = u8::from(is_profile(row));
    bytes[6] = u8::try_from(level).unwrap_or(NO_CODE);
    bytes[7] = scan_type(row[44], level);
    bytes[10] = u8::from(row[44] > 9);
    bytes[24] = if level > 1 { 4 } else { 0 };
    let steps = (level.saturating_sub(1) as usize).min(STEPS);
    ScanEvent {
        preamble: ScanEventPreamble { bytes },
        reactions: (0..steps)
            .map(|i| Reaction {
                precursor_mz: f32_at(row, 88 + 4 * i),
                unknown_double: f32_at(row, 208 + 4 * i),
                energy: f32_at(row, 128 + 4 * i),
                // collisions in the trap, the only activation of an LCQ (`Reaction::activation`)
                unknown_long1: 1,
                unknown_long2: 0,
            })
            .collect(),
        fraction_collectors: vec![FractionCollector {
            low_mz: f32_at(row, 8),
            high_mz: f32_at(row, 12),
        }],
        coefficients: Vec::new(),
        voltages: Vec::new(),
    }
}

/// The per-scan parameters a later file keeps in its trailer, `rows` being whole rows: injection time, and the charge that the zoom scan before found.
fn parameters(rows: &[u8]) -> GenericRecordStream {
    let field = |field_type, label: &str| GenericDataDescriptor {
        field_type,
        length: 0,
        label: label.into(),
    };
    let header = GenericDataHeader {
        fields: vec![
            field(GenericType::Float32, "Ion Injection Time (ms):"),
            field(GenericType::Int32, "Charge State:"),
        ],
    };
    let mut records = Vec::with_capacity(rows.len() / ROW * 8);
    let mut before = 0;
    for row in rows.chunks_exact(ROW) {
        records.extend(&row[40..44]);
        let charge = if level(row) > 1 { before } else { 0 };
        records.extend(i32::from(charge).to_le_bytes());
        before = row[76];
    }
    GenericRecordStream::in_memory(&header, records)
}

/// The row of the sequence: as in the later versions, with nothing after the path.
fn sequence_row<R: Read + Seek>(r: &mut BinaryReader<R>) -> Result<SeqRow> {
    let injection = SeqRow::read_injection(r)?;
    let mut text = || r.read_pascal_string();
    let (unk_a, unk_b) = (text()?, text()?);
    let (id, comment) = (text()?, text()?);
    let user_labels = (0..5).map(|_| text()).collect::<Result<_>>()?;
    Ok(SeqRow {
        id,
        comment,
        user_labels,
        inst_method: text()?,
        proc_method: text()?,
        file_name: text()?,
        path: text()?,
        vial: injection.0.vial.clone(),
        injection: injection.0,
        unknown_numbers: injection.1,
        unknown_texts: vec![("unk_a", unk_a), ("unk_b", unk_b)],
    })
}

/// The date and the labels; the addresses are the ones of the summary of the run, at `own_addr`.
fn file_info<R: Read + Seek>(r: &mut BinaryReader<R>, data_addr: u64, own_addr: u64) -> Result<RawFileInfo> {
    let method_file_present = r.read_u32()? != 0;
    let mut date = [0u16; 8];
    for d in &mut date {
        *d = r.read_u16()?;
    }
    let [year, month, day_of_week, day, hour, minute, second, millisecond] = date;
    let mut texts = (0..6).map(|_| r.read_pascal_string()).collect::<Result<Vec<_>>>()?;
    Ok(RawFileInfo {
        preamble: RawFileInfoPreamble {
            method_file_present,
            year,
            month,
            day_of_week,
            day,
            hour,
            minute,
            second,
            millisecond,
            controller_count: 1,
            data_addr,
            run_header_addr: own_addr,
            run_header_addrs: vec![own_addr],
            devices: vec![(0, 1)],
            run_header_addr_2: 0,
        },
        computer_name: texts.pop().unwrap_or_default(),
        label_headings: texts,
    })
}

/// Steps 2 to 8 of `open` for a file of this version, `r` being after its header.
pub(super) fn read<R: Read + Seek>(r: &mut BinaryReader<R>, header: FileHeader, mut file_len: u64) -> Result<ScanHead> {
    let own_addr = r.position();
    let blank = super::blank::zeros_from(r)?;
    r.seek_to(own_addr)?;
    let mut stop = |r: &mut BinaryReader<R>, last: u64| {
        if let Some(end) = blank.filter(|&end| end <= last) {
            r.stop_at(end);
            file_len = end;
        }
        file_len
    };
    let len = stop(r, own_addr + SampleInfo::SIZE as u64);
    let stage = |name: &'static str, e: Error| robust::stage_error(name, VERSION, len, e);
    let sample_info = SampleInfo::read(r).map_err(|e| stage("RunHeader", e))?;
    let file_names = (0..4)
        .map(|_| r.read_pascal_string())
        .collect::<Result<Vec<_>>>()
        .map_err(|e| stage("RunHeader", e))?;
    let run_header_end = r.position();
    let seq_row = sequence_row(r).map_err(|e| stage("SeqRow", e))?;
    let data_addr = u64::from(sample_info.data_addr_32);
    let raw_file_info = file_info(r, data_addr, own_addr).map_err(|e| stage("RawFileInfo", e))?;
    let run_header = RunHeader {
        ntrailer: 0,
        nparams: 0,
        nsegs: 1,
        filter_decimals: 2,
        scan_index_addr: u64::from(sample_info.scan_index_addr_32),
        data_addr,
        inst_log_addr: u64::from(sample_info.inst_log_addr_32),
        error_log_addr: u64::from(sample_info.error_log_addr_32),
        unk_addr: 0,
        scan_trailer_addr: 0,
        scan_params_addr: 0,
        own_addr,
        sample_info,
        file_names,
    };
    let declared_scans = compute_num_scans(
        run_header.sample_info.first_scan_number,
        run_header.sample_info.last_scan_number,
    );
    if declared_scans == 0 {
        return Err(Error::NoRun {
            reason: "the run header declares no scan",
            file_len: len,
        });
    }

    let at = run_header.scan_index_addr;
    // the last row is blank: the copy was not written to its end
    let last = at.saturating_add(u64::from(declared_scans - 1) * ROW as u64);
    let file_len = stop(r, last);
    cut_check("ScanIndex", at, file_len, ROW as u64, declared_scans)?;
    r.seek_to(at)?;
    let on_disk = (r.remaining()? / ROW as u64).min(u64::from(declared_scans)) as usize;
    let mut rows = r.read_bytes(on_disk * ROW)?;
    let mut scan_index: Vec<ScanIndexEntry> = rows
        .chunks_exact(ROW)
        .enumerate()
        .map(|(k, row)| index_entry(row, k))
        .collect();
    let mut warnings = Vec::new();
    if on_disk < declared_scans as usize {
        scan_index.truncate(robust::ordered_prefix(&scan_index));
        warnings.push(Warning::Truncated {
            file_len,
            cut_at: at + (on_disk * ROW) as u64,
            scans_declared: declared_scans,
            scans_readable: scan_index.len() as u32,
        });
    }
    let scan_format = crate::scan_format::ScanDataFormat::FixedPointV50;
    let streams = [at, run_header.inst_log_addr, run_header.error_log_addr];
    let damaged = super::head::drop_lost(
        &mut scan_index,
        &mut warnings,
        (scan_format, data_addr, at),
        &streams,
        file_len,
    )?;
    rows.truncate(scan_index.len() * ROW);
    let mut scan_events = ScanEventTable::with_capacity(scan_index.len());
    rows.chunks_exact(ROW).for_each(|row| scan_events.push(event(row)));
    Ok(ScanHead {
        warnings,
        header,
        seq_row,
        as_info: AsInfo {
            preamble: Vec::new(),
            text: String::new(),
        },
        raw_file_info,
        run_header,
        run_header_end,
        num_scans: scan_index.len() as u32,
        declared_events: declared_scans,
        declared_scans,
        scan_index,
        damaged,
        data_addr,
        flat_peaks: false,
        scan_format,
        scan_events,
        method_events: false,
        row_parameters: Some(parameters(&rows)),
        end_pos: r.position(),
        copy_end: r.stop,
    })
}
