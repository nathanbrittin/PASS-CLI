//! The part of a `.raw` that says what each scan is without reading any scan data or trailer: header, run header, scan index and scan events
//! ([`RawFileReader::scan_head`]). [`RawFileReader::open`] starts with it and reads the rest (logs, trailer schema, model, SRM tables) after;
//! a caller that only wants the declared TIC of each scan stops here.
use std::io::{Read, Seek};

use super::*;

/// What [`read`] gives: the structures in file order up to the scan events, as `open` keeps them ([`RawFileReader::scan_head`]).
pub struct ScanHead {
    pub(super) warnings: Vec<Warning>,
    pub(super) header: FileHeader,
    pub(super) seq_row: SeqRow,
    pub(super) as_info: AsInfo,
    pub(super) raw_file_info: RawFileInfo,
    pub(super) run_header: RunHeader,
    pub(super) run_header_end: u64,
    pub(super) scan_index: Vec<ScanIndexEntry>,
    pub(super) damaged: Vec<u32>,
    pub(super) num_scans: u32,
    pub(super) declared_scans: u32,
    pub(super) data_addr: u64,
    pub(super) flat_peaks: bool,
    pub(super) scan_format: crate::scan_format::ScanDataFormat,
    pub(super) scan_events: ScanEventTable,
    pub(super) declared_events: u32,
    /// The events are the ones of the method (`templates`), not written scan by scan.
    pub(super) method_events: bool,
    /// The per-scan parameters, when the scan index holds them (`first`); else `open` reads the trailer.
    pub(super) row_parameters: Option<GenericRecordStream>,
    /// Where the reading stopped: [`RawFileReader::from_head`] goes on from there, as `open` does.
    pub(super) end_pos: u64,
    /// Where a copy that was not written to its end stops (`blank`).
    pub(super) copy_end: Option<u64>,
}

/// The detail of the warning for a second MS controller: its run header is sound.
pub(super) const SECOND_MS: &str = "a second MS controller; only the first MS controller is read";

/// The detail of the warning for an MS run without scans in a file that has other traces.
const NO_SCAN: &str = "the MS run header declares no scan; only the traces of the other detectors are read";

/// A run header with samples and no scan events.
fn has_samples(rh: &RunHeader) -> bool {
    let info = &rh.sample_info;
    rh.ntrailer == 0 && info.last_scan_number >= info.first_scan_number
}

pub(super) fn is_analog_run_header(rh: &RunHeader) -> bool {
    let info = &rh.sample_info;
    if !has_samples(rh) {
        return false;
    }
    let n = u64::from(info.last_scan_number) - u64::from(info.first_scan_number) + 1;
    rh.data_addr.checked_add(8 * n) == Some(rh.own_addr) || rh.data_addr.checked_add(16 * n) == Some(rh.own_addr)
}

/// Steps 1 to 8 of `open`: same reads, same errors and warnings. A version no real file verified is read with the nearest layout; when that guess fails
/// on a structure or on a check, the file is refused with the number and the failed check (`Error::VersionGuess`).
pub(super) fn read<R: Read + Seek>(r: &mut BinaryReader<R>) -> Result<ScanHead> {
    match read_layout(r) {
        Err(
            e @ (Error::Io(_)
            | Error::BadMagic(_)
            | Error::BadSignature(_)
            | Error::UnsupportedVersion(_)
            | Error::VersionGuess { .. }),
        ) => Err(e),
        Err(e) => match super::guess::guessed(r) {
            Some((found, read_as)) => Err(Error::VersionGuess {
                found,
                read_as,
                check: e.to_string(),
            }),
            None => Err(e),
        },
        ok => ok,
    }
}

fn read_layout<R: Read + Seek>(r: &mut BinaryReader<R>) -> Result<ScanHead> {
    let mut file_len = r.length()?;
    let mut warnings: Vec<Warning> = Vec::new();

    // 1. FileHeader
    let header = FileHeader::read(r).map_err(|e| robust::stage_error("FileHeader", 0, file_len, e))?;
    if header.found_version == super::first::VERSION {
        return super::first::read(r, header, file_len);
    }
    let version = header.version;
    let in_head = |name: &'static str, e: Error| robust::stage_error(name, version, file_len, e);

    // 2. SeqRow
    let seq_row = SeqRow::read(r, version).map_err(|e| in_head("SeqRow", e))?;

    // 3. ASInfo (autosampler): 24-byte preamble and a text, kept as they are
    let as_preamble = r.read_bytes(24).map_err(|e| in_head("ASInfo", e))?;
    let as_text = r.read_pascal_string().map_err(|e| in_head("ASInfo", e))?;
    let as_info = AsInfo {
        preamble: as_preamble,
        text: as_text,
    };

    // 4. RawFileInfo
    let raw_file_info = RawFileInfo::read(r, version).map_err(|e| in_head("RawFileInfo", e))?;

    // 5. Extract addresses
    let data_addr = raw_file_info.preamble.data_addr;
    // no controller (all run-header addresses zero): the RawFileInfo of an acquisition that was never closed; reading a run header at 0 would read the header as one
    if raw_file_info.preamble.run_header_addrs.iter().all(|&a| a == 0) {
        return Err(Error::NoRun {
            reason: "no controller",
            file_len,
        });
    }
    if let Some(end) = super::blank::end_of_copy(r, version, &raw_file_info.preamble.run_header_addrs)? {
        r.stop_at(end);
        file_len = end;
    }
    let stage = |name: &'static str, e: Error| robust::stage_error(name, version, file_len, e);

    // 6. Select the MS controller RunHeader, or fall back to an analog/UV controller on 0-MS files.
    // Multi-controller files (e.g. UV + MS) have one RunHeader per controller.
    let (mut run_header, mut run_header_end, is_ms_run, spare) = {
        let addrs = &raw_file_info.preamble.run_header_addrs;
        let mut chosen = None;
        let mut second = None;
        let mut analog_candidate: Option<(RunHeader, u64)> = None;
        // a run header that cannot be read is another controller's (UV, pump) only once the MS one is found; else its error refuses the file
        let mut unread: Option<(u64, Error)> = None;
        // a run header cut off by the end of the file is kept apart: an earlier controller's other error must not hide it
        let mut cut: Option<(u64, Error)> = None;
        // whether the first unreadable header of any kind was a cut one: the error of a file with no readable header is the first, as before
        let mut cut_first = false;
        for (i, &addr) in addrs.iter().enumerate() {
            if addr == 0 {
                continue;
            }
            // the file says it is a diode array or a UV detector: never the MS run
            let optical = matches!(raw_file_info.preamble.devices.get(i), Some((3 | 4, _)));
            let read = cut_check("RunHeader", addr, file_len, SampleInfo::SIZE as u64, 0)
                .and_then(|()| r.seek_to(addr))
                .and_then(|()| RunHeader::read(r, version).map_err(|e| stage("RunHeader", e)));
            // after the MS controller: only look for a second one (its scans are not read; the warning below says so), whatever an other header holds
            if let (Some((_, _)), Ok(h)) = (&chosen, &read) {
                if second.is_none() && !is_analog_run_header(h) && h.ntrailer > 0 {
                    second = Some(addr);
                }
                if analog_candidate.is_none() && is_analog_run_header(h) {
                    analog_candidate = read.ok().map(|h| (h, r.position()));
                }
                continue;
            }
            if chosen.is_some() {
                continue;
            }
            let rh = match read {
                Ok(rh) => rh,
                Err(e) => {
                    let is_cut = matches!(e, Error::Truncated { .. });
                    cut_first |= is_cut && cut.is_none() && unread.is_none();
                    let slot = if is_cut { &mut cut } else { &mut unread };
                    slot.get_or_insert((addr, e));
                    continue;
                }
            };
            let pos = r.position();
            if is_analog_run_header(&rh) || (optical && has_samples(&rh)) {
                analog_candidate.get_or_insert((rh, pos));
                continue;
            }
            let is_ms = if version >= 64 {
                rh.ntrailer > 0 || rh.data_addr == data_addr
            } else {
                rh.sample_info.last_scan_number >= rh.sample_info.first_scan_number && rh.nsegs > 0
            };
            if is_ms {
                chosen = Some((rh, pos));
            }
        }
        // no MS run header was found but the data entry is set: a cut file, not a 0-MS one
        if chosen.is_none() && analog_candidate.is_some() && data_addr != 0 {
            if let Some((_, e)) = cut.take() {
                return Err(e);
            }
        }
        let unread = if cut_first { cut.or(unread) } else { unread.or(cut) };
        if let (Some((_, pos)), Some(addr)) = (&chosen, second) {
            warnings.push(Warning::Skipped {
                stage: "RunHeader",
                offset: addr,
                detail: SECOND_MS.into(),
            });
            r.seek_to(*pos)?;
        }
        match (chosen, analog_candidate, unread) {
            (Some((rh, pos)), spare, Some((addr, e))) => {
                skipped(&mut warnings, "RunHeader", addr, &e);
                (rh, pos, true, spare)
            }
            (Some((rh, pos)), spare, None) => (rh, pos, true, spare),
            (None, Some((rh, pos)), Some((addr, e))) => {
                skipped(&mut warnings, "RunHeader", addr, &e);
                (rh, pos, false, None)
            }
            (None, Some((rh, pos)), None) => (rh, pos, false, None),
            (None, None, Some((_, e))) => return Err(e),
            (None, None, None) => {
                let addr = addrs.first().copied().unwrap_or(0);
                cut_check("RunHeader", addr, file_len, SampleInfo::SIZE as u64, 0)?;
                r.seek_to(addr)?;
                let rh = RunHeader::read(r, version).map_err(|e| stage("RunHeader", e))?;
                (rh, r.position(), true, None)
            }
        }
    };

    let declared =
        |rh: &RunHeader| compute_num_scans(rh.sample_info.first_scan_number, rh.sample_info.last_scan_number);
    let mut num_scans = 0;
    if is_ms_run {
        // a guessed layout is judged by its own checks below, never helped
        if robust::is_verified(header.found_version, version) {
            let said = declared(&run_header);
            let addrs = &raw_file_info.preamble.run_header_addrs;
            warnings.extend(super::run_check::rebuild(r, &mut run_header, version, addrs, said)?);
        }
        num_scans = declared(&run_header);
        if num_scans == 0 {
            // an MS run without a scan beside a pump or UV trace: the trace is what the file holds
            let Some(analog) = spare else {
                return Err(Error::NoRun {
                    reason: "the run header declares no scan",
                    file_len,
                });
            };
            warnings.push(Warning::Skipped {
                stage: "MS run",
                offset: run_header.own_addr,
                detail: NO_SCAN.into(),
            });
            (run_header, run_header_end) = analog;
        }
    }

    if num_scans == 0 {
        return Ok(ScanHead {
            warnings,
            header,
            seq_row,
            as_info,
            raw_file_info,
            run_header,
            run_header_end,
            scan_index: Vec::new(),
            damaged: Vec::new(),
            num_scans: 0,
            declared_scans: 0,
            data_addr,
            flat_peaks: false,
            scan_format: crate::scan_format::ScanDataFormat::PacketHeader,
            scan_events: ScanEventTable::with_capacity(0),
            declared_events: 0,
            method_events: false,
            row_parameters: None,
            end_pos: run_header_end,
            copy_end: r.stop,
        });
    }
    let declared_scans = num_scans;

    // 7. Scan index. A file cut inside the index keeps the entries that are whole.
    let entry_size = ScanIndexEntry::min_size_for_version(version);
    let first_entry = if num_scans > 0 { entry_size } else { 0 };
    cut_check(
        "ScanIndex",
        run_header.scan_index_addr,
        file_len,
        first_entry,
        num_scans,
    )?;
    r.seek_to(run_header.scan_index_addr)?;
    let on_disk = r.remaining()? / entry_size.max(1);
    if on_disk < u64::from(num_scans) {
        warnings.push(Warning::Truncated {
            file_len,
            cut_at: run_header.scan_index_addr + on_disk * entry_size,
            scans_declared: num_scans,
            scans_readable: on_disk as u32,
        });
    }
    let n_index = u64::from(num_scans).min(on_disk) as u32;
    let mut scan_index = Vec::with_capacity(n_index as usize);
    for _ in 0..n_index {
        scan_index.push(ScanIndexEntry::read(r, version).map_err(|e| stage("ScanIndex", e))?);
    }
    if n_index < num_scans {
        // bytes after a cut index belong to other structures: keep the entries that are in order
        scan_index.truncate(robust::ordered_prefix(&scan_index));
        if let Some(Warning::Truncated { scans_readable, .. }) = warnings.last_mut() {
            *scans_readable = scan_index.len() as u32;
        }
        if scan_index.is_empty() {
            return Err(Error::Truncated {
                stage: "ScanIndex",
                file_len,
                needed: run_header.scan_index_addr + u64::from(num_scans) * entry_size,
                readable: 0,
                declared: num_scans,
            });
        }
    }

    // a run header that the streams around it contradict (junk over its numbers) refuses the file: its scans would be fewer or others with no word.
    // An index that the end of the file cuts is told apart above.
    if n_index == num_scans {
        super::run_check::check(
            r,
            &run_header,
            version,
            &scan_index,
            &raw_file_info.preamble.run_header_addrs,
        )
        .map_err(|e| stage("RunHeader", e))?;
    }

    // a guessed layout holds only when the index it reads is one a real run could write
    if !robust::is_verified(header.found_version, version) {
        robust::plausible_index(
            &scan_index,
            (run_header.sample_info.start_time, run_header.sample_info.end_time),
            run_header.data_addr,
            file_len,
        )
        .map_err(|check| Error::VersionGuess {
            found: header.found_version,
            read_as: version,
            check,
        })?;
        warnings.push(Warning::VersionGuessed {
            found: header.found_version,
            read_as: version,
            sampled: 0,
        });
    }

    // Flat-peak (TSQ/SRM) layout: a run without scan events, or a first record too small to be a packet.
    let lcq = crate::scan_legacy::VERSIONS.contains(&header.found_version);
    // the first LCQ files (50) and the later ones of the same trap share the records; only the first also have scan events of their own
    let peak_list = lcq || crate::scan_legacy::is_peak_list(&scan_index);
    let flat_peaks = !peak_list
        && (run_header.ntrailer == 0
            || scan_index
                .first()
                .map(|e| e.data_size < 100 && !super::guess::packet_header_fits(r, run_header.data_addr, e))
                .unwrap_or(false));
    let scan_format = if peak_list {
        crate::scan_format::ScanDataFormat::FixedPointV50
    } else {
        crate::scan_format::ScanDataFormat::detect(version, flat_peaks)
    };

    let streams = [
        run_header.scan_index_addr,
        run_header.inst_log_addr,
        run_header.error_log_addr,
        run_header.unk_addr,
        run_header.scan_trailer_addr,
        run_header.scan_params_addr,
    ];
    let mut damaged = drop_lost(
        &mut scan_index,
        &mut warnings,
        (scan_format, data_addr, run_header.scan_index_addr),
        &streams,
        file_len,
    )?;
    let num_scans = scan_index.len() as u32;

    // 8. Scan event trailer. Without it the scans keep their index (time, size) and lose level, polarity and filter.
    // the first LCQ files (47, 50) share the container of 57 but write their scan events in a layout of their own
    let events_version = if lcq { header.found_version } else { version };
    let events_start = r.seek_to(run_header.scan_trailer_addr).and_then(|()| {
        if version >= 64 {
            // v64+: first u32 is a preamble (not count); use ntrailer from RunHeader
            r.read_u32().map(|_| run_header.ntrailer)
        } else {
            r.read_u32()
        }
    });
    let n_events = match events_start {
        Ok(n) => n,
        Err(e) => {
            skipped(&mut warnings, "ScanEvents", run_header.scan_trailer_addr, &e);
            0
        }
    };
    let mut declared_events = n_events;
    // For v66, compute per-event body sizes from the stream's address range.
    // The scan event stream spans [scan_trailer_addr+4 .. scan_params_addr).
    // Each event = preamble (136 bytes) + body.
    //
    // Simple instruments (Q Exactive, Exploris): all events are identical in
    // size so stream_bytes divides evenly by n_events.
    //
    // Tribrid instruments (Eclipse, Fusion Lumos): primary (MS1) scans and
    // dependent (MS2+) scans have different body layouts:
    //   Primary event:   232 bytes total (preamble 136 + body 96)
    //   Dependent event: 344 bytes total (preamble 136 + body 208)
    // Confirmed empirically across Orbitrap Eclipse (EThcD) and Fusion Lumos
    // (DIA, MS3) files.
    let preamble_size = ScanEventPreamble::size_for_version(events_version);
    let stream_bytes = run_header
        .scan_params_addr
        .saturating_sub(run_header.scan_trailer_addr)
        .saturating_sub(4);
    // Body sizes of the three kinds of events of a v66 file: primary (MS1), dependent (MS2+ chosen from a
    // survey scan) and independent MS2+ (DIA windows). Instruments with uniform events (Q Exactive, Exploris)
    // have one size; the tribrid ones (Eclipse, Fusion Lumos) mix several, and the sizes are found by walking
    // the table with each known layout until one ends exactly where the next stream begins.
    // A table no known layout walks to its end is refused by name: its events would be read with the wrong sizes.
    let (sizes, n_events): ([usize; 3], u32) = if version >= 66 && n_events > 0 {
        match v66_body_sizes(r, n_events as u64, preamble_size, stream_bytes) {
            Ok(s) => (s, n_events),
            Err(e) => {
                skipped(&mut warnings, "ScanEvents", run_header.scan_trailer_addr, &e);
                ([0, 0, 0], 0)
            }
        }
    } else {
        ([0, 0, 0], n_events)
    };
    // Each event consumes at least its preamble on disk (the body may add
    // more, but the preamble alone is a safe lower bound for the count check).
    let mut scan_events = ScanEventTable::with_capacity(0);
    match r.check_count(n_events as u64, preamble_size as u64) {
        Ok(()) => {
            scan_events = ScanEventTable::with_capacity(n_events as usize);
            for _ in 0..n_events {
                match ScanEvent::read(r, events_version, sizes) {
                    Ok(ev) => scan_events.push(ev),
                    Err(e) => {
                        skipped(&mut warnings, "ScanEvents", r.position(), &e);
                        break;
                    }
                }
            }
        }
        Err(e) => skipped(&mut warnings, "ScanEvents", r.position(), &e),
    }
    let judged = |t: &ScanEventTable| t.implausible(robust::FIRST_EVENT_LAYOUT, events_version);
    let mut bad_events = judged(&scan_events);
    // an ion trap or a quadrupole can write no event per scan, or only blank ones: each scan takes the one of the method its index row names
    let mut method_events = false;
    if (n_events == 0 || peak_list) && !lcq && bad_events.len() == scan_events.len() {
        let end = r.position();
        if let Some(events) = super::templates::events(r, version, &run_header, &scan_index) {
            scan_events = events;
            declared_events = declared_scans;
            bad_events = Vec::new();
            method_events = true;
        }
        r.seek_to(end)?;
    }
    // A scan whose own event holds what no instrument writes keeps its row of the index and reads no points: it is counted, never believed (its level,
    // polarity, filter and precursor come from that event).
    if !bad_events.is_empty() {
        let mut bad = vec![false; scan_events.len()];
        for &i in &bad_events {
            bad[i] = true;
        }
        let before = damaged.len();
        for (k, e) in scan_index.iter().enumerate() {
            let slot = super::event_slot(declared_events as usize, declared_scans as usize, k, e.scan_event);
            if bad.get(slot).copied().unwrap_or(false) {
                damaged.push(k as u32);
            }
        }
        damaged.sort_unstable();
        damaged.dedup();
        if damaged.len() > before {
            // the stage is "ScanData", not "ScanEvents": the table was read whole, and a refused table has another cause (`warn.raw.eventsRefused`)
            warnings.push(Warning::Skipped {
                stage: "ScanData",
                offset: run_header.scan_trailer_addr,
                detail: format!(
                    "{} of {} scans have an event no instrument writes: left without data",
                    damaged.len() - before,
                    num_scans
                ),
            });
        }
    }
    if !method_events && scan_events.source_unstated() {
        let end = r.position();
        if let Some(method) = super::templates::events(r, version, &run_header, &scan_index) {
            scan_events.state_source(&method);
        }
        r.seek_to(end)?;
    }
    if !method_events && scan_events.source_unstated() {
        let end = r.position();
        if let Some(method) = super::templates::listed(r, events_version, &run_header) {
            scan_events.state_source(&method);
        }
        r.seek_to(end)?;
    }
    Ok(ScanHead {
        warnings,
        header,
        seq_row,
        as_info,
        raw_file_info,
        run_header,
        run_header_end,
        scan_index,
        damaged,
        num_scans,
        declared_scans,
        data_addr,
        flat_peaks,
        scan_format,
        scan_events,
        declared_events,
        method_events,
        row_parameters: None,
        end_pos: r.position(),
        copy_end: r.stop,
    })
}

/// Leaves out of `index` the scans whose data the file does not hold whole (a copy or an acquisition that stopped early), with a word in `warnings`, and
/// gives the positions of those kept without data. `at`: the format of the records, where the data and the index start; `streams`: the other addresses.
pub(super) fn drop_lost(
    scan_index: &mut Vec<ScanIndexEntry>,
    warnings: &mut Vec<Warning>,
    (scan_format, data_addr, index_addr): (crate::scan_format::ScanDataFormat, u64, u64),
    streams: &[u64],
    file_len: u64,
) -> Result<Vec<u32>> {
    let num_scans = scan_index.len() as u32;
    let (whole, cut_at, mut damaged) = robust::kept_prefix(scan_index, scan_format, data_addr, streams, file_len);
    if let Some(&first) = damaged.first() {
        let at = scan_index
            .get(first as usize)
            .map_or(0, |e| data_addr.saturating_add(e.offset));
        warnings.push(Warning::Skipped {
            stage: "ScanData",
            offset: at,
            detail: format!(
                "{} of {} scans point past the end of the file: left without data",
                damaged.len(),
                num_scans
            ),
        });
    }
    if let Some(cut_at) = cut_at {
        if whole == 0 {
            return Err(Error::Truncated {
                stage: "ScanData",
                file_len,
                needed: cut_at,
                readable: 0,
                declared: num_scans,
            });
        }
        warnings.retain(|w| !matches!(w, Warning::Truncated { .. }));
        warnings.push(Warning::Truncated {
            file_len,
            cut_at,
            scans_declared: num_scans,
            scans_readable: whole as u32,
        });
        scan_index.truncate(whole);
    }
    let num_scans = scan_index.len() as u32;
    // a scan whose index entry was overwritten (zero bytes, a time that falls back) keeps its row and reads no points: it is counted, never believed
    let misplaced = robust::misplaced(scan_index);
    if !misplaced.is_empty() {
        warnings.push(Warning::Skipped {
            stage: "ScanData",
            offset: index_addr,
            detail: format!(
                "{} of {num_scans} scans have an index entry that is blank or out of time order: left without data",
                misplaced.len()
            ),
        });
        damaged.extend(misplaced);
        damaged.sort_unstable();
        damaged.dedup();
    }
    Ok(damaged)
}

impl RawFileReader {
    /// The scan index and the scan events of a file, read as [`Self::open`] reads them and nothing after: no log, trailer, model or SRM table.
    /// Same errors as `open` for the structures it reads.
    pub fn scan_head<R: Read + Seek>(source: R) -> Result<ScanHead> {
        read(&mut BinaryReader::new(source))
    }

    /// The rest of [`Self::open`] after a head read by [`Self::scan_head`] from the same `source`, left where the head stopped: the reader `open`
    /// gives, with the head read once (the provisional TIC and the first scan of a file from one reading of its index).
    pub fn from_head<R: Read + Seek>(head: ScanHead, source: R) -> Result<Self> {
        let mut r = BinaryReader::new(source);
        r.pos = head.end_pos;
        if let Some(end) = head.copy_end {
            r.stop_at(end);
        }
        Self::rest(head, r)
    }
}

impl ScanHead {
    /// The scans `open` keeps (a cut file loses the ones past its end), in order: what [`crate::scan_metadata`] takes time, TIC and base peak from.
    pub fn scans(&self) -> &[ScanIndexEntry] {
        &self.scan_index
    }

    /// The file format version.
    pub fn version(&self) -> u32 {
        self.header.version
    }

    /// Whether the version the file writes is read with a layout no real file has verified for it: such a head has not met the sampled-scan check
    /// of `open` (`check_guessed_layout`), so what it says (the TIC) is only as good as the guess.
    pub fn layout_guessed(&self) -> bool {
        !crate::robust::is_verified(self.header.found_version, self.header.version)
    }

    /// What the reading left out (a cut file, a refused event table).
    pub fn warnings(&self) -> &[Warning] {
        &self.warnings
    }

    /// The MS level of scan `idx` as [`crate::scan_metadata`] gives it when the run measures transitions (`srm_run`,
    /// [`RawFileReader::srm_run`]) or not; only a flat-peak run depends on it, and only `open` reads what says it.
    pub fn level(&self, idx: usize, srm_run: bool) -> Option<u32> {
        let row = self.scan_index.get(idx)?;
        let slot = event_slot(
            self.declared_events as usize,
            self.declared_scans as usize,
            idx,
            row.scan_event,
        );
        let event = self.scan_events.get(slot);
        crate::mzml::scan_level(self.flat_peaks, srm_run, event.as_ref()).1
    }

    /// Whether the levels depend on what `open` reads after the head (a flat-peak run): [`Self::level`] then needs `srm_run`.
    pub fn level_needs_table(&self) -> bool {
        self.flat_peaks
    }
}
