//! The warnings of the `.raw` adapter: what the file or its method could not give (no trailer, skipped blocks, damaged scans, no status log).

use super::detectors;
use crate::method::{obj, V};
use crate::version_guess::{self, Guess};
use opentfraw::RawFileReader;
use std::io::{Read, Seek};

/// The warning that the file has scans but no readable scan trailer.
pub(super) fn trailer_warning(raw: &RawFileReader) -> Vec<Option<V>> {
    let missing = raw.num_scans > 0 && raw.scan_parameters.is_empty();
    missing
        .then(|| {
            obj(vec![
                ("key", Some(V::s("meta.notDecoded"))),
                ("place", Some(V::s("Scan trailer: records not found"))),
            ])
        })
        .into_iter()
        .collect()
}

/// The header of a file of an unverified version, for the user who wants to share it; empty for a known one.
pub(super) fn guessed_head<R: Read + Seek>(raw: &RawFileReader, source: &mut R) -> String {
    let guessed = |w: &opentfraw::Warning| matches!(w, opentfraw::Warning::VersionGuessed { .. });
    match raw.warnings.iter().any(guessed) {
        true => version_guess::head::thermo(source),
        false => String::new(),
    }
}

/// What `RawFileReader::open` left out: a cut file, a structure that could not be read.
pub(super) fn open_warnings(raw: &RawFileReader, head: &str) -> Vec<Option<V>> {
    skipped_warnings(&raw.warnings, head)
}

/// One `warnings` entry per warning of the reader (`RawFileReader::warnings`, the analog controllers left out by `analog_traces_counted`); `head` goes
/// with an unverified version (`guessed_head`).
pub(super) fn skipped_warnings(warnings: &[opentfraw::Warning], head: &str) -> Vec<Option<V>> {
    warnings
        .iter()
        .map(|w| {
            if let opentfraw::Warning::VersionGuessed { found, read_as, .. } = w {
                let guess = Guess {
                    format: "thermo-raw",
                    mark: "version",
                    found: found.to_string(),
                    read_as: read_as.to_string(),
                    place: w.text(),
                    head: head.to_string(),
                };
                return guess.note();
            }
            let key = match w {
                opentfraw::Warning::Truncated { .. } => "meta.truncated",
                opentfraw::Warning::VersionGuessed { .. } => version_guess::KEY,
                opentfraw::Warning::HeaderChecksum { .. } => "meta.headerChecksum",
                opentfraw::Warning::RunHeaderRebuilt { .. } => "meta.headerRebuilt",
                opentfraw::Warning::Skipped { .. } => "meta.notDecoded",
            };
            obj(vec![
                ("key", Some(V::s(key))),
                ("place", Some(V::s(w.text()))),
            ])
        })
        .collect()
}

/// What the scans themselves leave to a notice: trailer ions put aside for the isolation target, SRM transitions taken from the method's table, and what
/// the reader passes on unverified (an MS order it does not decode, an event found by number in a cut table) or refuses (a profile it cannot calibrate).
pub(super) fn scan_warnings(n: &crate::raw::ScanNotes) -> Vec<Option<V>> {
    let note =
        |key: &str, text: String| obj(vec![("key", Some(V::s(key))), ("place", Some(V::s(text)))]);
    let mut out = Vec::new();
    if n.order_unknown > 0 {
        out.push(note("meta.notDecoded", format!(
            "MS order of {} of {} scans (precursor-ion, neutral-loss or MS9 and above): their level is unknown, though their filter text says ms",
            n.order_unknown, n.scans
        )));
    }
    if n.event_by_class > 0 {
        out.push(note("meta.notDecoded", format!(
            "the own scan event of {} of {} scans: the event table is cut short, so each takes the event its number names, unchecked (level, polarity, filter)",
            n.event_by_class, n.scans
        )));
    }
    if n.calibration_unknown > 0 {
        out.push(note("meta.notDecoded", format!(
            "profile calibration of {} of {} scans (a count of coefficients no known conversion uses): their profile is refused, it would be in frequency units",
            n.calibration_unknown, n.scans
        )));
    }
    if n.ion_rejected > 0 {
        out.push(obj(vec![
            ("key", Some(V::s("meta.ionDiscarded"))),
            (
                "place",
                Some(V::s(format!(
                    "the trailer's monoisotopic m/z lies outside the isolation window in {} of {} scans",
                    n.ion_rejected, n.scans
                ))),
            ),
        ]));
    }
    if n.srm_from_table > 0 {
        out.push(obj(vec![
            ("key", Some(V::s("meta.fromTable"))),
            (
                "place",
                Some(V::s(format!(
                    "SRM Q1 and collision energy of {} of {} scans (the transition table or the method; the scans have no scan event)",
                    n.srm_from_table, n.scans
                ))),
            ),
        ]));
    }
    out
}

/// Every warning the file itself raises: the open, the trailer, the status log and the notes of its scans.
pub(super) fn file_warnings(
    raw: &RawFileReader,
    notes: &crate::raw::ScanNotes,
    head: &str,
) -> Vec<Option<V>> {
    let mut w = status_warning(raw);
    w.extend(trailer_warning(raw));
    w.extend(open_warnings(raw, head));
    w.extend(scan_warnings(notes));
    w
}

/// What the method blocks lack: a UV 3D field that cannot be read (`field` is `None`) or that the method asks for and the file does not hold (`Some(false)`), and the
/// method of a file with no block.
pub(super) fn block_warnings(blocks: &[String], field: Option<bool>) -> Vec<Option<V>> {
    let mut w = Vec::new();
    if field.is_none_or(|read| !read && detectors::has_3d_field(blocks)) {
        w.push(obj(vec![
            ("key", Some(V::s("meta.notDecoded"))),
            ("place", Some(V::s("UV 3D field (PDA spectra)"))),
        ]));
    }
    if blocks.is_empty() {
        w.push(obj(vec![
            ("key", Some(V::s("meta.missing"))),
            ("place", Some(V::s("Method"))),
        ]));
    }
    w
}

/// The warning that the status log is there and was not decoded.
pub(super) fn status_warning(raw: &RawFileReader) -> Vec<Option<V>> {
    let missing = raw.status_log.is_none() && raw.run_header.sample_info.inst_log_length > 0;
    not_decoded(missing, "Status log")
}

/// The same for the log of a pump, an oven or a sampler.
pub(super) fn device_log_warning(unread: usize) -> Vec<Option<V>> {
    not_decoded(unread > 0, "Device log")
}

fn not_decoded(missing: bool, place: &str) -> Vec<Option<V>> {
    missing
        .then(|| {
            obj(vec![
                ("key", Some(V::s("meta.notDecoded"))),
                ("place", Some(V::s(place))),
            ])
        })
        .into_iter()
        .collect()
}
