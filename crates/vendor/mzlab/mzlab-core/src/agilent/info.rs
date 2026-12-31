//! The small side files of a `.D` folder: `AcqData/MSTS.xml` (time segments), `Devices.xml`, `Contents.xml` and the strings of `MSTree2.bin`.
//! Every field is optional: a missing or odd file leaves the field empty and never stops the reading.

use crate::xmltree::{self, El};

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Segment {
    /// Position in `MSTS.xml`, from 1 (the file's own `TimeSegmentID` attribute is not read).
    pub id: u32,
    pub start_min: f64,
    pub end_min: f64,
    /// Counted by `MSTS.xml` by time: a scan stamped just after the end can still carry the previous segment in its record.
    pub scans: usize,
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Device {
    pub name: String,
    pub model: String,
    pub serial: String,
    pub firmware: String,
    pub driver: String,
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Contents {
    /// ISO 8601 with offset, as the file writes it.
    pub acquired: String,
    pub instrument: String,
    /// 0 unspecified, 1 none, 2 GC, 3 LC, 4 CE (the comment in the file).
    pub separation: u8,
    pub software: String,
}

/// What `MSTree2.bin` says in words: the same for every scan of the run when there is one entry.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Tree {
    pub device: String,
    /// "Scan", "SelectedIon", ...
    pub scan_type: String,
    /// "Positive" or "Negative".
    pub polarity: String,
    pub scans: usize,
}

fn root(bytes: &[u8]) -> Option<El> {
    let t = String::from_utf8_lossy(bytes);
    xmltree::parse(t.trim_start_matches('\u{feff}'))
}

fn num(e: &El, name: &str) -> f64 {
    e.findtext(name)
        .and_then(|t| t.trim().parse().ok())
        .unwrap_or(0.0)
}

pub fn segments(xml: &[u8]) -> Vec<Segment> {
    let Some(r) = root(xml) else {
        return Vec::new();
    };
    r.findall("TimeSegment")
        .enumerate()
        .map(|(i, e)| Segment {
            id: i as u32 + 1,
            start_min: num(e, "StartTime"),
            end_min: num(e, "EndTime"),
            scans: num(e, "NumOfScans") as usize,
        })
        .collect()
}

pub fn devices(xml: &[u8]) -> Vec<Device> {
    let Some(r) = root(xml) else {
        return Vec::new();
    };
    let t = |e: &El, n: &str| e.findtext(n).unwrap_or("").trim().to_string();
    r.findall("Device")
        .map(|e| Device {
            name: t(e, "Name"),
            model: t(e, "ModelNumber"),
            serial: t(e, "SerialNumber"),
            firmware: t(e, "FirmwareVersion"),
            driver: t(e, "DriverVersion"),
        })
        .collect()
}

pub fn contents(xml: &[u8]) -> Option<Contents> {
    let r = root(xml)?;
    let t = |n: &str| r.findtext(n).unwrap_or("").trim().to_string();
    Some(Contents {
        acquired: t("AcquiredTime"),
        instrument: t("InstrumentName"),
        separation: t("SeparationTechnique").parse().unwrap_or(0),
        software: t("AcqSoftwareVersion"),
    })
}

/// The file type text of a GC/MS `data.ms` (`GC / MS Data File`, in either letter case).
pub fn gc_file_type(t: &str) -> bool {
    t.trim()
        .get(..2)
        .is_some_and(|g| g.eq_ignore_ascii_case("GC"))
}

/// The date text of `data.ms` (`12 Mar 19  02:40 pm`, ` 1 May 2024 20:24`) as `2019-03-12T14:40:00`; a text that is not a date is `None`.
/// Some PCs put their zone after `am` or `pm`: an offset (`-0300`) is written, a name (`FLE Sta`, cut at the width of the field) is not one and is left out. A year of two digits is 19xx from 70 on (ChemStation is younger than that), else 20xx.
pub fn chemstation_date(t: &str) -> Option<String> {
    const MONTHS: &str = "janfebmaraprmayjunjulaugsepoctnovdec";
    let low = t.to_ascii_lowercase();
    let mut w = low.split_whitespace();
    let (day, month, year, time) = (w.next()?, w.next()?, w.next()?, w.next()?);
    let half = w.next();
    let zone = match w.next() {
        Some(z) => zone(z)?,
        None => String::new(),
    };
    if month.len() != 3 {
        return None;
    }
    let number = |s: &str, most: usize| -> Option<u32> {
        ((1..=most).contains(&s.len()) && s.bytes().all(|b| b.is_ascii_digit()))
            .then(|| s.parse().ok())
            .flatten()
    };
    let month = MONTHS.find(month).filter(|p| p % 3 == 0)? as u32 / 3 + 1;
    let year = match (year.len(), number(year, 4)?) {
        (2, y) if y >= 70 => 1900 + y,
        (2, y) => 2000 + y,
        (4, y) => y,
        _ => return None,
    };
    let leap = year % 4 == 0 && (year % 100 != 0 || year % 400 == 0);
    let days = match month {
        2 => 28 + u32::from(leap),
        4 | 6 | 9 | 11 => 30,
        _ => 31,
    };
    let day = number(day, 2).filter(|d| (1..=days).contains(d))?;
    let mut clock = time.split(':');
    let hour = number(clock.next()?, 2)?;
    let minute = number(clock.next()?, 2).filter(|m| *m < 60)?;
    let second = match clock.next() {
        Some(s) => number(s, 2).filter(|s| *s < 60)?,
        None => 0,
    };
    let hour = match half {
        Some("am" | "pm") if !(1..=12).contains(&hour) => return None,
        Some("am") => hour % 12,
        Some("pm") => hour % 12 + 12,
        None if hour < 24 => hour,
        _ => return None,
    };
    clock
        .next()
        .is_none()
        .then(|| format!("{year:04}-{month:02}-{day:02}T{hour:02}:{minute:02}:{second:02}{zone}"))
}

/// The word after the time: `-0300` as `-03:00`, the name of a zone as nothing; `None` when it is neither.
fn zone(w: &str) -> Option<String> {
    let digits = w.strip_prefix(['+', '-']);
    if let Some(d) = digits.filter(|d| d.len() == 4 && d.bytes().all(|b| b.is_ascii_digit())) {
        return Some(format!("{}{}:{}", &w[..1], &d[..2], &d[2..]));
    }
    (w.len() > 1 && w.bytes().all(|b| b.is_ascii_alphabetic())).then(String::new)
}

/// Length-prefixed text (`u8` length, then the bytes) at `at`.
fn text(b: &[u8], at: usize) -> Option<(String, usize)> {
    let n = *b.get(at)? as usize;
    let s = b.get(at + 1..at + 1 + n)?;
    std::str::from_utf8(s)
        .ok()
        .map(|s| (s.to_string(), at + 1 + n))
}

/// The layout seen in the three runs: `u32` 86, `u32` 5, texts (device, separation, instrument), four `f64` (first and last scan time, lowest and
/// highest m/z), the bytes `00 01 <u32 1>`, the scan type, `u32` 1, the polarity, `u32` scan count. Anything else gives `None`.
pub fn tree(b: &[u8]) -> Option<Tree> {
    let u32_at = |o: usize| {
        b.get(o..o + 4)
            .map(|x| u32::from_le_bytes([x[0], x[1], x[2], x[3]]))
    };
    if u32_at(0)? != 86 || u32_at(4)? != 5 {
        return None;
    }
    let (device, p) = text(b, 8)?;
    let (_, p) = text(b, p)?;
    let (_, p) = text(b, p)?;
    let p = p + 32;
    if b.get(p..p + 6)? != [0, 1, 1, 0, 0, 0] {
        return None;
    }
    let (scan_type, p) = text(b, p + 6)?;
    if u32_at(p)? != 1 {
        return None;
    }
    let (polarity, p) = text(b, p + 4)?;
    Some(Tree {
        device,
        scan_type,
        polarity,
        scans: u32_at(p)? as usize,
    })
}

#[cfg(test)]
mod tests {
    use super::{chemstation_date, gc_file_type};

    #[test]
    fn the_date_texts_of_chemstation_are_read() {
        for (t, want) in [
            ("12 Mar 19  02:40 pm", "2019-03-12T14:40:00"),
            (" 1 May 24   8:24 pm", "2024-05-01T20:24:00"),
            ("30 Nov 98  12:05 am", "1998-11-30T00:05:00"),
            ("30 Nov 2003  12:05 PM", "2003-11-30T12:05:00"),
            ("29 Feb 2024 23:59:07", "2024-02-29T23:59:07"),
            ("12 Mar 19   2:40 pm GMT Sta", "2019-03-12T14:40:00"),
            ("12 Mar 19  02:40 pm -0300", "2019-03-12T14:40:00-03:00"),
        ] {
            assert_eq!(chemstation_date(t).as_deref(), Some(want), "{t}");
        }
    }

    #[test]
    fn a_text_that_is_not_a_date_is_left_out() {
        for t in [
            "",
            "12 Mar 19",
            "12 anf 19 02:40 pm",
            "31 Apr 19 02:40 pm",
            "29 Feb 2023 10:00",
            "12 Mar 19 13:40 pm",
            "12 Mar 19 24:00",
            "12 Mar 19 02:60 pm",
            "12 Mar 190 02:40 pm",
            "12 Mar 19 02:40 pm x",
            "12 Mar 19 02:40 pm +1",
            "12 Mar 19 02:40 gmt",
            "1\u{e9} Mar 19 02:40",
        ] {
            assert_eq!(chemstation_date(t), None, "{t}");
        }
    }

    #[test]
    fn only_the_gc_type_text_is_gc() {
        assert!(gc_file_type("GC / MS Data File") && gc_file_type(" gc / ms data file"));
        assert!(!gc_file_type("MSD Spectral File") && !gc_file_type("") && !gc_file_type("\u{e9}"));
    }
}
