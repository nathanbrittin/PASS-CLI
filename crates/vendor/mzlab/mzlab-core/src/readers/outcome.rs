//! The account of a read (`Losses`): how many scans, points or chromatograms the file declares and how many were read, with the key of the cause, so
//! that a partial result is never silent: the conversion writes the counts in `conversion/1`, the CLI exits with 3, the page shows them.

use super::{ChromatogramEntry, Reader, ScanEntry};
use crate::error::Result;
use crate::json::Value;
use crate::mzml::Spectrum;

/// What a read left out of a sample: how many items (scans, chromatograms, points) the file declares and how many were read, and the key of the cause.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Losses {
    pub declared: usize,
    pub read: usize,
    /// Catalogue key of why items are missing (`warn.file.truncated`); empty when the read is complete.
    pub cause: &'static str,
    /// What is counted: spectra (empty), `CYCLES` for an MRM sample, which has no spectra, or `STREAMS` of a cut container.
    pub unit: &'static str,
    /// Chromatograms whose own data were damaged: of an mzML (`with_damaged`), kept with no points or with the finite points; of any other file
    /// (`with_traces`), left out or kept with the points that were read.
    pub traces: usize,
    /// Spectra of an mzML with an array read at the width its bytes prove, not the one its label says (`warn.file.arrayWidth`); the read is complete.
    pub rewidth: usize,
    /// Scans of a Thermo `.raw` read with every point but with trailer values no instrument writes left out of the header (`warn.raw.headerDamaged`), or MRM
    /// traces of a `.wiff` with no masses (`with_unnamed`).
    pub headers: usize,
    /// Members of an archive or a folder (mzPeak) that are missing or whose bytes do not match their checksum: what was read may lack data or hold wrong values.
    pub members: usize,
    /// Detectors of a Thermo `.raw`, of an Agilent ChemStation run or of the LC beside a Bruker one (UV, diode array, pressure) the file declares and does not give (`warn.raw.detectorLost`): the scans are read.
    pub detectors: usize,
    /// No scan of the file states a retention time (`warn.file.noTimes`): mzML does not require one, so the read is complete and the times are not shown.
    pub no_times: bool,
    /// The profile scans were read as centroids because their index would fill the disk (`readers_heavy`, `PROFILE_REDUCED`): the read is complete.
    pub reduced: bool,
}

impl Losses {
    /// `n` items declared and all read.
    pub const fn complete(n: usize) -> Losses {
        Losses {
            declared: n,
            read: n,
            cause: "",
            unit: "",
            traces: 0,
            rewidth: 0,
            headers: 0,
            members: 0,
            detectors: 0,
            no_times: false,
            reduced: false,
        }
    }
    /// `read` items of `declared`, missing for `cause` when fewer.
    pub fn of(declared: usize, read: usize, cause: &'static str) -> Losses {
        let declared = declared.max(read);
        Losses {
            declared,
            cause: if read < declared { cause } else { "" },
            ..Self::complete(read)
        }
    }
    /// The same read of a file that ends before its own end (`cut`): when every item it declares is there, what follows them is not (an index, a
    /// checksum, a closing tag), and the read says so.
    pub fn with_cut_end(self, cut: bool) -> Losses {
        if !cut || self.partial() {
            return self;
        }
        Losses {
            cause: TRUNCATED,
            traces: 1,
            ..self
        }
    }
    /// The same read with `spectra` spectra and `traces` chromatograms whose own data were damaged (an mzML parse): they stay in the file as rows with
    /// no points, so the spectra count as declared and not read, unless the read already misses items for another cause (that one keeps priority).
    pub fn with_damaged(self, spectra: usize, traces: usize) -> Losses {
        if spectra + traces == 0 || !self.cause.is_empty() {
            return self;
        }
        Losses {
            read: self.read.saturating_sub(spectra),
            cause: super::SPECTRUM_DAMAGED,
            traces,
            ..self
        }
    }
    /// The same read with `n` scans whose header lost values no instrument writes: the points are right, so `read` stays, but the read is partial
    /// (the header is data the user trusts) and, when no item is missing, its cause is `HEADER_DAMAGED`.
    pub fn with_headers(self, n: usize) -> Losses {
        Losses {
            headers: n,
            cause: if n > 0 && self.cause.is_empty() {
                HEADER_DAMAGED
            } else {
                self.cause
            },
            ..self
        }
    }
    /// The same read with `n` MRM traces whose masses the method does not say (`WIFF_NO_MASSES`): their points are right, so they count as `headers`.
    pub fn with_unnamed(self, n: usize) -> Losses {
        Losses {
            headers: n,
            cause: if n > 0 && self.cause.is_empty() {
                WIFF_NO_MASSES
            } else {
                self.cause
            },
            ..self
        }
    }
    /// The same read of a Thermo `.raw`, `rebuilt` when its run header was made again from the scan index: every scan then counts as one with a damaged
    /// header, and the cause is `HEADER_REBUILT` when no item is missing.
    pub fn with_rebuilt_header(self, rebuilt: bool) -> Losses {
        if !rebuilt {
            return self;
        }
        Losses {
            cause: if self.cause.is_empty() || self.cause == HEADER_DAMAGED {
                HEADER_REBUILT
            } else {
                self.cause
            },
            headers: self.read,
            ..self
        }
    }
    /// The same read of an archive with `n` members missing or damaged: the read is partial even when no spectrum lacks, for `cause`.
    pub fn with_members(self, n: usize, cause: &'static str) -> Losses {
        Losses {
            members: n,
            cause: if n > 0 { cause } else { self.cause },
            ..self
        }
    }
    /// The same read without `n` detectors the file declares: the scans are whole, so the cause is `DETECTOR_LOST` only when nothing else is missing.
    pub fn with_detectors(self, n: usize) -> Losses {
        Losses {
            detectors: n,
            cause: if n > 0 && self.cause.is_empty() {
                DETECTOR_LOST
            } else {
                self.cause
            },
            ..self
        }
    }
    /// The same read of a Bruker `.d`, `lost` when it holds a recalibration that cannot be used: every spectrum then has the m/z of the acquisition, which
    /// is said as a damaged header is, and the cause is `BRUKER_RECALIBRATION` when no item is missing.
    pub fn with_lost_recalibration(self, lost: bool) -> Losses {
        if lost {
            self.with_other_mz(BRUKER_RECALIBRATION)
        } else {
            self
        }
    }
    /// The same read with every m/z of another calibration than the one of the run, for `cause` (`BRUKER_RECALIBRATION`, `AGILENT_MASS_CAL`).
    pub fn with_other_mz(self, cause: &'static str) -> Losses {
        Losses {
            cause: if self.cause.is_empty() || self.cause == HEADER_DAMAGED {
                cause
            } else {
                self.cause
            },
            headers: self.read,
            ..self
        }
    }
    /// `n` spectra read at the width their bytes prove.
    pub fn with_rewidth(self, n: usize) -> Losses {
        Losses { rewidth: n, ..self }
    }
    /// The same read of a file whose scans state no retention time.
    pub fn with_no_times(self, no_times: bool) -> Losses {
        Losses { no_times, ..self }
    }
    /// Spectra whose own data were damaged (`with_damaged`): 0 when the read lost items for another cause.
    pub fn damaged(&self) -> usize {
        if self.cause == super::SPECTRUM_DAMAGED {
            self.lost()
        } else {
            0
        }
    }
    /// The same read with at least `spectra` damaged spectra and `traces` damaged chromatograms: a table that saw the headers and a parse that saw the
    /// arrays each know their own, the larger is kept (an item both saw is not counted twice).
    pub fn with_damaged_total(self, spectra: usize, traces: usize) -> Losses {
        if self.cause.is_empty() {
            return self.with_damaged(spectra, traces);
        }
        if self.cause != super::SPECTRUM_DAMAGED {
            return self;
        }
        Losses {
            read: self
                .read
                .saturating_sub(spectra.saturating_sub(self.lost())),
            traces: self.traces.max(traces),
            ..self
        }
    }
    /// The same counts, of MRM cycles.
    pub fn in_cycles(self) -> Losses {
        Losses {
            unit: CYCLES,
            ..self
        }
    }
    /// The same counts, of the streams of a container (a `.wiff` copy cut short that lost some; its spectra are all read).
    pub fn in_streams(self) -> Losses {
        Losses {
            unit: STREAMS,
            ..self
        }
    }
    /// The word of the unit in a line of text.
    pub fn unit_word(&self) -> &'static str {
        if self.unit == STREAMS {
            "streams of the container"
        } else if !self.unit.is_empty() {
            "MRM cycles"
        } else {
            "spectra"
        }
    }
    /// What `headers` counts and how many, in a line of text (`unit`: the word after the number of scans). The scans of a `.wiff` have no such header: there it is always the MRM traces with no masses.
    pub fn headers_text(&self, unit: &str) -> String {
        let wiff = [WIFF_NO_MASSES, WIFF_DIRECTORY, DAMAGED].contains(&self.cause);
        if wiff || self.unit == STREAMS {
            format!("transitions without masses: {}", self.headers)
        } else {
            format!("damaged headers: {}{unit}", self.headers)
        }
    }
    pub fn partial(&self) -> bool {
        self.read < self.declared
            || self.traces > 0
            || self.headers > 0
            || self.detectors > 0
            || self.members > 0
    }
    pub fn lost(&self) -> usize {
        self.declared - self.read
    }
    /// The stderr line of spectra read at the width their bytes prove, none when there are none.
    pub fn width_notice(&self, file: &std::path::Path) -> Option<String> {
        (self.rewidth > 0).then(|| {
            format!(
                "{ARRAY_WIDTH}: {}: {} {} read at the width their bytes prove, not the one the file says",
                file.display(),
                self.rewidth,
                self.unit_word()
            )
        })
    }
    /// The stderr line of a file whose scans state no retention time, none for any other.
    pub fn times_notice(&self, file: &std::path::Path) -> Option<String> {
        self.no_times
            .then(|| format!("{NO_TIMES}: {}: {NO_TIMES_TEXT}", file.display()))
    }
    /// The stderr line of a partial read of `file` (cause, file, spectra read of declared), none for a complete one.
    pub fn report(&self, file: &std::path::Path) -> Option<String> {
        let end = if self.cause == TRUNCATED {
            ", the file ends before the rest"
        } else if self.cause == AGILENT_NO_PEAKS {
            ", AcqData/MSPeak.bin is missing or empty"
        } else if self.cause == AGILENT_NO_PROFILE {
            ", AcqData/MSProfile.bin is missing or empty"
        } else if self.cause == SHIMADZU_PROFILE {
            ", the others are profile scans, not read yet"
        } else {
            ""
        };
        let traces = if self.traces > 0 {
            format!(", chromatograms or other parts damaged: {}", self.traces)
        } else {
            String::new()
        };
        let heads = if let Some(said) = self.other_mz() {
            said.to_string()
        } else if self.headers > 0 {
            format!(", {}", self.headers_text(""))
        } else {
            String::new()
        };
        let members = if self.members > 0 {
            format!(
                ", parts of the archive missing or damaged: {}",
                self.members
            )
        } else {
            String::new()
        };
        let detectors = if self.detectors > 0 {
            format!(", detectors not read: {}", self.detectors)
        } else {
            String::new()
        };
        let partial = self.partial().then(|| {
            if let Some((what, kept)) = super::spectra_kept(self.cause) {
                return format!(
                    "{}: {}: {what} in {} of {} spectra. {kept}{traces}{heads}{detectors}{members}.",
                    self.cause, file.display(), self.lost(), self.declared
                );
            }
            format!(
                "{}: {}: {} of {} {} read{end}{traces}{heads}{detectors}{members}",
                self.cause,
                file.display(),
                self.read,
                self.declared,
                self.unit_word()
            )
        });
        let lines: Vec<String> = [partial]
            .into_iter()
            .chain(self.notices(file))
            .flatten()
            .collect();
        (!lines.is_empty()).then(|| lines.join("\n"))
    }
    /// `{declared, read, cause}`: what the `source` of an index (`lost`) and the note of a file in the record of a run (`files`) say.
    pub fn note(&self) -> Value {
        let mut v = vec![
            ("declared".into(), Value::Num(self.declared as f64)),
            ("read".into(), Value::Num(self.read as f64)),
            ("cause".into(), Value::Str(self.cause.into())),
        ];
        if self.traces > 0 {
            v.push(("traces".into(), Value::Num(self.traces as f64)));
        }
        if self.rewidth > 0 {
            v.push(("rewidth".into(), Value::Num(self.rewidth as f64)));
        }
        if self.headers > 0 {
            v.push(("headers".into(), Value::Num(self.headers as f64)));
        }
        if self.members > 0 {
            v.push(("members".into(), Value::Num(self.members as f64)));
        }
        if self.detectors > 0 {
            v.push(("detectors".into(), Value::Num(self.detectors as f64)));
        }
        if self.no_times {
            v.push(("no_times".into(), Value::Bool(true)));
        }
        if self.is_reduced() {
            v.push(("reduced".into(), Value::Bool(true)));
        }
        Value::Obj(v)
    }
}

/// The data of a read with what it lost.
#[derive(Debug, Clone, PartialEq)]
pub struct ReadOutcome<T> {
    pub data: T,
    pub losses: Losses,
}

/// `Losses::unit` of an MRM sample: its blocks are cycles of transitions, not spectra.
pub const CYCLES: &str = "cycles";

/// `Losses::unit` of a container cut short that lost streams while every scan was read.
pub const STREAMS: &str = "streams";

/// Notice of the spectra of an mzML whose array label (32 or 64 bit) disagrees with its bytes: read at the width the bytes prove, nothing lost.
pub const ARRAY_WIDTH: &str = "warn.file.arrayWidth";

/// Notice of a file whose scans state no retention time, and what it says.
pub const NO_TIMES: &str = "warn.file.noTimes";
pub(super) const NO_TIMES_TEXT: &str = "the file states no retention time";

/// Cause of the scans an index lists beyond the end of its data file (`Reader::missing`).
pub const TRUNCATED: &str = "warn.file.truncated";

/// Cause of the scan blocks of a `.wiff.scan` whose head disagrees with the index row (`wiff::Record::damaged`): left out, never read as other scans.
pub const DAMAGED: &str = "warn.wiff.damaged";

/// Cause of the parts of a `.wiff` its own damaged directory hides (`Ole::damaged_entries`): traces, methods or samples that cannot be found.
pub const WIFF_DIRECTORY: &str = "warn.wiff.directory";
/// Cause of the MRM traces of a `.wiff` whose method is missing or damaged: read whole, with no Q1 and Q3.
pub const WIFF_NO_MASSES: &str = "warn.wiff.noMasses";

/// Cause of the scans of a Thermo `.raw` whose packet cannot be read (an index entry past the end of the file, a packet that does not decode): each keeps
/// its row with no points, the other scans are read.
pub const RAW_DAMAGED: &str = "warn.raw.damaged";

/// Cause of the scans of a Thermo `.raw` whose trailer holds a value no instrument writes: the scan is read, the value is left out of its header and
/// the field is named in `mzLab damaged header`.
pub const HEADER_DAMAGED: &str = "warn.raw.headerDamaged";

/// Cause of a Thermo `.raw` read whole though its run header is damaged: the scan numbers and the run range come from the scan index.
pub const HEADER_REBUILT: &str = "warn.raw.headerRebuilt";

/// Cause of a Thermo `.raw` whose scans are read and which lacks a detector it declares (a copy cut after the scans, a damaged detector block).
pub const DETECTOR_LOST: &str = "warn.raw.detectorLost";

/// Cause of the scans of an Agilent `.D` whose index record is damaged (no time, points outside the data file, a `data.ms` record that does not frame):
/// left out of the index, the others are read.
pub const AGILENT_DAMAGED: &str = "warn.agilent.damaged";

/// Cause of the scans and MRM visits of an Agilent `.D` that has only `MSProfile.bin`: their points are in the missing `MSPeak.bin`.
pub const AGILENT_NO_PEAKS: &str = "warn.agilent.noPeaks";

/// Cause of the profile scans of an Agilent `.D` that has only `MSPeak.bin`: their points are in the missing `MSProfile.bin`.
pub const AGILENT_NO_PROFILE: &str = "warn.agilent.noProfile";

/// Cause of the spectra of a Bruker `.d` whose frames lie past the end of a `*_bin` cut short.
pub const BRUKER_CUT_BIN: &str = "warn.file.brukerCutBin";

/// Cause of the spectra of a Bruker `.d` whose frame has no usable `MzCalibration`: their m/z cannot be computed, so they are left out.
pub const BRUKER_NO_CALIBRATION: &str = "warn.bruker.noCalibration";

/// Cause of a Bruker `.d` whose `Calibrator.ami` cannot be used (cut short, damaged, too large, no calibration of this run): every spectrum is read, with the m/z of the acquisition calibration.
pub const BRUKER_RECALIBRATION: &str = "warn.bruker.recalibration";

/// Cause of the scans a run lists without their scan event: the table of events was refused, the scans are read with level and polarity unknown.
pub const EVENTS_REFUSED: &str = "warn.raw.eventsRefused";

/// Cause of a read of an archive with a member whose bytes do not match the checksum of the ZIP: opened, but some values may be wrong.
pub const CHECKSUM: &str = "warn.file.checksum";

/// Cause of the scans of a Waters function whose `_FUNCnnn.DAT` is not in the folder, or of an archive (mzPeak) that lacks a member its index lists.
pub const MEMBER_MISSING: &str = "warn.file.memberMissing";

/// Cause of the scans of a Waters function whose DAT record width is none of the decoded ones.
pub const RECORD_WIDTH: &str = "warn.file.recordWidth";

/// Cause of the Waters scans left out as damaged: a record no acquisition writes, an index that does not match its DAT, a function the list or the
/// calibration lines of `_HEADER.TXT` lost.
pub const WATERS_DAMAGED: &str = "warn.waters.damaged";

/// Cause of the profile scans of a Shimadzu single quadrupole: whole in the file, left out because their records do not say the m/z of the samples.
pub const SHIMADZU_PROFILE: &str = "warn.shimadzu.profile";

/// The cause keys a reader may give: a key crossing a boundary as text (the readers module of the site) is given back as its constant.
pub fn cause_key(s: &str) -> Option<&'static str> {
    [
        TRUNCATED,
        super::INVALID_PEAK,
        super::UNREAD_LINES,
        DAMAGED,
        WIFF_DIRECTORY,
        WIFF_NO_MASSES,
        EVENTS_REFUSED,
        RAW_DAMAGED,
        HEADER_DAMAGED,
        HEADER_REBUILT,
        DETECTOR_LOST,
        MEMBER_MISSING,
        CHECKSUM,
        RECORD_WIDTH,
        WATERS_DAMAGED,
        AGILENT_DAMAGED,
        AGILENT_NO_PEAKS,
        AGILENT_NO_PROFILE,
        AGILENT_MASS_CAL,
        super::shown::SETTINGS_CUT,
        super::shown::START_DAMAGED,
        super::shown::TRAILER_LOST,
        BRUKER_CUT_BIN,
        BRUKER_NO_CALIBRATION,
        super::NO_CALIBRATION,
        BRUKER_RECALIBRATION,
        SHIMADZU_PROFILE,
        NO_ROOM,
        super::SPECTRUM_DAMAGED,
    ]
    .into_iter()
    .find(|k| *k == s)
}

/// Cause of an Agilent ion-mobility run whose `MSMassCal.bin` lost records: every frame is read, with the mean calibration of the ones left.
pub const AGILENT_MASS_CAL: &str = "warn.agilent.massCal";

/// Cause of the profile scans left out because the browser has no room for them (`Reader::leave_profiles`): whole in the file.
pub const NO_ROOM: &str = "warn.profile.noRoom";

/// `Reader::losses` of a reader that does not override it: the rows of `index_without_tic` plus the scans `missing` counts.
pub(super) fn default_losses<R: Reader + ?Sized>(r: &mut R, c: usize) -> Result<Losses> {
    let lacking = r.missing(c);
    let n = r.index_without_tic(c)?.len();
    Ok(Losses::of(n + lacking, n, TRUNCATED))
}

/// `default_losses` of a reader that knows whether its file ends before its own end.
pub fn losses_if_cut<R: Reader + ?Sized>(cut: bool, r: &mut R, c: usize) -> Result<Losses> {
    Ok(default_losses(r, c)?.with_cut_end(cut))
}

/// The reads of a `Reader` with what they lost.
pub trait ReadOutcomes {
    /// `index` with the losses of the sample.
    fn index_outcome(&mut self, c: usize) -> Result<ReadOutcome<&[ScanEntry]>>;
    /// `scan` with its points, all read.
    fn scan_outcome(&mut self, c: usize, k: usize) -> Result<ReadOutcome<Spectrum>>;
    /// `chromatograms` with the ones listed, all read.
    fn chromatograms_outcome(&mut self, c: usize) -> Result<ReadOutcome<Vec<ChromatogramEntry>>>;
}

impl<R: Reader + ?Sized> ReadOutcomes for R {
    fn index_outcome(&mut self, c: usize) -> Result<ReadOutcome<&[ScanEntry]>> {
        let losses = self.losses(c)?;
        Ok(ReadOutcome {
            data: self.index(c)?,
            losses,
        })
    }
    fn scan_outcome(&mut self, c: usize, k: usize) -> Result<ReadOutcome<Spectrum>> {
        let data = self.scan(c, k)?;
        Ok(ReadOutcome {
            losses: Losses::complete(data.mz.len()),
            data,
        })
    }
    fn chromatograms_outcome(&mut self, c: usize) -> Result<ReadOutcome<Vec<ChromatogramEntry>>> {
        let data = self.chromatograms(c)?;
        Ok(ReadOutcome {
            losses: Losses::complete(data.len()),
            data,
        })
    }
}
