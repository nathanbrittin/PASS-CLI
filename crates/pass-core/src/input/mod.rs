//! Reading runs. The format is recognised from the content, not the file name,
//! and may be gzip-compressed: mzML, mzXML, mzData, ANDI-MS netCDF, MGF, MS1
//! and MS2. Vendor files (Thermo, Shimadzu) cannot be gzipped; vendor folders
//! and file pairs are a [`Folder`].
//!
//! A damaged or truncated file is an error, never a shorter run, as far as the
//! format lets that be told: MS1 and MS2 text files declare no length. A caller
//! may ask to read what is complete of a file that is cut off; a file damaged
//! elsewhere is refused all the same.
//!
//! Every reader returns `Some(reason)` when its input ran out before the run did.

mod folder;
mod mzml;
mod netcdf;
mod text;
mod thermo;
mod vendor;
mod xml;

use crate::{Error, RawSpectrum, Result};
use flate2::{read::MultiGzDecoder, Decompress, FlushDecompress, Status};
use std::io::{self, BufReader, Read, Seek};

pub use folder::{ByteSource, CachedSource, CallbackSource, Folder, LocalFile};

/// Where a run is read from: one file, or a vendor's folder or set of files.
pub trait RunSource {
    /// As [`read_run`]. A Bruker or Agilent folder is read whole or not at all.
    fn read_into(self, partial: bool, sink: &mut dyn FnMut(RawSpectrum) -> Result<()>) -> Result<RunInfo>;
}

impl<R: Read + Seek> RunSource for R {
    fn read_into(self, partial: bool, sink: &mut dyn FnMut(RawSpectrum) -> Result<()>) -> Result<RunInfo> {
        read_run(self, partial, sink)
    }
}

impl RunSource for Folder {
    fn read_into(self, partial: bool, sink: &mut dyn FnMut(RawSpectrum) -> Result<()>) -> Result<RunInfo> {
        folder::read(self, partial, sink)
    }
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ReadStats {
    /// Spectra with peaks.
    pub spectra: u32,
    /// MS1 and MS2 spectra without peaks.
    pub empty: u32,
    /// Spectra that are neither MS1 nor MS2 (never handed to a sink).
    pub other_level: u32,
}

/// What the file says about the run as a whole.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RunInfo {
    pub stats: ReadStats,
    /// Instrument model named in the file; never empty.
    pub instrument: Option<String>,
    /// The input was gzip-compressed.
    pub gzip: bool,
    /// Why only part of the run was read; `None` when all of it was.
    pub cut: Option<String>,
    /// What else the reader had to assume about the file.
    pub notes: Vec<String>,
}

const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];
/// Bytes inspected to recognise the format.
const HEAD_BYTES: usize = 16 * 1024;
const BUFFER_BYTES: usize = 64 * 1024;
/// Trailing non-whitespace bytes kept; must hold `</indexedmzML>`.
const TAIL_BYTES: usize = 32;

const READABLE: &str = "PASS reads mzML, mzXML, mzData, netCDF (.cdf), MGF, MS1, MS2, Thermo .raw and Shimadzu .lcd";

/// Usual file name extensions of the single-file formats, lower case; each may
/// be followed by `.gz`, except `raw` and `lcd`. Reading goes by content, not
/// by name.
pub const EXTENSIONS: [&str; 10] = [
    "mzml",
    "mzxml",
    "mzdata",
    "mzdata.xml",
    "cdf",
    "mgf",
    "ms1",
    "ms2",
    "raw",
    "lcd",
];

/// Calls `sink` once per non-empty MS1 or MS2 spectrum, in file order.
///
/// Returns `Error::Format` for anything that would otherwise yield silently
/// wrong or partial data: an unknown format, a truncated file, an undecodable
/// array, unequal m/z and intensity lengths, non-finite values.
///
/// Truncation is only detectable at the end of the input, so the sink may have
/// received spectra before an error is returned; discard them in that case.
pub fn read_peaks<R: Read + Seek>(reader: R, sink: &mut dyn FnMut(RawSpectrum)) -> Result<ReadStats> {
    let info = read_run(reader, false, &mut |spectrum| {
        if !spectrum.mz.is_empty() {
            sink(spectrum);
        }
        Ok(())
    })?;
    Ok(info.stats)
}

/// As [`read_peaks`], but `sink` also receives MS1 and MS2 spectra without
/// peaks, and may stop the reading with an error.
///
/// With `partial`, a file that is cut off gives the spectra it still holds in
/// full and `RunInfo::cut` says so. Without it that is an error, whose message
/// ends with how many spectra `partial` would give.
pub fn read_run<R: Read + Seek>(
    mut reader: R,
    partial: bool,
    sink: &mut dyn FnMut(RawSpectrum) -> Result<()>,
) -> Result<RunInfo> {
    let magic = read_prefix(&mut reader, thermo::MAGIC.len())?;
    let gzip = magic.starts_with(&GZIP_MAGIC);
    let mut output = Output {
        sink,
        stats: ReadStats::default(),
        instrument: None,
        notes: Vec::new(),
    };
    let cut = if magic == thermo::MAGIC {
        thermo::read(reader, &mut output)?
    } else if magic.starts_with(vendor::OLE_MAGIC) {
        vendor::read_file(reader, &mut output)?
    } else {
        let source = io::Cursor::new(magic).chain(reader);
        if gzip {
            read_document(Tracked::new(MultiGzDecoder::new(source), true), &mut output)
        } else {
            read_document(Tracked::new(source, false), &mut output)
        }?
    };
    output.finish(cut, partial, gzip)
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Format {
    Mzml,
    Mzxml,
    Mzdata,
    NetCdf,
    Mgf,
    /// MS1 or MS2 text.
    Msn,
}

fn read_document<R: Read>(mut source: Tracked<R>, output: &mut Output) -> Result<Option<String>> {
    const GZIP_CUT: &str = "the gzip data ends early; the file is truncated";
    let mut head = Vec::with_capacity(HEAD_BYTES);
    let filled = (&mut source).take(HEAD_BYTES as u64).read_to_end(&mut head);
    // A cut gzip stream still has what came out of it before the end.
    if !source.ends_early() || head.is_empty() {
        source.check()?;
        filled?;
    }
    let format = recognise(&head)?;

    // A parser turns read failures into syntax errors (or end of input), so the
    // recorded I/O error takes precedence over whatever it reports.
    let input = io::Cursor::new(head).chain(&mut source);
    let buffered = |input| BufReader::with_capacity(BUFFER_BYTES, input);
    let mut declared = None;
    let parsed = match format {
        Format::Mzml => mzml::read(input, output).map(|list| {
            declared = Some(list);
            None
        }),
        Format::Mzxml => xml::read_mzxml(buffered(input), output),
        Format::Mzdata => xml::read_mzdata(buffered(input), output),
        Format::NetCdf => netcdf::read(input, output),
        Format::Mgf => text::read_mgf(buffered(input), output),
        Format::Msn => text::read_msn(buffered(input), output),
    };
    // A gzip stream that ends early has handed the parser all there is.
    if source.ends_early() {
        return Ok(Some(GZIP_CUT.to_owned()));
    }
    source.check()?;
    let cut = parsed?;

    // The rest of a gzip stream carries its checksum.
    let rest = io::copy(&mut source, &mut io::sink());
    if source.ends_early() {
        return Ok(Some(GZIP_CUT.to_owned()));
    }
    source.check()?;
    rest?;

    match declared {
        Some(list) => list.verify(source.ends_with(b"</mzML>") || source.ends_with(b"</indexedmzML>")),
        None => Ok(cut),
    }
}

fn recognise(head: &[u8]) -> Result<Format> {
    if head.is_empty() {
        return Err(format_error("the file is empty"));
    }
    if head.starts_with(b"CDF\x01") || head.starts_with(b"CDF\x02") {
        return Ok(Format::NetCdf);
    }
    // Only a gzipped one reaches here: its reader must jump about in the file.
    if head.starts_with(thermo::MAGIC) {
        return Err(format_error("unpack the .raw file first; it cannot be read gzipped"));
    }
    if head.starts_with(vendor::OLE_MAGIC) {
        return Err(format_error("unpack the .lcd file first; it cannot be read gzipped"));
    }
    if head.starts_with(b"\x89HDF") {
        return Err(Error::Format(format!(
            "HDF5 files (mzMLb, mz5, netCDF-4) are not read; {READABLE}"
        )));
    }
    let unknown = || Error::Format(format!("the format of this file is not recognised; {READABLE}"));
    let mut rest = head.strip_prefix(b"\xef\xbb\xbf").unwrap_or(head).trim_ascii_start();
    if !rest.starts_with(b"<") {
        let lines = || {
            head.split(|&b| b == b'\n')
                .map(<[u8]>::trim_ascii)
                .filter(|line| !line.is_empty() && !b"#;!/".contains(&line[0]))
        };
        return if lines().any(|line| line.eq_ignore_ascii_case(b"BEGIN IONS")) {
            Ok(Format::Mgf)
        } else if lines()
            .next()
            .is_some_and(|line| matches!(line, [b'H' | b'S', b'\t' | b' ', ..]))
        {
            Ok(Format::Msn)
        } else {
            Err(unknown())
        };
    }
    loop {
        rest = rest.trim_ascii_start();
        let end: &[u8] = if rest.starts_with(b"<?") {
            b"?>"
        } else if rest.starts_with(b"<!--") {
            b"-->"
        } else if rest.starts_with(b"<!") {
            b">"
        } else {
            break;
        };
        match rest.windows(end.len()).position(|w| w == end) {
            Some(at) => rest = &rest[at + end.len()..],
            None => break,
        }
    }
    let is_element = |name: &[u8]| {
        rest.strip_prefix(name)
            .and_then(|after| after.first())
            .is_some_and(|&b| b == b'>' || b.is_ascii_whitespace())
    };
    if is_element(b"<mzML") || is_element(b"<indexedmzML") {
        Ok(Format::Mzml)
    } else if is_element(b"<mzXML") || is_element(b"<msRun") {
        Ok(Format::Mzxml)
    } else if is_element(b"<mzData") {
        Ok(Format::Mzdata)
    } else {
        Err(unknown())
    }
}

/// Where every reader puts its spectra: the checks and totals are the same for
/// all formats.
struct Output<'a> {
    sink: &'a mut dyn FnMut(RawSpectrum) -> Result<()>,
    stats: ReadStats,
    instrument: Option<String>,
    notes: Vec<String>,
}

impl Output<'_> {
    /// `raw.mz` may be in any order. A `tic` or `bpi` of NaN is computed.
    fn emit(&mut self, mut raw: RawSpectrum) -> Result<()> {
        let fail = |reason: String| Error::Format(format!("spectrum {} (scan {}): {reason}", raw.index, raw.scan));
        if raw.mz.len() != raw.intensity.len() {
            return Err(fail(format!(
                "{} m/z values but {} intensities",
                raw.mz.len(),
                raw.intensity.len()
            )));
        }
        if !raw.mz.iter().all(|v| v.is_finite()) {
            return Err(fail("an m/z value is not a finite number".to_owned()));
        }
        if !raw.intensity.iter().all(|v| v.is_finite()) {
            return Err(fail("an intensity is not a finite number".to_owned()));
        }
        if !raw.mz.is_sorted() {
            let mut peaks: Vec<(f64, f32)> = raw.mz.iter().copied().zip(raw.intensity).collect();
            peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
            (raw.mz, raw.intensity) = peaks.into_iter().unzip();
        }
        if !raw.tic.is_finite() {
            raw.tic = raw.intensity.iter().map(|&v| f64::from(v)).sum::<f64>() as f32;
        }
        if !raw.bpi.is_finite() {
            raw.bpi = raw.intensity.iter().copied().fold(0.0, f32::max);
        }
        if raw.mz.is_empty() {
            self.stats.empty += 1;
        } else {
            self.stats.spectra += 1;
        }
        (self.sink)(raw)
    }

    /// The result of a reading that stopped for `cut`, which only a caller who
    /// asked for a partial run accepts.
    fn finish(self, cut: Option<String>, partial: bool, gzip: bool) -> Result<RunInfo> {
        if let Some(reason) = &cut {
            let spectra = self.stats.spectra;
            if spectra == 0 {
                return Err(format_error(reason));
            }
            if !partial {
                return Err(Error::Format(format!("{reason}. {spectra} spectra can still be read")));
            }
        }
        Ok(RunInfo {
            stats: self.stats,
            instrument: self.instrument,
            gzip,
            cut,
            notes: self.notes,
        })
    }

    /// A spectrum that is neither MS1 nor MS2.
    fn skip(&mut self) {
        self.stats.other_level += 1;
    }
}

fn format_error(message: &str) -> Error {
    Error::Format(message.to_owned())
}

fn read_prefix(reader: &mut impl Read, len: usize) -> io::Result<Vec<u8>> {
    let mut prefix = Vec::with_capacity(len);
    reader.take(len as u64).read_to_end(&mut prefix)?;
    Ok(prefix)
}

/// Records what a parser cannot report: read errors and how the input ends.
struct Tracked<R> {
    inner: R,
    gzip: bool,
    error: Option<io::Error>,
    /// Last non-whitespace bytes seen, right-aligned.
    tail: [u8; TAIL_BYTES],
}

impl<R: Read> Tracked<R> {
    fn new(inner: R, gzip: bool) -> Self {
        Tracked {
            inner,
            gzip,
            error: None,
            tail: [0; TAIL_BYTES],
        }
    }

    fn check(&mut self) -> Result<()> {
        let Some(error) = self.error.take() else {
            return Ok(());
        };
        let corrupt = matches!(
            error.kind(),
            io::ErrorKind::InvalidData | io::ErrorKind::InvalidInput | io::ErrorKind::UnexpectedEof
        );
        Err(if self.gzip && corrupt {
            Error::Format(format!("the gzip data is truncated or corrupt ({error})"))
        } else {
            Error::Io(error)
        })
    }

    fn ends_with(&self, end: &[u8]) -> bool {
        self.tail.ends_with(end)
    }

    /// The compressed stream stopped before its end.
    fn ends_early(&self) -> bool {
        self.gzip
            && self
                .error
                .as_ref()
                .is_some_and(|e| e.kind() == io::ErrorKind::UnexpectedEof)
    }
}

impl<R: Read> Read for Tracked<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self.inner.read(buf) {
            Ok(n) => {
                let mut fresh = [0; TAIL_BYTES];
                let mut start = TAIL_BYTES;
                let last = buf[..n].iter().rev().filter(|b| !b.is_ascii_whitespace());
                for &b in last.take(TAIL_BYTES) {
                    start -= 1;
                    fresh[start] = b;
                }
                self.tail.copy_within(TAIL_BYTES - start.., 0);
                self.tail[start..].copy_from_slice(&fresh[start..]);
                Ok(n)
            }
            Err(e) if e.kind() == io::ErrorKind::Interrupted => Err(e),
            Err(e) => {
                let kind = e.kind();
                self.error = Some(e);
                Err(kind.into())
            }
        }
    }
}

/// Inflates a complete zlib stream; a truncated one is an error.
fn inflate(data: &[u8]) -> std::result::Result<Vec<u8>, String> {
    let corrupt = || "a binary array has truncated or corrupt zlib data".to_owned();
    let mut decoder = Decompress::new(true);
    let mut out = Vec::with_capacity(data.len() * 2 + 64);
    loop {
        let before = (decoder.total_in(), decoder.total_out());
        let status = decoder
            .decompress_vec(&data[before.0 as usize..], &mut out, FlushDecompress::None)
            .map_err(|_| corrupt())?;
        if status == Status::StreamEnd {
            return Ok(out);
        }
        if out.len() == out.capacity() {
            out.reserve(out.len());
        } else if (decoder.total_in(), decoder.total_out()) == before {
            return Err(corrupt());
        }
    }
}

fn numbers<const N: usize, T>(bytes: &[u8], value: impl Fn([u8; N]) -> T) -> std::result::Result<Vec<T>, String> {
    let (chunks, rest) = bytes.as_chunks::<N>();
    if !rest.is_empty() {
        return Err("a binary array ends in the middle of a number".to_owned());
    }
    Ok(chunks.iter().map(|&chunk| value(chunk)).collect())
}
