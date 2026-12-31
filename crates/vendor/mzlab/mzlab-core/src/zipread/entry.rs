//! One entry of a `.zip` unpacked into a sink, with its size and CRC-32 checked.

use std::io::{self, Write};

use miniz_oxide::inflate::stream::{inflate, InflateState};
use miniz_oxide::{DataFormat, MZError, MZFlush, MZStatus};

use super::{bad, inflate64, le, result, unxz, Entry, DEFLATE, DEFLATE64, OUT, STEP, XZ};
use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::pack_read::FileSink;
use crate::zip::Crc32;

/// Writes into the sink while counting, checking the CRC and refusing more than the entry declared (a bomb is stopped at the first byte over).
struct Fwd<'a> {
    sink: &'a mut dyn FileSink,
    n: u64,
    max: u64,
    crc: Crc32,
    err: Option<Error>,
}

impl Write for Fwd<'_> {
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        if self.n + b.len() as u64 > self.max {
            return Err(io::Error::other("bomb"));
        }
        if let Err(e) = self.sink.write(b) {
            self.err = Some(e);
            return Err(io::Error::other("sink"));
        }
        self.crc.update(b);
        self.n += b.len() as u64;
        Ok(b.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// Inflates `e` into `sink` under `path`: kept (`end(true)`) only when the size and the CRC-32 are the ones the directory names.
pub fn extract(
    src: &mut dyn ReadAt,
    len: u64,
    e: &Entry,
    path: &str,
    sink: &mut dyn FileSink,
) -> Result<()> {
    sink.begin(path)?;
    match run(src, len, e, sink) {
        Ok(()) => sink.end(true),
        Err(x) => {
            let _ = sink.end(false);
            Err(x)
        }
    }
}

/// Where the data of `e` starts, from its local header (the lengths of its name and extra field may differ from the directory's).
pub(super) fn data_start(src: &mut dyn ReadAt, len: u64, e: &Entry) -> Result<u64> {
    let mut h = [0u8; 30];
    if e.offset.checked_add(30).is_none_or(|x| x > len) {
        return Err(bad("truncated"));
    }
    src.read_at(e.offset, &mut h)?;
    if le(&h, 0, 4)? != 0x0403_4B50 {
        return Err(bad("local header"));
    }
    let start = e.offset + 30 + le(&h, 26, 2)? + le(&h, 28, 2)?;
    if start.checked_add(e.csize).is_none_or(|x| x > len) {
        return Err(bad("truncated"));
    }
    Ok(start)
}

/// The error of an entry that did not unpack.
fn failed(name: String, x: &io::Error) -> Error {
    if x.to_string() == "bomb" {
        Error::new("err.zip.bomb").with("name", name)
    } else if x.kind() == io::ErrorKind::Unsupported {
        Error::new("err.zip.unsupported").with("detail", x)
    } else {
        Error::new("err.zip.bad").with("detail", format!("{name}: {x}"))
    }
}

fn run(src: &mut dyn ReadAt, len: u64, e: &Entry, sink: &mut dyn FileSink) -> Result<()> {
    if let Some(done) = result::copy(src, len, e, sink) {
        return done;
    }
    let start = data_start(src, len, e)?;
    let name = e.name.clone();
    let mut f = Fwd {
        sink,
        n: 0,
        max: e.size,
        crc: Crc32::new(),
        err: None,
    };
    let (mut at, mut buf) = (0u64, vec![0u8; STEP]);
    let mut fail: Option<io::Error> = None;
    let mut ended = e.method != DEFLATE;
    let own = match e.method {
        DEFLATE64 if cfg!(feature = "deflate64") => inflate64::entry(src, start, e.csize, &mut f),
        XZ if cfg!(feature = "zip-xz") => unxz::entry(src, start, (e.csize, e.size), &mut f),
        _ => Ok(()),
    };
    if !matches!(e.method, 0 | DEFLATE) {
        (fail, at) = (own.err(), e.csize);
    }
    let mut st = InflateState::new_boxed(DataFormat::Raw);
    let mut o = vec![0u8; OUT];
    'read: while at < e.csize && fail.is_none() {
        let k = (e.csize - at).min(STEP as u64) as usize;
        src.read_at(start + at, &mut buf[..k])?;
        at += k as u64;
        if e.method == 0 {
            fail = f.write_all(&buf[..k]).err();
            continue;
        }
        let mut input = &buf[..k];
        // a piece of input may inflate to many output blocks; the bytes of every block are checked against the declared size as they come
        loop {
            let r = inflate(&mut st, input, &mut o, MZFlush::None);
            input = &input[r.bytes_consumed..];
            if let Err(x) = f.write_all(&o[..r.bytes_written]) {
                fail = Some(x);
                break 'read;
            }
            match r.status {
                Ok(MZStatus::StreamEnd) => {
                    ended = true;
                    break 'read;
                }
                Ok(_) | Err(MZError::Buf)
                    if (r.bytes_consumed > 0 || r.bytes_written > 0)
                        && (!input.is_empty() || r.bytes_written == o.len()) => {}
                Ok(_) | Err(MZError::Buf) => break,
                Err(x) => {
                    fail = Some(io::Error::other(format!("{x:?}")));
                    break 'read;
                }
            }
        }
    }
    if fail.is_none() && !ended {
        fail = Some(io::Error::other("the data ends before the stream does"));
    }
    if let Some(x) = f.err.take() {
        return Err(x);
    }
    if let Some(x) = fail {
        return Err(failed(name, &x));
    }
    if f.n != e.size {
        return Err(bad(&format!("{name}: size differs from the directory")));
    }
    if f.crc.value() != e.crc {
        return Err(Error::new("err.zip.crc").with("name", name));
    }
    Ok(())
}
