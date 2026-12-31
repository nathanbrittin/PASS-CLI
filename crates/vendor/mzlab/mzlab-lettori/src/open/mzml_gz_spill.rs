//! Native inflate of a gzip member to a temp file read by offset (app and CLI), so memory stays flat and the inflated size is bounded by free disk
//! and by `gunzip::most` of the packed size, as on the page.
//! The file is removed when its `ReadAt` is dropped, on error too; a cut stream keeps what it inflated. The site streams to OPFS instead (`gz-flusso.js`).

use std::fs::{File, OpenOptions};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use mzlab_core::error::{Error, Result};
use mzlab_core::gunzip::{huge, most, Members};
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::{Member, Reader};

static SERIAL: AtomicU64 = AtomicU64::new(0);

/// The inflated bytes on disk; the file goes away with the value.
pub(super) struct Spill {
    pub(super) file: File,
    path: PathBuf,
}

impl ReadAt for Spill {
    fn read_at(&mut self, off: u64, buf: &mut [u8]) -> Result<()> {
        self.file.read_at(off, buf)
    }
}

impl Drop for Spill {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.path);
    }
}

/// Beside the index cache when `MZLAB_CACHE` names an existing folder, else the system temp folder.
pub(super) fn dir() -> PathBuf {
    match std::env::var_os("MZLAB_CACHE").map(PathBuf::from) {
        Some(d) if d.is_dir() => d,
        _ => std::env::temp_dir(),
    }
}

fn disk_full(detail: impl std::fmt::Display) -> Error {
    Error::new("err.file.diskFull").with("detail", detail)
}

/// Free bytes of the volume holding `dir` (unix and Windows; elsewhere unknown, and the write error is the orderly stop).
#[cfg(unix)]
fn free_bytes(dir: &Path) -> Option<u64> {
    use std::os::unix::ffi::OsStrExt;
    let c = std::ffi::CString::new(dir.as_os_str().as_bytes()).ok()?;
    let mut s: libc::statvfs = unsafe { std::mem::zeroed() };
    // SAFETY: `c` is a NUL-terminated path and `s` a writable statvfs.
    if unsafe { libc::statvfs(c.as_ptr(), &mut s) } != 0 {
        return None;
    }
    Some((s.f_bavail as u64).saturating_mul(s.f_frsize as u64))
}

#[cfg(windows)]
fn free_bytes(dir: &Path) -> Option<u64> {
    use std::os::windows::ffi::OsStrExt;
    #[link(name = "kernel32")]
    unsafe extern "system" {
        fn GetDiskFreeSpaceExW(
            dir: *const u16,
            free: *mut u64,
            all: *mut u64,
            left: *mut u64,
        ) -> i32;
    }
    let wide: Vec<u16> = dir.as_os_str().encode_wide().chain([0]).collect();
    let mut free = 0u64;
    let none = std::ptr::null_mut();
    // SAFETY: `wide` is a NUL-terminated path, `free` a writable number, and the other two results may be null.
    let ok = unsafe { GetDiskFreeSpaceExW(wide.as_ptr(), &mut free, none, none) };
    (ok != 0).then_some(free)
}

#[cfg(not(any(unix, windows)))]
fn free_bytes(_: &Path) -> Option<u64> {
    None
}

/// `err.run.output` when the volume of `dir`, or of its nearest folder that exists, has less than `need` bytes free.
pub fn room(dir: &Path, need: u64) -> Result<()> {
    let here = |d: &&Path| d.is_dir() || d.as_os_str().is_empty();
    let near = match dir.ancestors().find(here) {
        Some(d) if !d.as_os_str().is_empty() => d,
        _ => Path::new("."),
    };
    match free_bytes(near) {
        Some(free) if need > free => Err(Error::new("err.run.output").with(
            "detail",
            format!(
                "{}: {} MB needed, {} MB free",
                dir.display(),
                need.div_ceil(1 << 20),
                free >> 20
            ),
        )),
        _ => Ok(()),
    }
}

/// `room` for the index of sample `c` as `l` gives it and the scratch file of its build, asked before a scan is decoded for them.
pub fn index_room(l: &mut dyn Reader, c: usize, budget: usize, dir: &Path) -> Result<()> {
    match mzlab_core::readers_heavy::disk_bytes(l, c, budget)? {
        Some((index, scratch)) => room(dir, index + scratch),
        None => Ok(()),
    }
}

/// A stopped download has no trailer. Its last four bytes can be compressed
/// data, so charge the actual inflated bytes against the available space.
pub(super) fn inflate_in(m: Member, dir: &Path) -> Result<(Box<dyn ReadAt>, u64)> {
    let cap = most(m.dim);
    inflate_with_room(m, dir, free_bytes(dir), cap)
}

fn inflate_with_room(
    m: Member,
    dir: &Path,
    free: Option<u64>,
    cap: u64,
) -> Result<(Box<dyn ReadAt>, u64)> {
    let mut src = Members::new(std::io::BufReader::with_capacity(
        1 << 16,
        super::mzml_gz::Stream::new(m),
    ));
    write_spill(&mut src, create(0, dir)?, free, cap, |file, bytes| {
        file.write_all(bytes)
    })
}

/// An empty temp file of `dir` for `need` bytes: `err.file.diskFull` when the volume lacks the room.
pub(super) fn create(need: u64, dir: &Path) -> Result<Spill> {
    if need != 0
        && let Some(free) = free_bytes(dir).filter(|f| need > *f)
    {
        return Err(disk_full(format!(
            "{} MB needed, {} MB free",
            need >> 20,
            free >> 20
        )));
    }
    let path = dir.join(format!(
        "mzlab-gz-{}-{}.tmp",
        std::process::id(),
        SERIAL.fetch_add(1, Ordering::Relaxed)
    ));
    let file = OpenOptions::new()
        .read(true)
        .write(true)
        .create_new(true)
        .open(&path)
        .map_err(disk_full)?;
    Ok(Spill { file, path })
}

/// What `src` yields, written into a temp file of `dir` (`need` bytes asked of the disk, at most `cap` written); a cut stream keeps what it gave.
#[cfg(feature = "wrapped")]
pub(super) fn spill_in(
    src: &mut dyn Read,
    need: u64,
    cap: u64,
    dir: &Path,
) -> Result<(Box<dyn ReadAt>, u64)> {
    write_spill(
        src,
        create(need, dir)?,
        free_bytes(dir),
        cap,
        |file, bytes| file.write_all(bytes),
    )
}

fn write_spill(
    src: &mut dyn Read,
    mut spill: Spill,
    free: Option<u64>,
    cap: u64,
    mut write: impl FnMut(&mut File, &[u8]) -> std::io::Result<()>,
) -> Result<(Box<dyn ReadAt>, u64)> {
    let mut block = vec![0u8; 1 << 20];
    let mut total = 0u64;
    loop {
        match src.read(&mut block) {
            Ok(0) => break,
            Ok(n) => {
                if n as u64 > cap.saturating_sub(total) {
                    return Err(huge(cap));
                }
                if let Some(limit) = free
                    && n as u64 > limit.saturating_sub(total)
                {
                    return Err(disk_full(format!(
                        "inflated data exceeds {limit} available bytes"
                    )));
                }
                write(&mut spill.file, &block[..n]).map_err(disk_full)?;
                total += n as u64;
            }
            // a cut stream (download stopped) keeps what it inflated; the spectra it lacks are counted by `mancanti`
            Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof && total > 0 => break,
            Err(e) => return Err(Error::new("err.file.zlib").with("detail", e)),
        }
    }
    // nothing inflated (an empty file, the magic bytes or the header alone): the page's inflate refuses it so (`rust-carica.js` `inflate`)
    if total == 0 {
        return Err(Error::new("err.file.zlib").with("detail", "truncated"));
    }
    Ok((Box::new(spill), total))
}

pub(super) fn inflate(m: Member) -> Result<(Box<dyn ReadAt>, u64)> {
    inflate_in(m, &dir())
}

#[cfg(test)]
#[path = "mzml_gz_spill_tests.rs"]
mod tests;
