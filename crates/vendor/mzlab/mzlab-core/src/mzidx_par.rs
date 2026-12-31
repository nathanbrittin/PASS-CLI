//! The scan table and pass 1 of the `.mzidx` of one vendor sample with the scans decoded on several threads (INDEX-RANGES-PARALLEL): each thread opens
//! its own reader (a reader does not cross threads) and decodes runs of `RUN` scans with their row extras; this thread takes them back in scan order and
//! does what the serial build does (`mzidx_reader::rows_before`), so the table, the groups, the spill file and the `.mzidx` are the same bytes.
//! A scan whose decoding fails or changes what the worker's reader counts as lost is decoded again here, by the caller's reader, as the serial build does.

use crate::error::Result;
use crate::readers::{Format, Reader};
#[cfg(not(target_arch = "wasm32"))]
pub(crate) use threads::rows_before;

/// The readers of the other threads: `open` makes a reader of the same file set, wrapped as the caller's own (centroids included), on the thread
/// that uses it; `decoders` of them (0: the serial build). Besides them the build takes the caller's thread and one for the rows.
pub struct Par<'f> {
    pub open: &'f (dyn Fn() -> Result<Box<dyn Reader>> + Sync),
    pub decoders: usize,
}

/// Fewest threads that make the build faster: with one decoder the three threads only hand the scans to one another (measured, `docs/agenti/measurements-speed.md`).
pub const MIN_THREADS: usize = 4;

/// Threads asked for by the caller (`mzlab-cli file index --threads`); 0: the cores of the machine.
static THREADS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

/// Sets the threads the next builds of this process take (`decoders`); 0 gives back the cores of the machine.
pub fn set_threads(n: usize) {
    THREADS.store(n, std::sync::atomic::Ordering::Relaxed);
}

/// The decoders of a build on this machine: `decoders_for` the threads asked (`set_threads`), else its cores.
pub fn decoders() -> usize {
    let asked = THREADS.load(std::sync::atomic::Ordering::Relaxed);
    let cores = std::thread::available_parallelism().map_or(1, |n| n.get());
    decoders_for(if asked > 0 { asked } else { cores })
}

/// The decoders for a build given `threads` (`budget_auto::native_threads`, `--threads`): all but the caller's and the rows' thread, none below `MIN_THREADS`.
pub fn decoders_for(threads: usize) -> usize {
    if threads >= MIN_THREADS {
        threads - 2
    } else {
        0
    }
}

/// True for the formats whose reader gives the same scan whatever it decoded before (no state a scan changes but the damaged ones, which
/// `losses` shows): the Thermo `.raw`, the Agilent `.d` and the SCIEX `.wiff`, whose reader takes the base peak of a scan decoded elsewhere
/// (`Reader::decoded_elsewhere`) for its BPC. Others keep the serial build.
pub fn decodes_alone(f: Format) -> bool {
    matches!(f, Format::ThermoRaw | Format::AgilentD | Format::SciexWiff)
}

/// A reader asked for centroids (`centroid`) estimates its parameters by itself, and one estimate per worker would keep many full profile spectra
/// beyond the decoder queue budget: it stays serial. The readers of a too heavy run (`readers_heavy`) share one estimate (`Reader::share`).
pub fn parallel_reader(format: Format, centroid: bool) -> bool {
    !centroid && decodes_alone(format)
}

/// The threads: native builds only (the browser has none, and the `.wasm` modules do not carry this code).
#[cfg(not(target_arch = "wasm32"))]
mod threads;

/// Only one build with decoder threads (`decodes_alone`) may claim the process-wide decoder budget at a time.
/// The guard spans decoding and is released on every return path. The other
/// builds need no decoder queues and do not contend for this slot.
static DECODER_SLOT: std::sync::Mutex<()> = std::sync::Mutex::new(());

/// A live Flow worker can be cancelled while another file is still decoding.
fn acquire_slot(
    stop: Option<&std::sync::atomic::AtomicBool>,
) -> Result<std::sync::MutexGuard<'static, ()>> {
    use std::sync::TryLockError;
    let Some(stop) = stop else {
        return Ok(DECODER_SLOT.lock().unwrap_or_else(|e| e.into_inner()));
    };
    loop {
        if stop.load(std::sync::atomic::Ordering::Relaxed) {
            return Err(crate::error::Error::new("err.flow.cancelled"));
        }
        match DECODER_SLOT.try_lock() {
            Ok(slot) => return Ok(slot),
            Err(TryLockError::Poisoned(e)) => return Ok(e.into_inner()),
            Err(TryLockError::WouldBlock) => {
                std::thread::sleep(std::time::Duration::from_millis(20))
            }
        }
    }
}

/// Hold the returned guard until the index writer finishes. Keep room for the
/// serial reader, each worker's scan table and its queue of decoded spectra.
#[must_use = "keep the decoder slot through the index build"]
pub fn fit_readers(
    par: &mut Option<Par<'_>>,
    reader: &mut dyn Reader,
    sample: usize,
    peaks: usize,
    cap: usize,
    stop: Option<&std::sync::atomic::AtomicBool>,
) -> Result<Option<std::sync::MutexGuard<'static, ()>>> {
    let Some(p) = par else {
        return Ok(None);
    };
    let slot = acquire_slot(stop)?;
    let scans = reader.index(sample)?.len();
    p.decoders = fitting(p.decoders, scans, peaks, cap, reader.worker_cache_bytes());
    Ok(Some(slot))
}

// Limit the point buffers a worker can send. Larger scans are decoded by the caller.
const RUN: usize = 16;
const SCAN_BYTES: usize = 4 * 1024 * 1024;
const QUEUED: usize = 6 * RUN * SCAN_BYTES;

fn fitting(requested: usize, scans: usize, peaks: usize, cap: usize, cache: usize) -> usize {
    // The caller and each independent decoder retain their own RAW logs and trailer cache.
    let base = crate::estimate::reader_index_bytes(scans, peaks, 1).saturating_add(cache);
    let per_reader = crate::estimate::table_bytes(scans)
        .saturating_add(QUEUED)
        .saturating_add(cache);
    let n = requested.min(cap.saturating_sub(base) / per_reader);
    if n < MIN_THREADS - 2 {
        0
    } else {
        n
    }
}

#[test]
fn workers_share_the_budget_left_by_the_serial_reader() {
    let scans = 1_500_000;
    let base = crate::estimate::reader_index_bytes(scans, 0, 1);
    let reader = crate::estimate::table_bytes(scans) + QUEUED;
    assert!(fitting(32, 512, 0, 1 << 30, 0) <= 2);
    assert_eq!(fitting(30, scans, 0, base + reader, 0), 0);
    assert_eq!(fitting(30, scans, 0, base + 2 * reader, 0), 2);
    assert_eq!(fitting(2, 1, 0, usize::MAX, 0), 2);
    assert_eq!(fitting(30, usize::MAX, 0, usize::MAX, 0), 0);
}

#[test]
fn raw_trailer_groups_count_for_the_caller_and_each_decoder() {
    let peaks = 256 << 20;
    let cache = 512 << 20;
    assert_eq!(fitting(2, 64, peaks, 1 << 30, 0), 2);
    assert_eq!(fitting(2, 64, peaks, 1 << 30, cache), 0);
    let cap = crate::estimate::reader_index_bytes(64, peaks, 1)
        + 2 * (crate::estimate::table_bytes(64) + QUEUED)
        + 3 * cache;
    assert_eq!(fitting(2, 64, peaks, cap - 1, cache), 0);
    assert_eq!(fitting(2, 64, peaks, cap, cache), 2);
    assert_eq!(fitting(2, 64, peaks, usize::MAX, usize::MAX), 0);
}

#[test]
#[cfg(all(feature = "thermo", target_pointer_width = "64"))]
fn large_raw_error_logs_reduce_the_decoder_count() {
    let log = (1 << 24) * size_of::<opentfraw::error_log::ErrorEntry>();
    let fit = |bytes| fitting(6, 96, 256 << 20, 3072 << 20, bytes);
    assert_eq!(fit(0), 6);
    assert_eq!(fit(log), 2);
}

#[test]
fn centroid_estimators_are_not_duplicated() {
    assert!(!parallel_reader(Format::ThermoRaw, true));
    assert!(parallel_reader(Format::ThermoRaw, false));
}

#[test]
fn cancellation_releases_a_waiter_before_the_current_build_finishes() {
    use std::sync::atomic::{AtomicBool, Ordering};
    use std::time::Duration;
    let owner = acquire_slot(None).unwrap();
    let stop = AtomicBool::new(false);
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::scope(|scope| {
        let signal = &stop;
        scope.spawn(move || {
            let result = acquire_slot(Some(signal)).err().map(|e| e.key);
            let _ = tx.send(result);
        });
        stop.store(true, Ordering::Relaxed);
        let result = rx.recv_timeout(Duration::from_secs(2));
        drop(owner);
        assert_eq!(result.unwrap(), Some("err.flow.cancelled"));
    });
}
