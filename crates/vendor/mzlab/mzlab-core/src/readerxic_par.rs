//! `readerxic` on every core (native only; `docs/agenti/xic-before-index.md`): each thread opens its own reader (a reader does not cross threads)
//! and takes the next range of scans, in file order, so the trace fills from the left and what is shared is always a prefix of the whole answer.
//! Before a range is decoded its bytes are read in order in large blocks (`Warm`): on a cold external disk the small scattered reads of the scans
//! would cost ten times the read of the file in a row.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

use crate::error::{Error, Result};
use crate::readers::Reader;
use crate::readerxic::{Ask, Piece, Trace, Walker};

/// Scans of one range: small enough for the trace to grow many times a second, large enough for the rows of a range to cost nothing.
fn step_of(n: usize) -> usize {
    (n / 64).clamp(64, 2048)
}

/// What the threads share and a poll reads.
#[derive(Default)]
pub struct State {
    pub trace: Trace,
    waiting: BTreeMap<usize, Piece>,
    /// Scans of the sample, once a reader is open.
    pub total: Option<usize>,
    pub error: Option<Error>,
    pub done: bool,
    /// A reader left out something of the sample (`Reader::losses`): the file is cut or damaged.
    pub lost: bool,
}

/// One question being answered.
pub struct Job {
    pub ask: Ask,
    pub state: Mutex<State>,
    /// Set to leave the work at the next range.
    pub stop: AtomicBool,
    next: AtomicUsize,
}

impl Job {
    pub fn new(ask: Ask) -> Job {
        let state = State {
            trace: Trace::new(&ask),
            ..State::default()
        };
        Job {
            ask,
            state: Mutex::new(state),
            stop: AtomicBool::new(false),
            next: AtomicUsize::new(0),
        }
    }

    fn fail(&self, e: Error) {
        let mut s = self.state.lock().unwrap_or_else(|p| p.into_inner());
        s.error.get_or_insert(e);
        self.stop.store(true, Ordering::Relaxed);
    }

    fn one(
        &self,
        open: &(dyn Fn() -> Result<Box<dyn Reader>> + Sync),
        c: usize,
        warm: Option<&Warm>,
    ) -> Result<()> {
        let mut l = open()?;
        let walker = Walker::new(&mut *l, c)?;
        let n = walker.len();
        self.state
            .lock()
            .unwrap_or_else(|p| p.into_inner())
            .total
            .get_or_insert(n);
        let step = step_of(n);
        let mut files = warm.map(Warm::files);
        while !self.stop.load(Ordering::Relaxed) {
            let k0 = self.next.fetch_add(step, Ordering::Relaxed);
            if k0 >= n {
                break;
            }
            let k1 = (k0 + step).min(n);
            if let Some(f) = files.as_mut() {
                f.range(&mut *l, c, k0, k1);
            }
            let p = walker.piece(&mut *l, c, &self.ask, k0, k1)?;
            let mut s = self.state.lock().unwrap_or_else(|p| p.into_inner());
            s.waiting.insert(k0, p);
            while let Some(p) = {
                let at = s.trace.upto;
                s.waiting.remove(&at)
            } {
                s.trace.push(p);
            }
        }
        // asked once its scans are decoded: a damaged packet is counted there
        let lost = l.losses(c).map_or(true, |x| x.partial());
        self.state.lock().unwrap_or_else(|p| p.into_inner()).lost |= lost;
        Ok(())
    }

    /// Answers the question with `threads` readers (`open` makes one) and returns when it is done, failed or stopped.
    pub fn run(
        &self,
        open: &(dyn Fn() -> Result<Box<dyn Reader>> + Sync),
        c: usize,
        threads: usize,
        warm: Option<&Warm>,
    ) {
        std::thread::scope(|sc| {
            for _ in 0..threads.max(1) {
                sc.spawn(|| {
                    if let Err(e) = self.one(open, c, warm) {
                        self.fail(e);
                    }
                });
            }
        });
        let mut s = self.state.lock().unwrap_or_else(|p| p.into_inner());
        s.done = s.error.is_none() && s.total == Some(s.trace.upto);
    }
}

/// The members of the file set on the disk, to read the bytes of a range of scans in order before it is decoded.
pub struct Warm {
    pub paths: Vec<PathBuf>,
}

/// Bytes of one read of `Warm`.
const BLOCK: usize = 1 << 20;
/// A first block that arrives faster than this (bytes per second) is in memory already: the rest of the range is not read twice.
const IN_MEMORY: f64 = 1.5e9;

struct WarmFiles<'a> {
    w: &'a Warm,
    open: Vec<Option<File>>,
    buf: Vec<u8>,
}

impl Warm {
    fn files(&self) -> WarmFiles<'_> {
        WarmFiles {
            w: self,
            open: self.paths.iter().map(|_| None).collect(),
            buf: Vec::new(),
        }
    }
}

impl WarmFiles<'_> {
    /// Reads the bytes of the scans `k0..k1` of each member from the first to the last, in blocks; nothing is kept and a failure is not an error
    /// (the reader will say it).
    fn range(&mut self, l: &mut dyn Reader, c: usize, k0: usize, k1: usize) {
        let Ok(entries) = l.index_without_tic(c) else {
            return;
        };
        let mut spans: Vec<(usize, u64, u64)> = Vec::new();
        for p in entries.iter().take(k1).skip(k0).filter_map(|e| e.position) {
            let (m, a, b) = (
                usize::from(p.membro),
                p.offset,
                p.offset + u64::from(p.length),
            );
            match spans.iter_mut().find(|s| s.0 == m) {
                Some(s) => (s.1, s.2) = (s.1.min(a), s.2.max(b)),
                None => spans.push((m, a, b)),
            }
        }
        for (m, a, b) in spans {
            self.span(m, a, b);
        }
    }

    fn span(&mut self, m: usize, a: u64, b: u64) {
        let Some(path) = self.w.paths.get(m) else {
            return;
        };
        let Some(slot) = self.open.get_mut(m) else {
            return;
        };
        if slot.is_none() {
            *slot = File::open(path).ok();
        }
        let Some(f) = slot.as_mut() else {
            return;
        };
        if f.seek(SeekFrom::Start(a)).is_err() {
            return;
        }
        self.buf.resize(BLOCK, 0);
        let (mut left, mut first) = ((b - a) as usize, true);
        while left > 0 {
            let want = left.min(BLOCK);
            let t = Instant::now();
            let Some(chunk) = self.buf.get_mut(..want) else {
                return;
            };
            if f.read_exact(chunk).is_err() {
                return;
            }
            if first && want as f64 / t.elapsed().as_secs_f64().max(1e-9) > IN_MEMORY {
                return;
            }
            first = false;
            left -= want;
        }
    }
}
