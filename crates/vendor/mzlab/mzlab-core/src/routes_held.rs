//! One `Routes` kept open between the calls of the lazy `.wasm` `raw` of the site (`mzlab-raw-wasm`): each request used to open the `.mzidx`
//! again, and parsing its scan table was most of a request on a DDA file (RAW-SIDECAR-INDEX). The app and the CLI hold their index already.
//! The page names the index by what changes when it is rebuilt (name, size, build stamp); a module keeps at most one.

use crate::error::Result;
use crate::idxread::{Index, ReadAt};
use crate::routes::Routes;

/// The last index a module opened and the key the page gave it (`None` = nothing held).
pub struct Held<R: ReadAt> {
    last: Option<(String, Routes<R>)>,
}

impl<R: ReadAt> Default for Held<R> {
    fn default() -> Self {
        Self { last: None }
    }
}

impl<R: ReadAt> Held<R> {
    /// `f` over the routes of the index of `size` bytes read by `reader`, with the polarity `pol` (as the engine's `set_polarity`). With the key of the
    /// index held, the index is not parsed again and only its reader is replaced (the held one may read a file handle of an older request).
    /// No key: opened for this call only, as before. A failure drops what is held, so a broken read is never served from memory.
    pub fn answer<T>(
        &mut self,
        key: Option<String>,
        size: u64,
        reader: R,
        pol: Option<i8>,
        f: impl FnOnce(&mut Routes<R>) -> Result<T>,
    ) -> Result<T> {
        let mut routes = match (self.last.take(), &key) {
            (Some((k, mut r)), Some(want)) if &k == want => {
                r.idx.r = reader;
                r
            }
            _ => Routes::new(Index::open(reader, size)?),
        };
        routes.pol = pol;
        let out = f(&mut routes);
        if let (Ok(_), Some(k)) = (&out, key) {
            self.last = Some((k, routes));
        }
        out
    }

    /// Lets the held index go (the page removed or replaced the file).
    pub fn forget(&mut self) {
        self.last = None;
    }

    /// Whether an index is held under `key` (tests).
    pub fn holds(&self, key: &str) -> bool {
        self.last.as_ref().is_some_and(|(k, _)| k == key)
    }
}
