//! The fingerprints of the members taken beside the decoding of the scans (`with_parallel_prints`): a second thread natively, in place where no
//! thread can be spawned. The SHA-256 and SHA-1 are the ones `impronte` gives.

use super::impronte;
use crate::error::{Error, Result};
use crate::readers::FileSet;
use crate::upload::Fingerprint;

/// Native only: the fingerprints of the members are taken by a second thread (`recipe` makes its own file set, since a reader does not cross threads)
/// while `lavoro` decodes the scans. `lavoro` gets the function that waits for them (to hand to `index_reader_with`); the members of the set
/// it opens carry an empty SHA-1 (`without_sha1`): the table does not read it. SHA-256 and SHA-1 are the same as `impronte` gives.
#[cfg(not(target_arch = "wasm32"))]
pub fn with_parallel_prints<R>(
    recipe: impl FnOnce() -> Result<FileSet> + Send,
    job: impl FnOnce(&mut dyn FnMut() -> Result<Vec<Fingerprint>>) -> Result<R>,
) -> Result<R> {
    with_parallel_prints_then(recipe, |_| {}, job)
}

/// [`with_parallel_prints`], and `taken` hears the fingerprints on the hashing thread as soon as they are taken, before `job` asks for them (the
/// app opens the source of the sample with them while the scans are still decoded).
#[cfg(not(target_arch = "wasm32"))]
pub fn with_parallel_prints_then<R>(
    recipe: impl FnOnce() -> Result<FileSet> + Send,
    taken: impl FnOnce(&[Fingerprint]) + Send,
    job: impl FnOnce(&mut dyn FnMut() -> Result<Vec<Fingerprint>>) -> Result<R>,
) -> Result<R> {
    std::thread::scope(|s| {
        let mut h = Some(s.spawn(move || {
            let v = recipe().and_then(|mut fs| impronte(&mut fs));
            if let Ok(v) = &v {
                taken(v);
            }
            v
        }));
        let mut wait = || match h.take() {
            Some(h) => h
                .join()
                .unwrap_or_else(|_| Err(Error::new("error.workStopped").with("detail", "hash"))),
            None => Err(Error::new("error.workStopped").with("detail", "hash")),
        };
        job(&mut wait)
    })
}

/// WASI and the browser cannot spawn a thread: the fingerprints are taken in place when `lavoro` asks for them, the same bytes as the native build.
#[cfg(target_arch = "wasm32")]
pub fn with_parallel_prints<R>(
    recipe: impl FnOnce() -> Result<FileSet> + Send,
    job: impl FnOnce(&mut dyn FnMut() -> Result<Vec<Fingerprint>>) -> Result<R>,
) -> Result<R> {
    let mut recipe = Some(recipe);
    job(&mut || match recipe.take() {
        Some(r) => r().and_then(|mut fs| impronte(&mut fs)),
        None => Err(Error::new("error.workStopped").with("detail", "hash")),
    })
}
