//! The levels of the records (catalogue < imported < user) and the archive that the engine holds between calls: the catalogue is loaded once, the records of the
//! user replace the catalogue ones with the same `id` (in the same place), the new ones follow.

use std::sync::Mutex;

use super::Molecule;

fn rank(m: &Molecule) -> usize {
    super::LEVELS
        .iter()
        .position(|l| *l == m.origin.kind)
        .unwrap_or(2)
}

/// The catalogue first, in its order, then the others; for an `id` that is in more places the highest level wins (the later of two equal ones), keeping the
/// place of the first.
pub fn merge(catalog: &[Molecule], others: &[Molecule]) -> Vec<Molecule> {
    let mut out: Vec<Molecule> = Vec::with_capacity(catalog.len() + others.len());
    let mut at = std::collections::HashMap::new();
    for m in catalog.iter().chain(others) {
        match at.get(&m.id) {
            Some(&k) if rank(m) >= rank(&out[k]) => out[k] = m.clone(),
            Some(_) => {}
            None => {
                at.insert(m.id.clone(), out.len());
                out.push(m.clone());
            }
        }
    }
    out
}

/// What `carica` leaves in the engine.
#[derive(Default)]
pub struct Archive {
    pub catalog: Vec<Molecule>,
    pub others: Vec<Molecule>,
    /// `merge(catalog, others)`.
    pub all: Vec<Molecule>,
    /// The entries of the contaminant lists the page or the CLI handed over (`load` with `lists`).
    pub lists: Vec<super::names::ListEntry>,
    /// The name index of `all` and `lists`, built at the first name search after a change.
    pub names: Option<super::names::Names>,
}

pub static ARCHIVE: Mutex<Archive> = Mutex::new(Archive {
    catalog: Vec::new(),
    others: Vec::new(),
    all: Vec::new(),
    lists: Vec::new(),
    names: None,
});

/// Runs `f` on the archive (a lock left by a panic is not an error).
pub fn con<R>(f: impl FnOnce(&mut Archive) -> R) -> R {
    f(&mut ARCHIVE.lock().unwrap_or_else(|e| e.into_inner()))
}

impl Archive {
    pub fn update(&mut self) {
        self.all = merge(&self.catalog, &self.others);
        self.names = None;
    }
}
