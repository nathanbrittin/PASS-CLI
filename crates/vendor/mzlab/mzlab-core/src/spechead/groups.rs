//! The `referenceableParamGroup`s of a file for the shared header reader (`spechead`).

use super::Term;

/// The `referenceableParamGroup`s of a file, by id: a list, since a file has a handful (a hash map costs the `.wasm` modules a few KB).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Groups {
    list: Vec<(String, Vec<Term>)>,
    /// The file is a pre-1.0 draft with big-endian arrays: a chunk read alone does not see the root, so the header says it here.
    pub big_endian: bool,
}

impl Groups {
    pub fn new() -> Groups {
        Groups::default()
    }
    /// Group `id`; of a repeated id, the last one.
    pub fn get(&self, id: &str) -> Option<&Vec<Term>> {
        self.list
            .iter()
            .rev()
            .find(|(k, _)| k == id)
            .map(|(_, g)| g)
    }
    /// Adds group `id` (a repeated id hides the earlier one).
    pub fn insert(&mut self, id: String, g: Vec<Term>) {
        self.list.push((id, g));
    }
}
