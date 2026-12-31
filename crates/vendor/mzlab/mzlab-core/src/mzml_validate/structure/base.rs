//! Walk: the findings of the whole pass (`finish`) and the helpers every check uses.

use super::{Report, Walk, MAX_PROBLEMS};
use crate::mzml_validate::elements::push;
use crate::mzml_validate::index::Idx;
use crate::mzml_validate::{Item, Severity};
use crate::mzmlarray::Inflate;
use std::collections::HashSet;

impl<'a> Walk<'a> {
    pub(super) fn new(sink: &'a mut dyn FnMut(Item)) -> Self {
        Walk {
            probs: Vec::new(),
            counted: 0,
            errors: 0,
            warnings: 0,
            unlisted: 0,
            stack: Vec::new(),
            cvs: HashSet::new(),
            ids: HashSet::new(),
            cur: None,
            arr: None,
            idx: Idx::default(),
            inf: Inflate::new(),
            text: String::new(),
            cap: false,
            spectra: 0,
            chroms: 0,
            root: None,
            sink,
        }
    }

    pub(super) fn path(&self) -> String {
        self.stack
            .iter()
            .fold(String::new(), |s, f| s + "/" + &f.label)
    }

    pub(super) fn err(&mut self, path: &str, code: &'static str, message: String) {
        push(&mut self.probs, Severity::Error, path, code, message);
    }

    pub(super) fn fatal(&mut self, message: String) {
        let path = self.path();
        self.err(&path, "xml", message);
    }

    /// Counts the new findings and leaves out the warnings past the limit; true when the errors reach it.
    pub(super) fn limit(&mut self) -> bool {
        while let Some(p) = self.probs.get(self.counted) {
            if p.severity == Severity::Error {
                self.errors += 1;
            } else if self.warnings < MAX_PROBLEMS {
                self.warnings += 1;
            } else {
                self.unlisted += 1;
                self.probs.remove(self.counted);
                continue;
            }
            self.counted += 1;
        }
        self.errors >= MAX_PROBLEMS
    }

    pub(super) fn finish(mut self, stopped: bool) -> Report {
        if !stopped {
            if !self.stack.is_empty() {
                // a file cut short stops at its first fault like any other XML error: the index checks of a half file only repeat it
                self.fatal(format!(
                    "unexpected end of file with {} elements open",
                    self.stack.len()
                ));
            } else {
                if self.root.is_none() {
                    self.err("", "required", "no mzML or indexedmzML element".into());
                }
                let mut out = Vec::new();
                self.idx.check(&mut out);
                self.probs.append(&mut out);
            }
        }
        if self.unlisted > 0 {
            let message = format!("{} more warnings not listed", self.unlisted);
            push(&mut self.probs, Severity::Warning, "", "limit", message);
        }
        Report {
            problems: self.probs,
            unlisted: self.unlisted,
            spectra: self.spectra,
            chromatograms: self.chroms,
            indexed: self.idx.present,
        }
    }
}
