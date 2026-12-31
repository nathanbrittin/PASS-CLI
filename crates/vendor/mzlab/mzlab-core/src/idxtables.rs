//! An `Index` from its tables: those read from a file (`Index::open`) or made in memory (`centroids::centroid_index`).

use std::sync::Arc;

use crate::idxread::{Index, ReadAt, Scan, Section};
use crate::json::Value;
use crate::layout::Layout;

/// The scans of an index, the section of each key and the sections.
pub(crate) type Tables = (Arc<Vec<Scan>>, Vec<(String, usize)>, Vec<Section>);

impl<R: ReadAt> Index<R> {
    /// The index with these tables over `r`, nothing read yet and no sums to check.
    pub(crate) fn of_tables(
        r: R,
        (scans, keys, sections): Tables,
        version: u32,
        (source, run): (Value, Value),
        layout: Layout,
    ) -> Self {
        let n = sections.len();
        Index {
            r,
            scans,
            keys,
            sections,
            version,
            source,
            run,
            cache: Vec::new(),
            arrays: vec![None; n],
            arrays_tick: vec![0; n],
            fences: vec![None; n],
            surveys: Vec::new(),
            only: None,
            cycles: Vec::new(),
            traced: Vec::new(),
            crcs: vec![f64::NAN; n * 10],
            layout,
            label: None,
            bin: None,
            joined: None,
            part: None,
            shared: Default::default(),
        }
    }
}
