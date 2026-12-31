//! The arrays of a chunk besides its main axis (the intensities, a charge): a plain list, numpress bytes or a coordinate grid.
//! One array may have several columns (a plain one and a transformed one); each row fills one of them.
use mzlab_core::error::Result;
use mzlab_core::numpress;

use super::signal::{to_bytes, ArrayDef, Signal, GRID};

impl Signal {
    /// True if the array of the transformed column `d` has a plain column too: a row uses one of the two.
    pub(super) fn has_plain(&self, d: &ArrayDef) -> bool {
        self.defs
            .iter()
            .any(|p| p.format == "chunk_secondary" && same_array(p, d))
    }

    /// The arrays of a chunk row besides the main axis: the columns that may hold each one, with their transform.
    fn extras(&self) -> Vec<Vec<(String, Option<String>)>> {
        let column = |d: &ArrayDef| (d.path.clone(), d.transform.clone());
        self.outputs()
            .into_iter()
            .skip(1)
            .map(|d| {
                let others = self.defs.iter().filter(|t| {
                    d.format == "chunk_secondary"
                        && t.format == "chunk_transform"
                        && same_array(d, t)
                });
                std::iter::once(d).chain(others).map(column).collect()
            })
            .collect()
    }

    /// The secondary arrays of each chunk (the intensities), decoded when they are numpress or on a grid.
    pub(super) fn secondary_rows(&mut self, g: usize, n: usize) -> Result<Vec<Vec<Vec<f64>>>> {
        let extras = self.extras();
        let mut second: Vec<Vec<Vec<f64>>> = vec![vec![Vec::new(); extras.len()]; n];
        for (k, columns) in extras.into_iter().enumerate() {
            for (path, transform) in columns {
                let rows = self.decoded(g, &path, transform.as_deref(), n)?;
                for (row, v) in second.iter_mut().zip(rows) {
                    if row[k].is_empty() {
                        row[k] = v;
                    }
                }
            }
        }
        Ok(second)
    }

    /// The values of one secondary column, a vector per row.
    fn decoded(
        &mut self,
        g: usize,
        path: &str,
        tr: Option<&str>,
        n: usize,
    ) -> Result<Vec<Vec<f64>>> {
        if tr == Some(GRID) {
            let rows = self.grid_rows(g, path, n)?;
            return rows
                .iter()
                .map(|r| r.kind.as_ref().map_or(Ok(Vec::new()), |_| r.decode(false)))
                .collect();
        }
        let rows = self.lists(g, path)?;
        let Some((codec, ..)) = tr.and_then(numpress::of_accession) else {
            return Ok(rows);
        };
        rows.into_iter()
            .map(|v| match v.is_empty() {
                true => Ok(v),
                false => numpress::decode(codec, &to_bytes(v), 0),
            })
            .collect()
    }
}

/// Two columns of the array index that hold the same array.
fn same_array(a: &ArrayDef, b: &ArrayDef) -> bool {
    a.array_type == b.array_type && a.name == b.name
}
