//! The HDF5 file of an acquisition: a table `DataSet` with the number of the scan and one column for each collector (`Beam1`), in ampere, and the name of the gas as an attribute.

use super::broken;
use crate::hdf5::value::{parse_type, Ty};
use crate::hdf5::File;
use mzlab_core::error::Result;
use mzlab_core::readers::Limits;

const TABLE: &str = "DataSet";

pub struct Points {
    pub gas: String,
    /// Rows the table says it has.
    pub declared: usize,
    pub scan: Vec<f64>,
    /// (collector, ampere at each scan).
    pub beams: Vec<(String, Vec<f64>)>,
}

/// A number of a row, little endian as the program runs on Windows.
fn number(ty: &Ty, b: &[u8]) -> Option<f64> {
    match (ty, b) {
        (
            Ty::Float {
                size: 8,
                big: false,
            },
            b,
        ) => Some(f64::from_le_bytes(b.try_into().ok()?)),
        (
            Ty::Float {
                size: 4,
                big: false,
            },
            b,
        ) => Some(f64::from(f32::from_le_bytes(b.try_into().ok()?))),
        (
            Ty::Int {
                size: 4,
                big: false,
                ..
            },
            b,
        ) => Some(f64::from(i32::from_le_bytes(b.try_into().ok()?))),
        _ => None,
    }
}

/// The table in `b`; of a cut copy, the rows before the cut.
pub fn read(b: Vec<u8>, limits: &Limits) -> Result<Points> {
    let size = b.len() as u64;
    let mut f = File::open(Box::new(b), size, limits)?;
    let at = f
        .lookup(TABLE)?
        .ok_or_else(|| broken("no table of points"))?;
    let gas = f
        .attributes(at, &|n| n == "Species")
        .unwrap_or_default()
        .into_iter()
        .find_map(|(_, v)| Some(v.ok()?.s().trim().to_string()))
        .unwrap_or_default();
    let mut ds = f.dataset_at(at, TABLE)?;
    let (
        Ty::Rec {
            size: wide,
            members,
        },
        _,
    ) = parse_type(&ds.type_msg, f.osz, 0)?
    else {
        return Err(broken("the table of points has no columns"));
    };
    let declared = ds.len;
    limits.ok_entries(declared)?;
    let raw = match f.read_raw(&mut ds, 0, declared) {
        Ok(all) => all,
        Err(_) => {
            let rows = (0..declared).map_while(|k| f.read_raw(&mut ds, k, 1).ok());
            rows.flatten().collect()
        }
    };
    let column = |(_, off, ty): &(String, usize, Ty)| -> Option<Vec<f64>> {
        let end = off + ty.size(0);
        raw.chunks_exact(wide)
            .map(|row| number(ty, row.get(*off..end)?))
            .collect()
    };
    let scan = members.iter().find(|m| m.0 == "Scan").and_then(column);
    let beams = members
        .iter()
        .filter(|m| m.0.starts_with("Beam"))
        .map(|m| Some((m.0.clone(), column(m)?)))
        .collect::<Option<Vec<_>>>();
    let (Some(scan), Some(mut beams)) = (scan, beams) else {
        return Err(broken("the columns of the table of points"));
    };
    beams.sort_by_key(|(n, _)| n[4..].parse::<u32>().unwrap_or(u32::MAX));
    Ok(Points {
        gas,
        declared: declared as usize,
        scan,
        beams,
    })
}
