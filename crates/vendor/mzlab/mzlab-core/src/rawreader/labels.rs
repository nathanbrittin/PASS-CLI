//! What an FT scan of a `.raw` says of each centroid beside its m/z and intensity: the charge, the flags, the resolution, the noise and the baseline.

use opentfraw::scan_data::{
    NoiseNode, Peak, ScanDataPacket, FLAG_EXCEPTION, FLAG_FRAGMENTED, FLAG_MERGED, FLAG_REFERENCE,
};

use super::extra::field;
use super::{Field, RawReader};
use crate::mzml::Extra;
use crate::scaninfo::{PEAK_FLAGS, PEAK_RESOLUTION};

/// The charge the instrument gave each of the `n` centroids of a scan (`MS:1000516`, 0 where it gave none); `None` when no peak has one.
pub(super) fn charges(l: &mut RawReader, scan: u32, n: usize) -> Option<Extra> {
    let z = l.raw.read_scan_labels(&mut l.src, scan).ok()?.charges;
    (z.len() == n && z.iter().any(|z| *z > 0.0)).then(|| Extra {
        index: 0,
        cv: "MS:1000516".to_string(),
        name: "charge array".to_string(),
        values: z.into_iter().map(f64::from).collect(),
    })
}

fn median(mut v: Vec<f32>) -> f32 {
    // hot path: per-point/per-peak sort, std is ~2x faster than sortc (docs/agenti/wasm-caps.md, «Ordinamenti std nei percorsi caldi»)
    #[allow(clippy::disallowed_methods)]
    v.sort_by(f32::total_cmp);
    v[v.len() / 2]
}

/// The noise and the baseline an FT scan carries (a piecewise-linear function of m/z, a few dozen nodes): `thermo:noise_function` holds every node as
/// `m/z,noise,baseline` joined by `;` (nothing is lost: the value at a peak is the interpolation), `thermo:noise` and `thermo:baseline` the median of the nodes
/// for a quick read. A scan without them (ion trap, SRM) gives nothing. The peaks are not touched.
fn noise_fields(nodes: &[NoiseNode]) -> Vec<Field> {
    if nodes.is_empty() {
        return Vec::new();
    }
    let function = nodes
        .iter()
        .map(|n| format!("{},{},{}", n.mz, n.noise, n.baseline))
        .collect::<Vec<_>>()
        .join(";");
    vec![
        field(
            "thermo:noise",
            median(nodes.iter().map(|n| n.noise).collect()),
            None,
            None,
        ),
        field(
            "thermo:baseline",
            median(nodes.iter().map(|n| n.baseline).collect()),
            None,
            None,
        ),
        field("thermo:noise_function", function, None, None),
    ]
}

/// The resolution the instrument gave each centroid of an FT scan, as `m/z:resolution` joined by `;` (`scaninfo` turns it into numbers); `None` for a scan
/// without them (ion trap, SRM).
fn resolution_field(p: &ScanDataPacket) -> Option<Field> {
    let given = p.resolutions.len() == p.peaks.len() && p.resolutions.iter().any(|r| *r > 0.0);
    let pairs = p.peaks.iter().zip(&p.resolutions);
    let text = |(k, r): (&Peak, &f32)| format!("{:.5}:{r:.0}", k.mz);
    given.then(|| {
        let list = pairs.map(text).collect::<Vec<_>>().join(";");
        field(PEAK_RESOLUTION, list, None, None)
    })
}

/// The peaks the instrument flagged, as `m/z:name+name` joined by `;`; `None` for a scan without one. The peaks themselves stay as they are.
fn flag_field(p: &ScanDataPacket) -> Option<Field> {
    let names = [
        (FLAG_EXCEPTION, "exception"),
        (FLAG_REFERENCE, "reference"),
        (FLAG_MERGED, "merged"),
        (FLAG_FRAGMENTED, "fragmented"),
    ];
    let of = |f: f32| {
        let on = names.iter().filter(|(bit, _)| f as u8 & bit != 0);
        on.map(|n| n.1).collect::<Vec<_>>().join("+")
    };
    let flagged = p.peaks.iter().zip(&p.flags).filter(|x| *x.1 > 0.0);
    let list: Vec<_> = flagged
        .map(|(k, f)| format!("{:.5}:{}", k.mz, of(*f)))
        .collect();
    (!list.is_empty()).then(|| field(PEAK_FLAGS, list.join(";"), None, None))
}

/// What the labels of scan `scan` add to its header: the noise nodes, the resolution and the flags of its peaks.
pub(super) fn fields(l: &mut RawReader, scan: u32) -> Vec<Field> {
    let Ok(p) = l.raw.read_scan_labels(&mut l.src, scan) else {
        return Vec::new();
    };
    let mut out = noise_fields(&p.noise_nodes);
    out.extend(resolution_field(&p));
    out.extend(flag_field(&p));
    out
}
