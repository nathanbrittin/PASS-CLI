//! The points of a spectrum with an ion mobility array, for the mzML that is written and for the mobility map (`SpectrumExtra::frame`): the parser adds
//! the points of equal m/z, as the readers of the makers' files do, and keeps the points of the file beside them.
use mzlab_core::mzml::{add_equal_mz, Extra, Mobility, Spectrum};
use mzlab_core::mzmlwrite::{Column, Frame, DRIFT_ARRAY, MOBILITY_ARRAYS};

/// The frame of `s`, whose bytes are `xml`, from its mobility `m`; `None` when `m` has no value for each point. A file that orders its points by
/// mobility gives one m/z in several places: `s` and its `extras` come out ascending with each m/z once.
pub(super) fn take(
    s: &mut Spectrum,
    extras: &mut [Extra],
    m: Mobility,
    xml: &[u8],
) -> Option<Frame> {
    let mob = m.values?;
    let (mz, y) = m.apart.unwrap_or_else(|| {
        let y = (0..s.mz.len()).map(|i| s.intensity_f64(i)).collect();
        (s.mz.clone(), y)
    });
    if mz.is_empty() || mz.len() != mob.len() || mz.len() != y.len() {
        return None;
    }
    let order = crate::order::ascending(mz.len(), &|i| mz[i]);
    if order.is_some() {
        crate::order::sort_points(s, extras);
        let mut points = (
            std::mem::take(&mut s.mz),
            std::mem::take(&mut s.intensity),
            s.wide.take(),
            extras
                .iter_mut()
                .map(|e| (String::new(), std::mem::take(&mut e.values)))
                .collect(),
        );
        add_equal_mz(&mut points);
        for (e, (_, v)) in extras.iter_mut().zip(points.3) {
            e.values = v;
        }
        (s.mz, s.intensity, s.wide) = (points.0, points.1, points.2);
    }
    let at = |k: usize| order.as_ref().map_or(k, |o| o[k]);
    let column = |v: &[f64]| Column::of((0..v.len()).map(|k| v[at(k)]).collect());
    Some(Frame {
        intensity: column(&y),
        mobility: column(&mob),
        array: array_of(xml),
        curve: None,
        mz: (0..mz.len()).map(|k| mz[at(k)]).collect(),
    })
}

/// Which mobility array the spectrum `xml` has (its place in `MOBILITY_ARRAYS`).
fn array_of(xml: &[u8]) -> u8 {
    let text = String::from_utf8_lossy(xml);
    let list = text.find("<binaryDataArrayList").map_or("", |a| &text[a..]);
    let place = |t: &(&str, &str)| list.find(&format!("accession=\"{}\"", t.0));
    let Some((k, at)) = (0..)
        .zip(MOBILITY_ARRAYS.iter().map(place))
        .find_map(|(k, at)| Some((k, at?)))
    else {
        return 0;
    };
    // the generic term in ms is a drift time: its unit stays
    let from = list[..at].rfind('<').unwrap_or(0);
    let tag = list[from..].split('>').next().unwrap_or("");
    let drift = usize::from(DRIFT_ARRAY);
    match MOBILITY_ARRAYS[k].0 == MOBILITY_ARRAYS[drift].0 && tag.contains("\"UO:0000028\"") {
        true => DRIFT_ARRAY,
        false => k as u8,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn points_in_the_order_of_the_ramp_give_a_frame_by_mz() {
        let mut s = Spectrum {
            mz: vec![100.0, 200.0, 100.0, 150.0],
            intensity: vec![1.0, 2.0, 4.0, 8.0],
            ..Spectrum::default()
        };
        let mut extras = [Extra {
            values: vec![5.0, 6.0, 7.0, 8.0],
            ..Extra::default()
        }];
        let m = Mobility {
            values: Some(vec![0.75, 0.75, 1.5, 1.5]),
            ..Mobility::default()
        };
        let xml = b"<spectrum><binaryDataArrayList><cvParam accession=\"MS:1002477\"/>";
        let f = take(&mut s, &mut extras, m, xml).unwrap();
        assert_eq!(f.mz, [100.0, 100.0, 150.0, 200.0]);
        assert_eq!(f.intensity, vec![1.0, 4.0, 8.0, 2.0].into());
        assert_eq!(f.mobility, vec![0.75, 1.5, 1.5, 0.75].into());
        assert_eq!((f.term().0, f.unit()), ("MS:1002477", "ms"));
        assert_eq!(s.mz, [100.0, 150.0, 200.0]);
        assert_eq!(s.intensity, [5.0, 8.0, 2.0]);
        assert_eq!(extras[0].values, [5.0, 8.0, 6.0]);
    }

    #[test]
    fn the_generic_array_in_ms_keeps_its_unit() {
        let of = |unit: &str| {
            array_of(format!("<spectrum><binaryDataArrayList><cvParam accession=\"MS:1003007\" value=\"\"{unit}/>").as_bytes())
        };
        let frame = |array| Frame {
            array,
            ..Frame::default()
        };
        let (ms, none) = (frame(of(" unitAccession=\"UO:0000028\"")), frame(of("")));
        assert_eq!((ms.term().0, ms.unit()), ("MS:1003007", "ms"));
        assert_eq!((none.term().0, none.unit()), ("MS:1003007", ""));
    }

    #[test]
    fn a_scan_with_one_mobility_has_no_frame() {
        let m = Mobility {
            scan: Some((1.25, "k0")),
            ..Mobility::default()
        };
        assert_eq!(take(&mut Spectrum::default(), &mut [], m, b""), None);
    }
}
