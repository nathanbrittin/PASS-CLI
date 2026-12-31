// The tests of transport/extra.rs: the extras the module writes are the ones the engine reads, field by field.
use super::*;

fn full() -> SpectrumExtra {
    #[cfg_attr(not(feature = "precursori"), allow(unused_mut))]
    let mut e = SpectrumExtra {
        sim: true,
        observed: false,
        no_window: true,
        beam: true,
        untimed: true,
        window: Some((50.0, 0.1 + 0.2)),
        ce: Some(35.5),
        iso_half: None,
        tic: Some(1e300),
        declustering: Some(-20.0),
        fill_ms: Some(20.0),
        preset: Some(3),
        charge: Some(-2),
        ic: 2,
        combination: Some(573),
        rt_end: Some(0.1 + 0.7),
        product: Some(147.25),
        product_half: Some(0.35),
        params: vec![
            ("a \"q\"\né".into(), String::new()),
            ("b".into(), "1".into()),
        ],
        arrays: vec![crate::mzml::Extra {
            index: 0,
            cv: "MS:1000516".into(),
            name: "charge array".into(),
            values: vec![1.0, 2.5, -3.0],
        }],
        #[cfg(feature = "mobility")]
        frame: Some(Frame {
            mz: vec![100.25, 100.25, 0.1 + 0.2],
            intensity: vec![3.0, 4.0, 5.5].into(),
            mobility: Column::of(vec![1.25, 1.125, 0.7]),
            array: crate::mzmlwrite::DRIFT_ARRAY,
            curve: None,
        }),
        base_peak: Some((200.25, 7.0)),
        ..SpectrumExtra::default()
    };
    #[cfg(feature = "precursori")]
    {
        e.precursors = vec![
            Precursore {
                selected_mz: Some(445.12),
                charge: Some(-2),
                intensity: None,
                iso_target: Some(445.5),
                iso_lower: Some(0.7),
                iso_upper: Some(0.8),
                activation: vec![(
                    "MS:1000422".into(),
                    "beam-type collision-induced dissociation".into(),
                )],
                energy: Some(("MS:1000138".into(), 30.0)),
                spectrum_ref: Some("scan=1".into()),
                ms_level: Some(2),
            },
            Precursore::default(),
        ];
        e.scan_params = vec![CvPar::new("MS:1000927", "ion injection time", 12.5)
            .with_unit("UO:0000028", "millisecond")];
        e.cv_params = vec![CvPar::new("MS:1000000", "x", "")];
    }
    e
}

#[test]
fn the_extras_cross_field_by_field() {
    for e in [full(), SpectrumExtra::default()] {
        let back = decode_extra(&encode_extra(&e)).unwrap();
        assert_eq!(format!("{back:?}"), format!("{e:?}"));
    }
}

#[test]
fn a_cut_or_swollen_block_is_a_broken_answer() {
    let b = encode_extra(&full());
    for n in 0..b.len() {
        assert_eq!(
            decode_extra(&b[..n]).unwrap_err().key,
            "err.module.reply",
            "cut at {n}"
        );
    }
    // a count larger than the block
    let mut big = encode_extra(&SpectrumExtra::default());
    // the array count is the last four bytes before the instrument configuration byte, the fill time, the experiment and the charge (9 bytes each)
    let at = big.len() - 32;
    big[at..at + 4].copy_from_slice(&u32::MAX.to_le_bytes());
    assert!(decode_extra(&big).is_err());
}

#[test]
fn an_array_of_a_late_scan_crosses_whole() {
    // the scan index is a value, not a length: it may be larger than the bytes left in the block
    let e = SpectrumExtra {
        arrays: vec![crate::mzml::Extra {
            index: 100_000,
            cv: "MS:1000517".into(),
            name: "signal to noise array".into(),
            values: vec![4.0],
        }],
        ..SpectrumExtra::default()
    };
    assert_eq!(decode_extra(&encode_extra(&e)).unwrap().arrays, e.arrays);
}
