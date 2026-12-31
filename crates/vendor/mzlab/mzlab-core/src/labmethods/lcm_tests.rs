//! Invented events in the layout of `docs/agenti/method-shimadzu.md`; whole `.lcm` files are tested from the CLI (`tools/lcm_sintetico.py`).
use super::*;
use crate::labmethods::{document, is_kept, method_json, Lab};

fn block(size: usize, fields: &[(usize, &[u8])]) -> Vec<u8> {
    let mut b = vec![0u8; size];
    b[..4].copy_from_slice(&u32::try_from(size).unwrap().to_le_bytes());
    for (at, v) in fields {
        b[*at..*at + v.len()].copy_from_slice(v);
    }
    b
}

/// (Q1 and Q3 in ten-thousandths, dwell in tenths of ms, energy in mV)
type Row = (u32, u32, u32, i32);

struct Ev<'a> {
    name: &'a [u8],
    kind: u32,
    negative: u16,
    end_ms: u32,
    q: [u32; 4],
    settings: usize,
    rows: &'a [Row],
}

const MRM_EV: Ev = Ev {
    name: b"Alfa",
    kind: MRM,
    negative: 0,
    end_ms: 360_000,
    q: [1_000_000, 10_000_000, 1_000_000, 10_000_000],
    settings: 194,
    rows: &[
        (3_012_000, 1_111_000, 250, -18_000),
        (3_012_000, 934_000, 250, -26_999),
    ],
};

fn bytes(e: &Ev) -> Vec<u8> {
    let head = block(
        EVENT,
        &[
            (12, e.name),
            (144, &e.end_ms.to_le_bytes()),
            (148, &e.kind.to_le_bytes()[..2]),
            (150, &e.negative.to_le_bytes()),
        ],
    );
    let q: Vec<u8> = e.q.iter().flat_map(|v| v.to_le_bytes()).collect();
    let mut out = [
        head,
        block(e.settings, &[(e.settings - 100, &q)]),
        block(16, &[]),
        block(18, &[]),
        block(108, &[]),
    ]
    .concat();
    for (q1, q3, dwell, ce) in e.rows {
        out.extend(block(
            TRANSITION,
            &[
                (6, &q1.to_le_bytes()),
                (10, &q3.to_le_bytes()),
                (18, &dwell.to_le_bytes()),
                (98, &ce.to_le_bytes()),
            ],
        ));
    }
    out.extend(block(16, &[]));
    out
}

fn part(events: &[Ev]) -> Vec<u8> {
    let mut b = vec![0u8; 260];
    b[68] = 0;
    b[69] = 1; // the length of the header, 256
    b[254] = u8::try_from(events.len()).unwrap();
    events.iter().for_each(|e| b.extend(bytes(e)));
    b.truncate(b.len() - 4); // the closing block of the last event is cut in every file
    b
}

fn why(part: &[u8]) -> String {
    from_part("x.lcm", part)
        .unwrap_err()
        .params
        .iter()
        .find(|(k, _)| *k == "message")
        .unwrap()
        .1
        .clone()
}

#[test]
fn an_mrm_method_gives_its_transitions_the_polarities_and_the_run_time() {
    let neg = Ev {
        name: b"B\xE9ta",
        negative: 1,
        end_ms: 720_000,
        settings: 186,
        rows: &[(2_553_000, 1_376_000, 1000, 22_000)],
        ..MRM_EV
    };
    let m = from_part("x.lcm", &part(&[MRM_EV, neg])).unwrap();
    let rows: Vec<_> = m
        .experiments
        .iter()
        .flat_map(|e| match &e.kind {
            Kind::Mrm(t) => t
                .iter()
                .map(|t| (t.q1, t.q3, t.dwell, t.ce.unwrap(), t.name.as_str()))
                .collect::<Vec<_>>(),
            k => panic!("{k:?}"),
        })
        .collect();
    assert_eq!(
        rows,
        [
            (301.2, 111.1, 25.0, 18.0, "Alfa"),
            (301.2, 93.4, 25.0, 27.0, "Alfa"),
            (255.3, 137.6, 100.0, 22.0, "B\u{e9}ta")
        ]
    );
    assert_eq!(m.polarity, ["negative", "positive"]);
    assert_eq!((m.lc.unwrap().run_time, m.maker), (Some(12.0), "Shimadzu"));
}

#[test]
fn a_product_scan_has_its_precursor_its_range_and_its_energy() {
    for settings in SETTINGS {
        let e = Ev {
            kind: PRODUCT,
            settings,
            q: [4_025_000, 4_025_000, 600_000, 4_100_000],
            rows: &[(4_025_000, 4_025_000, 1000, -24_000)],
            ..MRM_EV
        };
        let m = from_part("x.lcm", &part(&[e])).unwrap();
        let Kind::Scan {
            range,
            ce,
            precursor,
            ..
        } = &m.experiments[0].kind
        else {
            panic!()
        };
        assert_eq!(
            (*range, ce.as_slice(), *precursor),
            (Some([60.0, 410.0]), &[24.0][..], Some(402.5))
        );
    }
}

#[test]
fn what_is_cut_or_not_known_is_refused_with_the_reason() {
    let two = part(&[MRM_EV, MRM_EV]);
    let one = 260 + bytes(&MRM_EV).len();
    assert_eq!(why(&two[..one]), "1 of 2 events");
    assert_eq!(
        why(&two[..one + 200]),
        "the spectrometer part is damaged at event 3"
    );
    assert_eq!(why(&two[..100]), "0 of 0 events");
    assert_eq!(
        why(&part(&[MRM_EV, Ev { kind: 3, ..MRM_EV }])),
        "event 2 is of a type that is not known yet (3)"
    );
    assert_eq!(
        why(&part(&[Ev {
            rows: &[],
            ..MRM_EV
        }])),
        "event 1 has no transition"
    );
    let mut still = two;
    still[260..264].fill(0); // a block of length 0 never ends
    assert_eq!(why(&still), "the spectrometer part is damaged at event 1");
}

#[test]
fn the_part_has_as_many_bytes_as_it_states() {
    let xml = |v: &str| {
        let t = format!("<UP Name=\"\u{e9}\"><UPD ID=\"Ifs\"><Val>1\t1\t00</Val></UPD><UPD ID=\"Mass\"><Val>{v}</Val></UPD></UP>");
        t.encode_utf16()
            .flat_map(u16::to_le_bytes)
            .collect::<Vec<u8>>()
    };
    assert_eq!(mass_part(&xml("3\t1\t0aFF10")).unwrap(), [10, 255, 16]);
    for (v, want) in [
        ("3\t1\t0aFF", "2 of 3 bytes of the spectrometer part"),
        ("3\t1\t0aZF10", "1 of 3 bytes of the spectrometer part"),
    ] {
        assert_eq!(mass_part(&xml(v)).unwrap_err().params[0].1, want);
    }
    assert_eq!(
        mass_part(b"<\0U\0").unwrap_err().params[0].1,
        "no spectrometer part in the method"
    );
}

/// The rows against a run: the same transitions agree, no diode-array row is invented, the instrument is of the same maker; the document says where it comes from.
#[test]
fn it_is_checked_like_the_other_methods() {
    let lab = Lab {
        name: "run.lcm".into(),
        res: Ok(from_part("run.lcm", &part(&[MRM_EV])).unwrap()),
    };
    let data = r#"{"file":"run.mzML","kind":"mrm","rt_max":5.99,"pda":false,"polarity":"positive","instrument":"LCMS-8060NX","transitions":[{"q1":301.2,"q3":111.1},{"q1":301.2,"q3":93.4}]}"#;
    let j = method_json(data, std::slice::from_ref(&lab), "run.mzML").unwrap();
    assert!(
        !j.contains(r#""status":"diff""#) && !j.contains("chk.pda"),
        "{j}"
    );
    assert!(
        j.contains(r#""method":"Shimadzu","data":"LCMS-8060NX","status":"ok""#),
        "{j}"
    );
    let doc = document(data, &[lab], "run.mzML").unwrap();
    assert!(doc.contains(r#""format":"shimadzu-lcm""#), "{doc}");
    assert!(is_kept("a.LCM") && !is_kept("a.lcd"));
}

#[test]
fn a_file_that_is_no_container_is_refused() {
    assert_eq!(
        Lab::read("x.lcm", b"text".to_vec()).res.unwrap_err(),
        "x.lcm is not an OLE2 file"
    );
}
