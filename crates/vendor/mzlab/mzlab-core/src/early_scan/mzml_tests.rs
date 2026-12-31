//! Scans of made-up mzML files read before the index, against the table and the spectra of the same file.
use super::*;
use crate::json::{parse, Value};
use crate::mzmlwrite::{Header, MzmlWriter};

/// One spectrum: level, polarity, time, and for an MS2 its ion.
type Made = (u8, i8, f64, Option<f64>);

fn file(scans: &[Made]) -> (Vec<u8>, Vec<Spectrum>) {
    let mut w = MzmlWriter::new(Vec::new(), &Header::default()).unwrap();
    w.open_spectra(scans.len()).unwrap();
    let made: Vec<Spectrum> = scans
        .iter()
        .enumerate()
        .map(|(k, &(level, polarity, rt, precursor))| Spectrum {
            index: k,
            id: format!("controllerType=0 controllerNumber=1 scan={}", k + 11),
            level,
            polarity,
            rt,
            precursor,
            filter: match precursor {
                Some(p) => format!("FTMS + p ESI d Full ms2 {p:.4}@hcd35.00 [50.0000-400.0000]"),
                None => "FTMS + p ESI Full ms [100.0000-800.0000]".into(),
            },
            mz: vec![111.25, 115.5 + k as f64],
            intensity: vec![2.5 + k as f32, 6.25],
            ..Default::default()
        })
        .collect();
    for s in &made {
        w.spectrum(s).unwrap();
    }
    w.close_spectra().unwrap();
    (w.finish().unwrap(), made)
}

fn table(file: &mut Vec<u8>) -> Table {
    let size = file.len() as u64;
    let made = crate::upload::prepare(file, size, "made.mzML").unwrap();
    Table::new(size, &made.table.scans_json).unwrap()
}

fn head(packet: &[u8]) -> Value {
    let n = u32::from_le_bytes(packet[..4].try_into().unwrap()) as usize;
    parse(&packet[4..4 + n]).unwrap()
}

fn num(h: &Value, key: &str) -> Option<f64> {
    h.get(key).and_then(Value::f64)
}

const DDA: [Made; 7] = [
    (1, 1, 1.0, None),
    (2, 1, 1.01, Some(231.5)),
    (2, 1, 1.02, Some(347.25)),
    (1, 1, 1.25, None),
    (1, 1, 1.25, None),
    (2, 1, 1.26, Some(412.75)),
    (1, 1, 1.5, None),
];

#[test]
fn a_survey_is_the_spectrum_of_its_row() {
    let (mut f, made) = file(&DDA);
    let t = table(&mut f);
    // two surveys at the same time are two rows
    for k in [3, 4] {
        let s = &made[k];
        let e = ScanEntry {
            id: s.id.clone(),
            rt: s.rt,
            livello: 1,
            polarita: 1,
            tic: 0.0,
            base_peak: None,
            filtro: s.filter.clone(),
            precursore: None,
            position: None,
        };
        assert_eq!(
            t.scan(&mut f, k).unwrap(),
            super::super::bytes_of(&e, k, DDA.len(), s)
        );
    }
    assert_eq!(t.nearest(1.2), Some(3));
    assert_eq!(t.nearest(f64::NAN), None);
    assert!(t.scan(&mut f, 1).is_none(), "an MS2 is not a survey");
    assert!(t.scan(&mut f, 7).is_none());
}

#[test]
fn a_row_of_any_level_and_size_is_the_one_of_the_short_path() {
    let (mut f, made) = file(&DDA);
    let t = table(&mut f);
    assert_eq!(t.row(&mut f, 3).unwrap(), t.scan(&mut f, 3).unwrap());
    let h = head(&t.row(&mut f, 5).unwrap());
    assert_eq!(
        ["k", "level", "n"].map(|k| num(&h, k)),
        [Some(5.0), Some(2.0), Some(2.0)]
    );
    assert_eq!(h.get("id").and_then(Value::str), Some(made[5].id.as_str()));
    assert_eq!(t.row(&mut f, 7).unwrap_err().key, "err.scan.outside");
    // more points than the short path decodes
    let n = MAX_POINTS + 1;
    let long = Spectrum {
        mz: (0..n).map(|i| 100.0 + i as f64 / 1024.0).collect(),
        intensity: vec![3.5; n],
        ..made[0].clone()
    };
    let mut w = MzmlWriter::new(Vec::new(), &Header::default()).unwrap();
    w.open_spectra(1).unwrap();
    w.spectrum(&long).unwrap();
    w.close_spectra().unwrap();
    let mut f = w.finish().unwrap();
    let t = table(&mut f);
    assert!(t.scan(&mut f, 0).is_none());
    let b = t.row(&mut f, 0).unwrap();
    assert_eq!(num(&head(&b), "n"), Some(n as f64));
    assert_eq!(b[b.len() - 8..], 3.5f64.to_le_bytes());
}

#[test]
fn the_products_of_a_survey_are_the_ones_the_table_ties_to_it() {
    let (mut f, _) = file(&DDA);
    let t = table(&mut f);
    let h = head(&t.child(&mut f, 0, None).unwrap());
    assert_eq!(
        ["k", "parent", "level", "scans", "no", "prec"].map(|k| num(&h, k)),
        [
            Some(1.0),
            Some(0.0),
            Some(2.0),
            Some(7.0),
            Some(12.0),
            Some(231.5)
        ]
    );
    assert_eq!(h.get("parentSource").and_then(Value::str), Some("table"));
    // as `/api/scan`: the activation and energy of the table, never the ones of the filter (this file states no energy)
    let row = &t.scans[1];
    assert_eq!(h.get("act").and_then(Value::str), row.act.as_deref());
    assert_eq!(num(&h, "ce"), row.collision_energy);
    assert_eq!(h.get("nce").and_then(Value::bool), Some(true));
    assert_eq!(
        num(&head(&t.child(&mut f, 0, Some(2)).unwrap()), "prec"),
        Some(347.25)
    );
    assert_eq!(
        num(&head(&t.child(&mut f, 4, None).unwrap()), "k"),
        Some(5.0)
    );
    // no product, the product of another survey, a survey, a product as parent, past the end
    for (p, k) in [
        (3, None),
        (6, None),
        (0, Some(5)),
        (0, Some(3)),
        (0, Some(0)),
        (1, None),
        (9, None),
        (0, Some(9)),
    ] {
        assert!(t.child(&mut f, p, k).is_none(), "{p} {k:?}");
    }
}

/// `n` cycles of a survey and one MS2 per window.
fn rows(n: usize, windows: &[(f64, f64)], parent: bool, polarity: i64) -> Vec<u8> {
    let mut v = Vec::new();
    for c in 0..n {
        let k = v.len();
        let rt = c as f64 * 0.1;
        v.push(format!(
            "[0,9,1,{rt},1,5,null,null,\"\",false,null,null,null,null,null,null,null,null,null,\"\",null]"
        ));
        for (lo, hi) in windows {
            let (p, mid) = (
                if parent { k.to_string() } else { "null".into() },
                (lo + hi) / 2.0,
            );
            v.push(format!("[9,18,2,{rt},{polarity},5,{mid},20,\"\",false,{p},[{lo},{hi}],\"CID\",null,null,null,null,null,null,\"\",null]"));
        }
    }
    format!("[{}]", v.join(",")).into_bytes()
}

#[test]
fn only_a_file_shown_with_its_products_ties_them() {
    let wide = [(400.0, 420.0), (420.0, 440.0), (440.0, 460.0)];
    let list = [(300.5, 301.5), (454.5, 455.5), (688.5, 689.5)];
    let tied = |v: Vec<u8>| Table::new(99, &v).unwrap().tied;
    assert!(tied(rows(20, &wide, true, 1)), "DIA under its surveys");
    assert!(!tied(rows(20, &wide, false, 1)), "DIA with no parent");
    assert!(!tied(rows(20, &list, true, 1)), "PRM");
    assert!(tied(rows(1, &list, true, 1)), "DDA");
    assert!(!tied(rows(3, &[], true, 1)), "full scan");
}

struct NoRead;
impl ReadAt for NoRead {
    fn read_at(&mut self, _: u64, _: &mut [u8]) -> crate::Result<()> {
        panic!("unexpected read")
    }
}

#[test]
fn a_product_of_the_other_polarity_or_a_bad_range_is_not_read() {
    let list = [(300.5, 301.5)];
    let t = Table::new(99, &rows(1, &list, true, -1)).unwrap();
    assert!(t.tied && t.child(&mut NoRead, 0, None).is_none());
    let row = |a: &str| {
        format!("[[{a},1,0,1,5,null,null,\"\",false,null,null,null,null,null,null,null,null,null,\"\",null]]")
    };
    for (size, a) in [
        (8, "0,9"),
        (99, "9,8"),
        (99, "9,9"),
        (1 << 30, "0,10000000"),
    ] {
        let t = Table::new(size, row(a).as_bytes()).unwrap();
        assert!(t.scan(&mut NoRead, 0).is_none(), "{a}");
    }
    assert!(Table::new(99, row("null,9").as_bytes()).is_none());
    assert!(Table::new(99, b"[[0,9").is_none());
}

#[test]
fn a_draft_or_a_huge_array_waits_for_the_index() {
    let mut old = b"<mzML version='0.99.2'>".to_vec();
    let n = old.len() as u64;
    assert!(modern(&mut old, n).is_none());
    // a prefix cut inside a character is still read
    let mut cut = "<mzML version='1.1.0'>é".as_bytes().to_vec();
    let n = cut.len() as u64 - 1;
    assert!(modern(&mut cut, n).is_some());
    let huge =
        b"<spectrum defaultArrayLength='999999999'><binaryDataArray/><binaryDataArray/></spectrum>";
    assert!(point_count(huge).is_none());
}
