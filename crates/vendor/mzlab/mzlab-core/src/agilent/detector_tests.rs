//! Invented detector files, built as the layouts in `docs/agenti/agilent-detectors.md` say.

use std::sync::Arc;

use super::*;

fn wide(b: &mut [u8], at: usize, s: &str) {
    b[at] = s.len() as u8;
    for (k, c) in s.bytes().enumerate() {
        b[at + 1 + 2 * k] = c;
    }
}

fn put(b: &mut [u8], at: usize, v: &[u8]) {
    b[at..at + v.len()].copy_from_slice(v);
}

/// Three wavelengths (200, 202, 204 nm) at a factor of 0.5.
fn uv(rows: &[(u32, [i32; 3])], declared: u32) -> Vec<u8> {
    let mut b = vec![0u8; UV_DATA];
    put(&mut b, 0, b"\x03131");
    put(&mut b, 0x116, &declared.to_be_bytes());
    put(&mut b, 0xC0D, &0.5f64.to_be_bytes());
    wide(&mut b, 0xC15, "mAU");
    for (ms, y) in rows {
        let mut body = Vec::new();
        let mut last = 0i32;
        for v in y {
            match i16::try_from(v - last).ok().filter(|d| *d != i16::MIN) {
                Some(d) => body.extend(d.to_le_bytes()),
                None => {
                    body.extend(i16::MIN.to_le_bytes());
                    body.extend(v.to_le_bytes());
                }
            }
            last = *v;
        }
        b.extend(UV_KIND.to_le_bytes());
        b.extend(((UV_HEAD + body.len()) as u16).to_le_bytes());
        b.extend(ms.to_le_bytes());
        for w in [4000u16, 4080, 40] {
            b.extend(w.to_le_bytes());
        }
        b.extend([0u8; 8]);
        b.extend(body);
    }
    b
}

fn head(version: &str, unit: &str, says: &str, ends: [[u8; 4]; 2]) -> Vec<u8> {
    let mut b = vec![0u8; CH_DATA];
    b[0] = version.len() as u8;
    put(&mut b, 1, version.as_bytes());
    put(&mut b, 0x11A, &ends[0]);
    put(&mut b, 0x11E, &ends[1]);
    wide(&mut b, 0x104C, unit);
    wide(&mut b, 0x1075, says);
    put(&mut b, 0x1274, &1.0f64.to_be_bytes());
    put(&mut b, 0x127C, &0.25f64.to_be_bytes());
    b
}

const ROWS: [(u32, [i32; 3]); 3] = [
    (60_000, [10, 20, -30]),
    (120_000, [4, 100_004, 100_000]),
    (180_000, [-2, 0, 2]),
];

#[test]
fn the_uv_spectra_are_read_with_their_wavelengths() {
    // what follows the last record is the table of the times
    let mut b = uv(&ROWS, 3);
    b.extend([0x44, 0, 0xa0, 5, 1, 0, 0, 0, 0x10, 0, 0, 0]);
    let u = Uv::read(Arc::new(b)).unwrap();
    assert_eq!(u.lost, 0);
    let t = u.trace();
    assert_eq!((t.id.as_str(), t.kind), ("DAD TWC", ChromKind::Pda));
    assert_eq!(t.time, [1.0, 2.0, 3.0]);
    assert_eq!(t.intensity, [0.0, 100_004.0, 0.0]);
    let m = u.matrix();
    assert_eq!(m.wavelengths_nm, [200.0, 202.0, 204.0]);
    assert_eq!((m.wl_step_nm, m.duration_min), (2.0, 2.0));
    assert_eq!(
        m.matrix_mau,
        [5.0, 10.0, -15.0, 2.0, 50_002.0, 50_000.0, -1.0, 0.0, 1.0]
    );
    assert_eq!(m.twc_mau, t.intensity);
}

#[test]
fn a_damaged_or_cut_uv_file_keeps_the_spectra_that_read() {
    let whole = uv(&ROWS, 3);
    let cut = Uv::read(Arc::new(whole[..whole.len() - 4].to_vec())).unwrap();
    assert_eq!((cut.time.len(), cut.lost), (2, 1));
    // the second record on other wavelengths: left out, the third stays
    let mut other = whole.clone();
    let second = UV_DATA + UV_HEAD + 6;
    put(&mut other, second + 8, &5000u16.to_le_bytes());
    let u = Uv::read(Arc::new(other)).unwrap();
    assert_eq!((u.trace().time, u.lost), (vec![1.0, 3.0], 1));
    assert_eq!(u.matrix().matrix_mau.len(), 6);
    // a record longer than its values
    let mut long = whole.clone();
    put(&mut long, UV_DATA + 12, &80u16.to_le_bytes());
    assert!(Uv::read(Arc::new(long)).is_none());
    for n in 0..whole.len() {
        let _ = Uv::read(Arc::new(whole[..n].to_vec()));
    }
    assert!(Uv::read(Arc::new(b"\x0231".to_vec())).is_none());
}

#[test]
fn a_trace_of_version_130() {
    let ends = [(-1000i32).to_be_bytes(), 2000i32.to_be_bytes()];
    let mut b = head("130", "mAU", "DAD A, Sig=254,4 Ref=off", ends);
    // two blocks: 8, 6 and then a value in full, one less than that
    b.extend([0x10, 2, 0, 8, 0xff, 0xfe]);
    b.extend([0x10, 2, 0x80, 0, 0, 1, 0, 0, 0xff, 0xff, 0, 0]);
    let (t, lost) = signal("dad1A.ch", &b).unwrap();
    assert_eq!(t.id, "DAD1A: Sig=254,4 Ref=off");
    assert_eq!(
        (t.kind, t.unit.as_str(), lost),
        (ChromKind::Pda, "mAU", None)
    );
    assert_eq!(t.intensity, [3.0, 2.5, 16385.0, 16384.75]);
    let ms: Vec<f64> = t.time.iter().map(|m| (m * 60000.0).round()).collect();
    assert_eq!(ms, [-1000.0, 0.0, 1000.0, 2000.0]);
    // a cut one has no length to place its points on: it is refused, at any byte
    for n in 0..b.len() {
        assert!(signal("dad1A.ch", &b[..n]).is_err(), "{n}");
    }
}

/// `head` with the time between two points, `a` / `b` seconds.
fn stepped(mut b: Vec<u8>, a: u16, of: u16) -> Vec<u8> {
    put(&mut b, 0x101A, &a.to_be_bytes());
    put(&mut b, 0x101C, &of.to_be_bytes());
    b
}

fn millis(t: &Chromatogram) -> Vec<f64> {
    t.time.iter().map(|m| (m * 60000.0).round()).collect()
}

#[test]
fn a_cut_trace_of_version_130_keeps_its_times() {
    let ends = [(-1000i32).to_be_bytes(), 2000i32.to_be_bytes()];
    let mut b = stepped(head("130", "mAU", "", ends), 1, 1);
    b.extend([0x10, 4, 0, 8, 0xff, 0xfe, 0, 2, 0, 4, 0, 0]);
    let (t, lost) = signal("dad1A.ch", &b).unwrap();
    assert_eq!(
        (millis(&t), lost),
        (vec![-1000.0, 0.0, 1000.0, 2000.0], None)
    );
    let (t, lost) = signal("dad1A.ch", &b[..b.len() - 5]).unwrap();
    assert_eq!(millis(&t), [-1000.0, 0.0]);
    assert_eq!(lost.as_deref(), Some("2 of 4 points read"));
}

#[test]
fn a_trace_of_version_181() {
    let ends = [10.0f32.to_be_bytes(), 210.0f32.to_be_bytes()];
    let mut b = stepped(head("181", "pA", "", ends), 1, 20);
    // the value 4 in full, then slopes 2, 2 and 1
    b.extend([0x7f, 0xff, 0, 0, 0, 0, 0, 4, 0, 2, 0, 0, 0xff, 0xff]);
    // the last time is one step after the last point
    let (t, lost) = signal("FID1A.CH", &b).unwrap();
    assert_eq!((t.id.as_str(), t.kind), ("FID1A", ChromKind::Analog));
    assert_eq!(t.intensity, [2.0, 2.5, 3.0, 3.25]);
    assert_eq!((millis(&t), lost), (vec![10.0, 60.0, 110.0, 160.0], None));
    // or its own
    let mut own = b.clone();
    put(&mut own, 0x11E, &160.0f32.to_be_bytes());
    let (t, lost) = signal("FID1A.CH", &own).unwrap();
    assert_eq!((millis(&t), lost), (vec![10.0, 60.0, 110.0, 160.0], None));
    // a word after the last point is no point
    own.extend([0, 0]);
    assert_eq!(signal("FID1A.CH", &own).unwrap().0.time.len(), 4);
    // without its last value
    let (t, lost) = signal("FID1A.CH", &b[..b.len() - 2]).unwrap();
    assert_eq!(millis(&t), [10.0, 60.0, 110.0]);
    assert_eq!(lost.as_deref(), Some("3 of 5 points read"));
    // a negative value in full
    b.extend([0x7f, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xfc]);
    assert_eq!(signal("FID1A.CH", &b).unwrap().0.intensity[4], 0.0);
}

#[test]
fn a_trace_of_version_179_goes_to_the_end_of_the_file() {
    let ends = [0.0f32.to_be_bytes(), 60_000.0f32.to_be_bytes()];
    let mut b = stepped(head("179", "pA", "Front Signal", ends), 30, 1);
    // the number at 0x116 counts blocks of the file, not points
    put(&mut b, 0x116, &1u32.to_be_bytes());
    for v in [4.0f64, 8.0, 12.0] {
        b.extend(v.to_le_bytes());
    }
    let (t, lost) = signal("FID1A.ch", &b).unwrap();
    assert_eq!((t.id.as_str(), lost), ("FID1A: Front Signal", None));
    assert_eq!(
        (t.time, t.intensity),
        (vec![0.0, 0.5, 1.0], vec![2.0, 3.0, 4.0])
    );
    let (t, lost) = signal("FID1A.ch", &b[..b.len() - 1]).unwrap();
    assert_eq!(t.time, [0.0, 0.5]);
    assert_eq!(lost.as_deref(), Some("2 of 3 points read"));
}

fn short(b: &mut [u8], at: usize, s: &str) {
    b[at] = s.len() as u8;
    put(b, at + 1, s.as_bytes());
}

/// The head of a version of up to two digits: texts of one byte a character, the points after `blocks` of 512 bytes.
fn old(version: &str, blocks: u32, ends: [[u8; 4]; 2]) -> Vec<u8> {
    let mut b = vec![0u8; 512 * blocks as usize];
    short(&mut b, 0, version);
    short(&mut b, 0x18, "Invented");
    short(&mut b, 0xB2, "02-Jan-01, 10:11:12");
    put(&mut b, 0x108, &(blocks + 1).to_be_bytes());
    put(&mut b, 0x11A, &ends[0]);
    put(&mut b, 0x11E, &ends[1]);
    put(&mut b, 0x212, &1u16.to_be_bytes());
    put(&mut b, 0x214, &1u16.to_be_bytes());
    short(&mut b, 0x244, "mAU");
    short(&mut b, 0x254, "DAD1 A, Sig=280,10 Ref=off");
    put(&mut b, 0x27C, &1.0f64.to_be_bytes());
    put(&mut b, 0x284, &0.5f64.to_be_bytes());
    b
}

#[test]
fn the_traces_of_the_older_versions() {
    let ms = [0i32.to_be_bytes(), 2000i32.to_be_bytes()];
    for version in ["8", "30"] {
        let mut b = old(version, 2, ms);
        b.extend([0x10, 3, 0, 8, 0, 2, 0xff, 0xfe, 0, 0]);
        let (t, lost) = signal("DAD1A.ch", &b).unwrap();
        assert_eq!(t.id, "DAD1A: Sig=280,10 Ref=off");
        assert_eq!((t.unit.as_str(), t.kind), ("mAU", ChromKind::Pda));
        assert_eq!(t.intensity, [5.0, 6.0, 5.0], "{version}");
        assert_eq!((millis(&t), lost), (vec![0.0, 1000.0, 2000.0], None));
    }
    let ms = [0f32.to_be_bytes(), 2000f32.to_be_bytes()];
    let mut b = old("81", 2, ms);
    b.extend([0x7f, 0xff, 0, 0, 0, 0, 0, 4, 0, 2, 0, 0]);
    let (t, lost) = signal("FID1A.ch", &b).unwrap();
    assert_eq!(t.intensity, [3.0, 4.0, 5.0]);
    assert_eq!((millis(&t), lost), (vec![0.0, 1000.0, 2000.0], None));
}

#[test]
fn a_pressure_is_in_pascal() {
    let ends = [0i32.to_be_bytes(), 1000i32.to_be_bytes()];
    let mut b = stepped(head("130", "bar", "", ends), 1, 1);
    b.extend([0x10, 2, 0, 4, 0, 4, 0, 0]);
    let (t, _) = signal("PMP1A.ch", &b).unwrap();
    assert_eq!((t.unit.as_str(), t.kind), ("pascal", ChromKind::Pressure));
    assert_eq!(t.intensity, [200_000.0, 300_000.0]);
}

/// `uv` as version 31 writes it: a head of 512 bytes with texts of one byte a character.
fn uv_31() -> Vec<u8> {
    let new = uv(&ROWS, 3);
    let mut b = vec![0u8; 0x200];
    short(&mut b, 0, "31");
    put(&mut b, 0x116, &3u32.to_be_bytes());
    put(&mut b, 0x13E, &0.5f64.to_be_bytes());
    short(&mut b, 0x146, "mAU");
    b.extend(&new[UV_DATA..]);
    b
}

#[test]
fn the_uv_spectra_of_version_31() {
    let (old, new) = (uv_31(), uv(&ROWS, 3));
    let old = Uv::read(Arc::new(old)).unwrap();
    let new = Uv::read(Arc::new(new)).unwrap();
    assert_eq!(old.lost, 0);
    assert_eq!(old.trace().time, new.trace().time);
    assert_eq!(old.matrix().matrix_mau, new.matrix().matrix_mau);
}

#[test]
fn the_files_not_read_are_named() {
    let strange = b"\x0232".to_vec();
    let files: Vec<(String, Arc<Vec<u8>>)> = [
        ("ADC1A.ch", strange),
        ("dad1.uv", uv(&ROWS, 5)),
        ("dad2.uv", uv(&ROWS, 3)),
    ]
    .into_iter()
    .map(|(n, b)| (n.to_string(), Arc::new(b)))
    .collect();
    let f = read(&files);
    assert_eq!(f.files, ["dad1.uv"]);
    assert_eq!(f.traces.len(), 1);
    assert_eq!(
        f.notes,
        [
            "ADC1A.ch: version 32 of the file is not known",
            "dad1.uv: 3 of 5 UV spectra read",
            "dad2.uv: its spectra are not read"
        ]
    );
    assert_eq!(f.damaged, 2);
}
