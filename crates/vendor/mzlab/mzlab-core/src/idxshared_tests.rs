//! A section that shares its peaks reads as the table it would have had: the peaks of the section of all the scans without those of the other scans.
use super::*;
use crate::mzidx::{self, ScanTable, DEFAULT_BUDGET};
use crate::mzml::Spectrum;
use std::io::Cursor;

/// Scans in turn of polarity +, -, + and none, 401 peaks each, with m/z that many scans have in common.
fn table(n: usize, turn: &[i8], hr1: bool) -> ScanTable {
    let polarity: Vec<i8> = (0..n).map(|i| turn[i % turn.len()]).collect();
    ScanTable {
        level: vec![1; n],
        rt: (0..n).map(|i| i as f64 / 60.0).collect(),
        tic: vec![1.0; n],
        scans_json: b"[]".to_vec(),
        source_json: "{}".into(),
        run_json: r#"{"chromatograms":[]}"#.into(),
        polarity,
        hr1,
        declared: n,
    }
}

fn spectrum(i: usize) -> Spectrum {
    let mz: Vec<f64> = (0..401)
        .map(|j| 100.0 + j as f64 * 1.7 + ((i * 7 + j) % 5) as f64 * 0.01)
        .collect();
    let intensity = (0..401).map(|j| ((i * 31 + j * 17) % 997) as f32).collect();
    Spectrum {
        mz,
        intensity,
        ..Default::default()
    }
}

fn build(n: usize, turn: &[i8], hr1: bool, budget: usize) -> Vec<u8> {
    let mut out = Cursor::new(Vec::new());
    let mut pass = |on: &mut dyn FnMut(Spectrum)| {
        (0..n).for_each(|i| on(spectrum(i)));
        Ok(())
    };
    mzidx::build(&table(n, turn, hr1), &mut pass, &mut out, budget, false).unwrap();
    out.into_inner()
}

fn open(b: &[u8]) -> Result<Index<Vec<u8>>> {
    Index::open_lean(b.to_vec(), b.len() as u64)
}

type Peaks = Vec<(usize, f64, f64)>;

fn peaks(ix: &mut Index<Vec<u8>>, si: usize, a: u64, b: u64) -> Result<Peaks> {
    let mut all = Vec::new();
    ix.each_peak(si, a, b, |p, m, y| all.push((p, m, y)))?;
    Ok(all)
}

/// The peaks of the scans of `si`, from the table of all the scans of the level.
fn wanted(ix: &mut Index<Vec<u8>>, si: usize) -> Peaks {
    let ids = ix.arrays(si).unwrap().scan_ids.clone();
    let n = ix.sections[0].n_peaks;
    let mut all = peaks(ix, 0, 0, n).unwrap();
    all.retain_mut(|p| match ids.binary_search(&(p.0 as i64)) {
        Ok(k) => {
            p.0 = k;
            true
        }
        Err(_) => false,
    });
    all
}

#[test]
fn a_shared_section_reads_as_a_table_of_its_own() {
    for hr1 in [false, true] {
        let b = build(400, &[1, -1, 1, 0], hr1, DEFAULT_BUDGET);
        let mut ix = open(&b).unwrap();
        assert_eq!(ix.version, 6);
        assert_eq!(ix.shared.sections.len(), 2, "both polarities share");
        for (pol, scans) in [(1, 300), (-1, 200)] {
            let si = ix.section_of(1, Some(pol)).unwrap();
            assert_eq!(ix.sections[si].n_scans, scans);
            let want = wanted(&mut ix, si);
            let n = want.len() as u64;
            assert_eq!(ix.sections[si].n_peaks, n);
            for (a, b) in [
                (0, n),
                (0, 1),
                (n - 1, n),
                (16380, 16390),
                (30001, 70003),
                (16390, n),
                (3, n - 3),
                (5, 5),
            ] {
                assert_eq!(
                    peaks(&mut ix, si, a, b).unwrap(),
                    want[a as usize..b as usize]
                );
            }
            for v in [0.0, 100.0, 271.7, 271.71, 440.0, 780.0, 9999.0] {
                let v = if hr1 { f64::from(v as f32) } else { v };
                let (lo, hi) = (
                    ix.search(si, v, false).unwrap(),
                    ix.search(si, v, true).unwrap(),
                );
                assert_eq!(lo as usize, want.partition_point(|p| p.1 < v), "{v}");
                assert_eq!(hi as usize, want.partition_point(|p| p.1 <= v), "{v}");
            }
            let mut sums = vec![0.0; scans];
            want.iter().for_each(|p| sums[p.0] += p.2);
            assert_eq!(ix.arrays(si).unwrap().sumint, sums);
            // some scans alone, and the same through another reader of the bytes
            let lut: Vec<u32> = (0..scans as u32)
                .map(|k| if k % 9 == 4 { k } else { u32::MAX })
                .collect();
            let mut other = ix.over(b.clone());
            let mut some = Vec::new();
            other
                .each_peak_for(si, &lut, |p, m, y| some.push((p, m, y)))
                .unwrap();
            let few: Peaks = want.iter().filter(|p| p.0 % 9 == 4).copied().collect();
            assert_eq!(some, few);
        }
    }
}

#[test]
fn the_bytes_do_not_depend_on_the_budget() {
    let b = build(400, &[1, -1], false, DEFAULT_BUDGET);
    assert!(b == build(400, &[1, -1], false, 1 << 19));
}

#[test]
fn a_small_section_keeps_its_table() {
    // one scan in five: less than a quarter of the peaks
    let few = build(400, &[1, 1, 1, 1, -1], false, DEFAULT_BUDGET);
    let ix = open(&few).unwrap();
    assert_eq!((ix.version, ix.shared.sections.len()), (6, 1));
    // less than a block of peaks each
    let short = build(40, &[1, -1], false, DEFAULT_BUDGET);
    let ix = open(&short).unwrap();
    assert_eq!((ix.version, ix.shared.sections.len()), (5, 0));
}

#[test]
fn the_room_is_that_of_one_table() {
    let (one, two) = (
        build(400, &[1], false, DEFAULT_BUDGET).len(),
        build(400, &[1, -1], false, DEFAULT_BUDGET).len(),
    );
    assert!(two < one + one / 50, "{two} against {one}");
}

/// The number after the first `word` of the sections of the meta.
fn number_after(b: &[u8], word: &str) -> usize {
    let text = String::from_utf8_lossy(b);
    let text = &text[text.rfind("\"sections\"").unwrap()..];
    let at = text.find(word).unwrap() + word.len();
    let digits = text[at..].chars().take_while(char::is_ascii_digit);
    digits.collect::<String>().parse().unwrap()
}

#[test]
fn a_damaged_section_is_a_bad_index() {
    let good = build(400, &[1, -1], false, DEFAULT_BUDGET);
    // the counts, summed
    let mut b = good.clone();
    b[number_after(&good, "\"before\":") + 8] ^= 1;
    assert_eq!(open(&b).err().unwrap().key, "error.badIndex");
    // a position of the table, which is not: the block has another number of peaks, or a scan that is not there
    for bit in [1, 0xF0] {
        let mut b = good.clone();
        b[number_after(&good, "\"pos\":") + 1] ^= bit;
        let mut ix = open(&b).unwrap();
        let si = ix.section_of(1, Some(1)).unwrap();
        let n = ix.sections[si].n_peaks;
        let e = peaks(&mut ix, si, 0, n).err();
        assert!(e.is_none_or(|e| e.key == "error.badIndex"));
    }
}
