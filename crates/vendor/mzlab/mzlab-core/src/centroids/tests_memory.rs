//! The index of centroids made in memory against the one the ordinary builder writes and `Index::open` reads: the same arrays at the same places, the same
//! tables and the same peaks.

use super::index::index_of as in_memory;
use super::tests::Rng;
use super::tests_high::tof;
use super::tests_index::index_of;
use crate::idxread::{Index, ReadAt, Scan};
use crate::json::{self, Out, Value};
use crate::mzidx::{self, ScanTable};
use crate::mzml::Spectrum;
use crate::mzmlwrite::{Header, MzmlWriter, Options};

/// `n(k)` peaks in scan `k`, of the level and polarity `kind(k)`; some peaks have the m/z of others, in the same scan and between scans.
fn scans(count: usize, kind: fn(usize) -> (u8, i8), n: fn(usize) -> usize) -> Vec<Spectrum> {
    let mut rng = Rng(11);
    let one = |k: usize| {
        let mut mz: Vec<f64> = (0..n(k)).map(|_| 90.0 + 900.0 * rng.next()).collect();
        (mz.iter_mut().step_by(3)).for_each(|m| *m = (*m * 4.0).round() / 4.0);
        mz.sort_by(f64::total_cmp);
        let y: Vec<f64> = mz.iter().map(|_| 10.0 + 1e4 * rng.next()).collect();
        let (level, polarity) = kind(k);
        Spectrum {
            index: k,
            id: format!("scan={}", k + 1),
            level,
            polarity,
            rt: 0.01 * k as f64,
            profile: k.is_multiple_of(2),
            precursor: (level > 1).then_some(300.5),
            intensity: y.iter().map(|&v| v as f32).collect(),
            wide: Some(y),
            mz,
            ..Spectrum::default()
        }
    };
    (0..count).map(one).collect()
}

fn mzml(head: &Header, scans: &[Spectrum]) -> Vec<u8> {
    let mut out = Vec::new();
    let mut w = MzmlWriter::indicizzato(&mut out, head, Options::default()).unwrap();
    w.open_spectra(scans.len()).unwrap();
    scans.iter().for_each(|s| w.spectrum(s).unwrap());
    w.close_spectra().unwrap();
    w.finish().unwrap();
    out
}

/// The index of `spectra` as a file: the rows of the source with no place and no profile, written by the builder and opened again.
fn written(index: &mut Index<Vec<u8>>, spectra: &[Spectrum]) -> Index<Vec<u8>> {
    let mut rows = Vec::new();
    json::each_element(&index.rows_bytes().unwrap(), |row| {
        let Value::Arr(cols) = row else { panic!() };
        let mut cols = cols.clone();
        (cols[0], cols[1], cols[9]) = (Value::Num(0.0), Value::Num(0.0), Value::Bool(false));
        rows.push(Value::Arr(cols));
        Ok(())
    })
    .unwrap();
    let text = |v: &Value| {
        let mut o = Out(String::new());
        json::write_value(&mut o, v);
        o.0
    };
    let table = ScanTable {
        level: index.scans.iter().map(|s| s.level).collect(),
        polarity: index.scans.iter().map(|s| s.polarity).collect(),
        rt: index.scans.iter().map(|s| s.rt).collect(),
        tic: index.scans.iter().map(|s| s.tic).collect(),
        scans_json: text(&Value::Arr(rows)).into_bytes(),
        source_json: text(&index.source),
        run_json: text(&index.run),
        hr1: index.hr1(),
        declared: 0,
    };
    let mut out = std::io::Cursor::new(Vec::new());
    let mut all = |on: &mut dyn FnMut(Spectrum)| {
        spectra.iter().for_each(|s| on(s.clone()));
        Ok(())
    };
    mzidx::build(&table, &mut all, &mut out, mzidx::DEFAULT_BUDGET, false).unwrap();
    let bytes = out.into_inner();
    let n = bytes.len() as u64;
    Index::open(bytes, n).unwrap()
}

fn peaks<R: ReadAt>(ix: &mut Index<R>, si: usize) -> Vec<(usize, u64, u64)> {
    let mut out = Vec::new();
    let n = ix.sections[si].n_peaks;
    ix.each_peak(si, 0, n, |p, mz, y| {
        out.push((p, mz.to_bits(), y.to_bits()))
    })
    .unwrap();
    out
}

fn fence<R: ReadAt>(ix: &mut Index<R>, si: usize) -> Vec<u8> {
    let s = &ix.sections[si];
    let (off, w) = (s.off[6], if s.f4 { 4 } else { 8 });
    let mut b = vec![0; s.n_fence * w];
    ix.bytes(off, &mut b).unwrap();
    b
}

/// Compares the two; gives how many sections take their peaks from another one.
fn same(head: &Header, scans: &[Spectrum]) -> usize {
    let mut source = index_of(&mzml(head, scans));
    let mut old = written(&mut source, scans);
    // a vendor index says where a scan lies; the centroids do not
    std::sync::Arc::make_mut(&mut source.scans)
        .iter_mut()
        .for_each(|s| s.k = Some(1));
    let mut new = in_memory(&source, scans).unwrap();
    let places = |s: &[Scan]| s.iter().map(|s| format!("{s:?}")).collect::<Vec<_>>();
    assert_eq!(places(&new.scans), places(&old.scans));
    assert_eq!((&new.keys, new.version), (&old.keys, old.version));
    assert_eq!((&new.source, &new.run), (&old.source, &old.run));
    assert_eq!(new.sections.len(), old.sections.len());
    for si in 0..old.sections.len() {
        let of = |s: &crate::idxread::Section| {
            (
                s.level, s.f4, s.n_scans, s.n_peaks, s.n_fence, s.off, s.joined,
            )
        };
        assert_eq!(of(&new.sections[si]), of(&old.sections[si]), "{si}");
        assert_eq!(peaks(&mut new, si), peaks(&mut old, si), "{si}");
        for a in 0..6 {
            let read = new.read_bytes(si, a).unwrap();
            assert!(read == old.read_bytes(si, a).unwrap(), "{si}, array {a}");
        }
        assert_eq!(fence(&mut new, si), fence(&mut old, si), "{si}");
    }
    assert_eq!(new.crcs, old.crcs);
    let shared = new.shared.count();
    assert_eq!(shared, old.shared.count());
    shared
}

#[test]
fn an_index_made_in_memory_is_the_one_a_file_gives() {
    let few = |k: usize| if k % 7 == 3 { 0 } else { 40 + k };
    for head in [Header::default(), tof()] {
        assert_eq!(same(&head, &scans(30, |_| (1, 1), few)), 0);
        assert_eq!(same(&head, &scans(30, |_| (1, 0), few)), 0);
        // levels and polarities in turn, and scans that do not say theirs
        let mixed = |k: usize| (1 + !k.is_multiple_of(3) as u8, [1, -1, 0, 1][k % 4]);
        assert_eq!(same(&head, &scans(60, mixed, few)), 0);
        assert_eq!(same(&head, &scans(9, mixed, |_| 0)), 0);
    }
}

/// Above a block of peaks the section of a polarity takes its peaks from the table of the level.
#[test]
fn the_sections_that_share_their_peaks_are_those_of_a_file() {
    for head in [Header::default(), tof()] {
        let both = |k: usize| (1, if k.is_multiple_of(2) { 1 } else { -1 });
        assert_eq!(same(&head, &scans(24, both, |_| 3000)), 2);
        let some = |k: usize| (1 + (k % 4 == 3) as u8, [1, 1, -1, 0][k % 5 % 4]);
        assert!(same(&head, &scans(48, some, |k| 1500 + 10 * k)) > 0);
    }
}

/// Beyond the last part, at an edge of a part, and the same m/z in several scans: equal m/z stay in the order of the scans.
#[test]
fn an_m_z_out_of_the_axis_keeps_its_place() {
    let mut s = scans(12, |_| (1, 1), |_| 50);
    for one in &mut s {
        for (m, v) in (one.mz.iter_mut().rev()).zip([25000.5, 12000.25, 2000.0, 1999.9375]) {
            *m = v;
        }
        one.mz.sort_by(f64::total_cmp);
    }
    for head in [Header::default(), tof()] {
        assert_eq!(same(&head, &s), 0);
    }
}

/// The builder writes exact MS2 values in 32 bits (version 7); the arrays in memory stay in 64 and hold the same peaks.
#[test]
fn exact_ms2_values_are_not_narrowed_in_memory() {
    let mut s = scans(12, |k| (1 + (k % 2) as u8, 1), |_| 50);
    for one in &mut s {
        one.mz.iter_mut().for_each(|m| *m = m.floor());
        one.wide = None;
    }
    let mut source = index_of(&mzml(&tof(), &s));
    let mut old = written(&mut source, &s);
    let mut new = in_memory(&source, &s).unwrap();
    assert_eq!((old.version, new.version), (7, 5));
    for si in 0..old.sections.len() {
        assert_eq!(peaks(&mut new, si), peaks(&mut old, si), "{si}");
    }
}
