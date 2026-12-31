use super::*;

#[path = "fixture.rs"]
mod fixture;
use fixture::{database, record};

#[test]
fn independent_clocks_and_mass_summary() {
    let bytes = database(&[
        record(9, 1, Some(40.), 600000100, 2.),
        record(2, 7, None, 300000100, 4.),
        record(1, 1, None, 600000100, 2.),
        record(1, 1, None, 100, -1.),
    ]);
    let sample = decode(&bytes, &Limits::sito()).unwrap().0;
    assert_eq!(sample.lost, 0);
    assert_eq!(sample.traces.len(), 2);
    let current = &sample.traces[0];
    assert_eq!(current.q1, Some(40.));
    assert_eq!(current.time, [0., 1.]);
    assert_eq!(current.intensity, [-1., 2.]);
    assert_eq!(current.unit, "ampere");
    assert_eq!(sample.traces[1].unit, "volt");
    assert_eq!(sample.traces[1].time, [0.5]);
    assert!(jet::read(&bytes, 3).is_none());
}

#[test]
fn damaged_row_and_ambiguous_mass() {
    let mut bytes = database(&[
        record(9, 1, Some(40.), 100, 2.),
        record(1, 1, None, 100, 2.),
        record(2, 1, None, 100, 2.),
        record(3, 1, None, 100, f64::NAN),
    ]);
    let sample = decode(&bytes, &Limits::sito()).unwrap().0;
    assert_eq!(sample.lost, 1);
    assert_eq!(sample.traces.len(), 2);
    assert!(sample.traces.iter().all(|c| c.q1.is_none()));
    bytes[4096 + 16] = 6;
    assert_eq!(decode(&bytes, &Limits::sito()).unwrap().0.lost, 3);
    assert!(decode(&bytes[..8192], &Limits::sito()).is_err());
}

#[test]
fn a_short_page_keeps_complete_slots_even_when_the_count_is_stale() {
    const PAGE: usize = 4096;
    let mut file = database(&[record(1, 1, None, 100, 1.)]);
    let tail = database(&[record(1, 1, None, 200, 2.), record(2, 1, None, 300, 3.)]);
    file.extend_from_slice(&tail[2 * PAGE..]);
    for count in [3, 1, 0] {
        file[PAGE + 16] = count;
        let full = decode(&file, &Limits::sito()).unwrap().0;
        assert_eq!(full.lost, 0);
        assert_eq!(full.traces[0].intensity, [1., 2.]);
        for end in 3 * PAGE + 1..file.len() {
            let (partial, _) = decode(&file[..end], &Limits::sito()).unwrap();
            assert!(partial.lost > 0);
            assert_eq!(partial.traces[0].intensity, [1.]);
        }
        let (last, damaged) = decode(&file[..file.len() - 1], &Limits::sito()).unwrap();
        assert_eq!(last.traces[1].intensity, [3.]);
        assert_eq!(damaged, 1);
    }
}

#[test]
fn owned_pages_reveal_a_whole_page_cut_without_a_reliable_count() {
    const PAGE: usize = 4096;
    let mut file = database(&[record(1, 1, None, 100, 1.)]);
    file[PAGE + 56] = 3;
    for indirect in [false, true] {
        let mut bytes = file.clone();
        let mut map = vec![0; PAGE];
        map[0] = 1;
        map[12] = 1;
        map[14..16].copy_from_slice(&((PAGE - 6) as u16).to_le_bytes());
        if indirect {
            map[PAGE - 6] = 1;
            map[PAGE - 5] = 4;
            map.resize(2 * PAGE, 0);
            map[PAGE] = 5;
            map[PAGE + 4] = 1 << 5;
        } else {
            map[PAGE - 5] = 2;
            map[PAGE - 1] = 1 << 2;
        }
        bytes.extend(map);
        let boundary = bytes.len();
        bytes.extend_from_slice(&database(&[record(2, 1, None, 200, 2.)])[2 * PAGE..]);
        for count in [2, 1, 0] {
            bytes[PAGE + 16] = count;
            let full = decode(&bytes, &Limits::sito()).unwrap().0;
            assert_eq!(full.lost, 0);
            assert_eq!(full.traces.len(), 2);
            let (cut, known) = decode(&bytes[..boundary], &Limits::sito()).unwrap();
            assert!(cut.lost > 0);
            assert_eq!(cut.traces[0].intensity, [1.]);
            assert_eq!(known, 0);
        }
    }
}

#[test]
fn truncation_cannot_turn_an_ambiguous_summary_into_a_mass_assignment() {
    let summary = || record(9, 1, Some(f64::MIN_POSITIVE), 100, 2.);
    let current = |id| record(id, 1, None, 100, 2.);
    let unique = database(&[summary(), current(2)]);
    let (intact, _) = decode(&unique, &Limits::sito()).unwrap();
    assert_eq!(intact.lost, 0);
    assert_eq!(intact.traces[0].q1, Some(f64::MIN_POSITIVE));

    // Jet stores the first row at the end of the page, so a one-byte cut
    // loses the first current but leaves its summary and the other current.
    let mut bytes = database(&[current(1), summary(), current(2)]);
    let (full, _) = decode(&bytes, &Limits::sito()).unwrap();
    assert_eq!(full.lost, 0);
    assert_eq!(full.traces.len(), 2);
    assert!(full.traces.iter().all(|trace| trace.q1.is_none()));

    bytes.pop();
    let (cut, damaged) = decode(&bytes, &Limits::sito()).unwrap();
    assert_eq!(cut.lost, 1);
    assert_eq!(damaged, 1);
    assert_eq!(cut.traces.len(), 1);
    let survivor = &cut.traces[0];
    assert_eq!(survivor.time, [0.]);
    assert_eq!(survivor.intensity, [2.]);
    assert!(survivor.q1.is_none());
    assert_eq!(survivor.id, "Channel 2");
}
