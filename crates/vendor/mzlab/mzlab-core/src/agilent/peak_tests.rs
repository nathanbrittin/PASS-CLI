//! Tests of the block read of `MSPeak.bin`.

use super::*;

fn rec(points: u32, bytes: u32) -> ScanRec {
    ScanRec {
        ordinal: 0,
        id: 1,
        method_id: 0,
        segment: 0,
        time_min: 0.0,
        level: 1,
        scan_type: 0,
        tic: 0.0,
        base_mz: 0.0,
        base_value: 0.0,
        cycle: 0,
        ion_mode: 0,
        polarity: 0,
        fragmentor: 0.0,
        collision_energy: None,
        mz_of_interest: 0.0,
        format: 1,
        offset: 0,
        bytes,
        uncompressed: None,
        points,
        max_y: 0.0,
        extra: Vec::new(),
    }
}

/// A record that declares a block of gigabytes is refused before anything is allocated or read.
#[test]
fn a_declared_block_over_the_cap_is_refused_unread() {
    let mut file: Vec<u8> = vec![0; 100];
    let e = read_points(&mut file, &rec(0x0FFF_FFFF, 0xFFFF_FFF0)).unwrap_err();
    assert_eq!(e.key, "error.memoryBudget");
    // a block inside the cap but past the end of the file is the ordinary read error, not a budget one
    let e = read_points(&mut file, &rec(16, 256)).unwrap_err();
    assert_ne!(e.key, "error.memoryBudget");
}
