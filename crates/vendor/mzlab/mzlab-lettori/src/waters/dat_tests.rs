// The tests of dat.rs: the fast paths give what the plain ones gave.
use super::*;

#[test]
fn a_power_of_two_from_its_bits_is_the_one_powi_gives() {
    for e in -30..=31 {
        assert_eq!(pow2(e).to_bits(), 2f64.powi(e).to_bits(), "2^{e}");
    }
}

/// xorshift64: invented records, the same at every run.
fn next(s: &mut u64) -> u64 {
    *s ^= *s << 13;
    *s ^= *s >> 7;
    *s ^= *s << 17;
    *s
}

#[test]
fn a_record_is_sound_exactly_when_it_is_read() {
    let mut s = 0x9E37_79B9_7F4A_7C15u64;
    for c in [Encoding::A, Encoding::D, Encoding::E] {
        let (mut ok, mut bad) = (0, 0);
        for round in 0..200_000 {
            let mut r = [0u8; 12];
            r[..8].copy_from_slice(&next(&mut s).to_le_bytes());
            r[8..].copy_from_slice(&next(&mut s).to_le_bytes()[..4]);
            // random words are almost never sound: force the marker bits on in most rounds, and an empty intensity in some
            if round % 4 != 0 {
                match c {
                    Encoding::A => {
                        r[2] &= 0xF7;
                        r[5] |= 0x80;
                    }
                    _ => {
                        r[2] = (r[2] | 0x10) & !0x20;
                        r[7] |= 0x04;
                    }
                }
            }
            if round % 7 == 0 {
                r[0] = 0;
                r[1] = 0;
                r[2] &= 0xE0;
            }
            let r = &r[..c.width()];
            let read = point(c, r).is_ok();
            assert_eq!(sound(c, r), read, "{c:?} {r:?}");
            if read {
                ok += 1
            } else {
                bad += 1
            }
        }
        assert!(ok > 1000 && bad > 1000, "{c:?}: {ok} read, {bad} refused");
    }
}

#[test]
fn a_count_of_a_six_byte_record_has_a_power_of_four() {
    // m/z 200.5 = 0.783203125 * 2^8
    let rec = |n: u16, power: u8| {
        let m = (0.783_203_125 * f64::from(1u32 << 24)) as u32;
        let (n, m) = (n.to_le_bytes(), m.to_le_bytes());
        [n[0], n[1], 8 << 4 | power, m[0], m[1], m[2]]
    };
    let read = |n, p| point(Encoding::A, &rec(n, p)).unwrap();
    assert_eq!(read(1234, 0), Some((200.5, 1234.0)));
    assert_eq!(read(20_000, 1), Some((200.5, 80_000.0)));
    assert_eq!(read(32_767, 6), Some((200.5, 32_767.0 * 4096.0)));
    assert_eq!(read(0, 3), None);
    assert_eq!(read(20_000, 9), Some((200.5, 20_000.0 * 262_144.0)));
    assert!(read(32_767, 13).is_some());
    assert!(point(Encoding::A, &rec(20_000, 14)).is_err());
    let scan = [rec(20_000, 1), rec(5, 0), rec(0, 0)].concat();
    assert_eq!(sum_a(&scan), 80_005.0);
}
