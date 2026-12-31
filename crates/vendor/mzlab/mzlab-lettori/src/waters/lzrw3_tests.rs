use super::*;

/// The stream of `items` (a literal byte, or a slot with a length).
fn stream(items: &[Result<u8, (usize, usize)>]) -> Vec<u8> {
    let mut out = vec![0, 0, 0, 0];
    for group in items.chunks(16) {
        let bit = |(k, i): (usize, &Result<u8, _>)| u16::from(i.is_err()) << k;
        let word: u16 = group.iter().enumerate().map(bit).sum();
        out.extend(word.to_le_bytes());
        for i in group {
            match *i {
                Ok(b) => out.push(b),
                Err((slot, n)) => out.extend([(slot >> 4 & 0xF0 | (n - 3)) as u8, slot as u8]),
            }
        }
    }
    out
}

#[test]
fn a_copy_takes_the_phrase_of_its_slot_and_can_run_into_itself() {
    let at = slot(b"abc", 0);
    let mut v: Vec<_> = b"abcd".iter().map(|b| Ok(*b)).collect();
    v.push(Err((at, 7)));
    let s = stream(&v);
    assert_eq!(unpack(&s, 11).unwrap(), b"abcdabcdabc");
    // the slot of the copy now points at the copy, and the literals before it are in the table too
    v.extend([Ok(b'x'), Err((at, 3)), Err((slot(b"cda", 0), 3))]);
    assert_eq!(unpack(&stream(&v), 18).unwrap(), b"abcdabcdabcxabccda");
}

#[test]
fn an_empty_slot_points_at_the_start_string() {
    assert_eq!(unpack(&stream(&[Err((9, 4))]), 4).unwrap(), b"1234");
}

#[test]
fn a_stored_block_is_copied() {
    assert_eq!(unpack(&[1, 0, 0, 0, 7, 8, 9], 3).unwrap(), [7, 8, 9]);
    assert!(unpack(&[1, 0, 0, 0, 7, 8, 9], 4).is_none());
    assert!(unpack(&[], 0).unwrap().is_empty());
}

#[test]
fn a_block_of_another_length_is_refused() {
    let v: Vec<_> = (0..40u8).map(Ok).collect();
    let s = stream(&v);
    assert_eq!(unpack(&s, 40).unwrap(), (0..40).collect::<Vec<u8>>());
    for want in [39, 41] {
        assert!(unpack(&s, want).is_none(), "{want}");
    }
    for cut in [2, 5, 20, s.len() - 1] {
        assert!(unpack(&s[..cut], 40).is_none(), "{cut}");
    }
    assert!(unpack(&stream(&[Err((9, 9))]), 4).is_none());
}
