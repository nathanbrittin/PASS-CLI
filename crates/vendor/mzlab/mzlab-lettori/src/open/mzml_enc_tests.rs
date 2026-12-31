#![allow(clippy::unwrap_used, clippy::indexing_slicing)]
use super::*;

fn run(bytes: &[u8], e: Enc) -> String {
    let mut s = String::new();
    Utf8Of::new(bytes, e).read_to_string(&mut s).unwrap();
    s
}

#[test]
fn utf16_decodes_both_orders_with_surrogates_and_without_a_bom() {
    let t = "<a>é€𝄞</a>";
    let le: Vec<u8> = t.encode_utf16().flat_map(|u| u.to_le_bytes()).collect();
    let be: Vec<u8> = t.encode_utf16().flat_map(|u| u.to_be_bytes()).collect();
    assert_eq!(run(&le, Enc::Utf16Le), t);
    assert_eq!(run(&be, Enc::Utf16Be), t);
    let mut bom = vec![0xFF, 0xFE];
    bom.extend(&le);
    assert_eq!(run(&bom, Enc::Utf16Le), t);
}

#[test]
fn a_lone_surrogate_and_an_odd_byte_become_the_replacement_character() {
    assert_eq!(run(&[0x00, 0xD8, 0x41, 0x00], Enc::Utf16Le), "\u{FFFD}A");
    assert_eq!(run(&[0x41, 0x00, 0x42], Enc::Utf16Le), "A\u{FFFD}");
}

#[test]
fn latin_maps_windows_1252() {
    let b = b"<?xml version=\"1.0\" encoding=\"windows-1252\"?><a>\xE9\x80</a>";
    assert_eq!(
        run(b, Enc::Latin),
        "<?xml version=\"1.0\" encoding=\"windows-1252\"?><a>é€</a>"
    );
}

#[test]
fn sniff_tells_the_encodings() {
    assert_eq!(sniff(&[0xFF, 0xFE, b'<', 0]), Ok(Some(Enc::Utf16Le)));
    assert_eq!(sniff(&[0xFE, 0xFF, 0, b'<']), Ok(Some(Enc::Utf16Be)));
    assert_eq!(sniff(b"<?xml version=\"1.0\"?><mzML/>"), Ok(None));
    assert_eq!(sniff(b"<?xml version='1.0' encoding='UTF-8'?>"), Ok(None));
    assert_eq!(
        sniff(b"<?xml version=\"1.0\" encoding=\"ISO-8859-1\"?>"),
        Ok(Some(Enc::Latin))
    );
    assert_eq!(
        sniff(b"<?xml version=\"1.0\" encoding=\"Shift_JIS\"?>"),
        Err("shift_jis".to_string())
    );
}
