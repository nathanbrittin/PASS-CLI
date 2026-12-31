use super::*;

fn page(data: &[u8]) -> Vec<u8> {
    let mut page = vec![0; PAGE];
    page[0] = 1;
    page[4..8].copy_from_slice(b"LVAL");
    page[12] = 1;
    let start = PAGE - data.len();
    page[14..16].copy_from_slice(&(start as u16).to_le_bytes());
    page[start..].copy_from_slice(data);
    page
}

#[test]
fn inline_and_external_values() {
    let mut value = [0u8; 12];
    value[0] = 3;
    value[3] = 0x80;
    let inline = [&value[..], b"abc"].concat();
    assert_eq!(blob(b"abc", &inline, 3).unwrap(), b"abc");
    let mut file = vec![0; PAGE];
    file.extend(page(b"abc"));
    value[3] = 0x40;
    value[5] = 1;
    assert_eq!(blob(&file, &value, 3).unwrap(), b"abc");
    assert!(blob(&file[..PAGE + 50], &value, 3).is_none());
}

#[test]
fn chained_values_must_end_and_match_the_declared_length() {
    let mut value = [0u8; 12];
    value[0] = 6;
    value[5] = 1;
    let mut file = vec![0; PAGE];
    file.extend(page(b"\x00\x02\x00\x00abc"));
    file.extend(page(b"\x00\x00\x00\x00def"));
    assert_eq!(blob(&file, &value, 6).unwrap(), b"abcdef");
    file[3 * PAGE - 6] = 1;
    assert!(blob(&file, &value, 6).is_none());
    assert!(blob(&file, &value, 7).is_none());
}

#[test]
fn a_removed_first_slot_can_end_at_the_page_boundary() {
    let mut bytes = page(b"abc");
    bytes[12] = 2;
    bytes.copy_within(14..16, 16);
    bytes[14..16].copy_from_slice(&0xd000u16.to_le_bytes());
    assert!(row(&bytes, 0).is_none());
    assert_eq!(row(&bytes, 1).unwrap(), b"abc");
}
