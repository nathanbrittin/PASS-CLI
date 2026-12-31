//! The header of a file as text that may be shared: how the file is built, with no spectrum and no free text. A binary header is a dump of its first bytes where
//! every piece of text (a name, a path, a comment) is `--`; a database is the list of its tables and columns, without a row. It goes with an unverified version
//! (`Guess::head`, the `head` of `err.file.rawVersion`) and leaves the computer only when the user shares it.

/// Bytes of a Thermo `.raw` before any spectrum: the file header (1356 bytes) and the start of the sequence row and of the file info.
pub const THERMO_RAW: usize = 2048;
/// The longest text: a public report takes 6000 characters, the lines about the version included.
const MAX: usize = 5000;
/// Bytes of a line.
const LINE: usize = 32;

/// Marks the runs of at least `least` units that `text` calls written characters; a unit is `size` bytes, the first one at `from`.
fn mark(
    bytes: &[u8],
    hide: &mut [bool],
    from: usize,
    size: usize,
    least: usize,
    text: fn(&[u8]) -> bool,
) {
    let mut run = 0;
    let units = bytes.get(from..).unwrap_or_default().chunks_exact(size);
    for (i, written) in units.map(text).chain([false]).enumerate() {
        if written {
            run += 1;
            continue;
        }
        if run >= least {
            let (a, b) = (from + (i - run) * size, from + i * size);
            if let Some(h) = hide.get_mut(a..b) {
                h.fill(true);
            }
        }
        run = 0;
    }
}

fn utf16(u: &[u8]) -> bool {
    let [a, b] = *u else { return false };
    let c = u32::from(u16::from_le_bytes([a, b]));
    (0x20..0x7f).contains(&c) || (c >= 0xa0 && char::from_u32(c).is_none_or(char::is_alphanumeric))
}

/// The same at an odd address, where a small number of 32 bits (`00 43 00 00`) would read as a letter of another alphabet: such a unit has no low byte.
fn utf16_odd(u: &[u8]) -> bool {
    u.first().is_some_and(|b| *b != 0) && utf16(u)
}

/// ASCII, or a byte of a longer UTF-8 character.
fn narrow(u: &[u8]) -> bool {
    u.first()
        .is_some_and(|b| (0x20..0x7f).contains(b) || *b >= 0x80)
}

/// The dump: a line is the address and 32 bytes, lines of zeros are left out, text is `--`. Two characters of UTF-16 (at an even or odd address) or three bytes of
/// a narrower alphabet are text already: a number that looks like text is hidden too.
pub fn dump(bytes: &[u8]) -> String {
    let mut hide = vec![false; bytes.len()];
    mark(bytes, &mut hide, 0, 2, 2, utf16);
    mark(bytes, &mut hide, 1, 2, 2, utf16_odd);
    mark(bytes, &mut hide, 0, 1, 3, narrow);
    let mut out = String::new();
    for (i, (line, hidden)) in bytes.chunks(LINE).zip(hide.chunks(LINE)).enumerate() {
        if line.iter().all(|b| *b == 0) {
            continue;
        }
        let hex: String = line
            .iter()
            .zip(hidden)
            .map(|(b, h)| {
                if *h {
                    "--".to_string()
                } else {
                    format!("{b:02x}")
                }
            })
            .collect();
        let row = format!("{:04x} {hex}\n", i * LINE);
        if out.len() + row.len() > MAX {
            break;
        }
        out += &row;
    }
    out.truncate(out.trim_end().len());
    out
}

/// The first bytes of a Thermo `.raw`, dumped; empty when they cannot be read.
pub fn thermo<R: std::io::Read + std::io::Seek>(source: &mut R) -> String {
    use std::io::Read as _;
    let mut b = Vec::new();
    let read = source
        .seek(std::io::SeekFrom::Start(0))
        .and_then(|_| source.take(THERMO_RAW as u64).read_to_end(&mut b));
    read.map(|_| dump(&b)).unwrap_or_default()
}

/// The tables of a database, one per line: `name: column, column`.
pub fn tables<'a>(list: impl Iterator<Item = (&'a str, Vec<&'a str>)>) -> String {
    let mut out = String::new();
    for (name, columns) in list {
        let row = format!("{name}: {}\n", columns.join(", "));
        if out.len() + row.len() > MAX {
            break;
        }
        out += &row;
    }
    out.truncate(out.trim_end().len());
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn wide(s: &str) -> Vec<u8> {
        s.encode_utf16().flat_map(u16::to_le_bytes).collect()
    }

    #[test]
    fn small_numbers_side_by_side_are_no_text() {
        let b = [0, 0, 8, 0, 0x43, 0, 0, 0, 0, 0x11, 0, 0];
        assert_eq!(dump(&b), "0000 000008004300000000110000");
    }

    #[test]
    fn numbers_stay_and_every_text_is_hidden() {
        let mut b = vec![0x01, 0xa1, 0, 0, 67, 0, 0, 0, 9, 0, 0, 0];
        b.extend(wide("Zo Quill"));
        b.extend([0u8; 36]);
        let at = b.len();
        b.push(0);
        b.extend(wide("Жук 名前")); // an odd address, other alphabets
        b.extend([0u8; 3]);
        b.extend(b"C:\\Invented\\run.raw");
        b.extend("Zoé".as_bytes());
        b.extend([0, 5, 0, 0]);
        let t = dump(&b);
        assert!(t.starts_with("0000 01a1000043000000090000"), "{t}");
        assert!(t.ends_with("00050000"), "{t}");
        let hidden = t.matches("--").count();
        assert!(hidden >= 16 + 12 + 23, "{hidden} in {t}");
        // no line of the zeros between the two texts, and the text at an odd address is hidden too
        assert_eq!(at, 64);
        assert!(t.contains("\n0040 ------"), "{t}");
        for word in ["Zo Quill", "Жук 名前"] {
            let hex: String = wide(word).iter().map(|x| format!("{x:02x}")).collect();
            assert!(!t.contains(&hex[..8]), "{word} in {t}");
        }
    }

    #[test]
    fn a_long_header_is_cut_at_a_whole_line() {
        let t = dump(&vec![1u8; 100_000]);
        assert!(
            t.len() <= MAX && t.lines().all(|l| l.len() == 5 + 2 * LINE),
            "{}",
            t.len()
        );
    }

    #[test]
    fn a_database_gives_names_of_tables_only() {
        let t = tables([("Frames", vec!["Id", "Time"]), ("New", vec!["A"])].into_iter());
        assert_eq!(t, "Frames: Id, Time\nNew: A");
    }
}
