//! Whether a text file of the settings was copied whole. A copy can stop early, or keep its length with zeros where the end was never written.

/// Whether an XML file stops before its root element is closed, as a copy cut short or with zeros at its end does.
pub fn stops(bytes: &[u8]) -> bool {
    // without the zeros the letters of a file in UTF-16 are together
    let text = |part: Vec<u8>| String::from_utf8_lossy(&part).into_owned();
    let letters = || bytes.iter().copied().filter(|b| *b != 0);
    let head = text(letters().take(4096).collect());
    let mut tail: Vec<u8> = letters().rev().take(256).collect();
    tail.reverse();
    let mut names = head.split('<').skip(1);
    let root = names.find(|t| t.starts_with(|c: char| c.is_alphabetic()));
    let name = root.and_then(|t| {
        t.split(|c: char| c.is_whitespace() || "/>".contains(c))
            .next()
    });
    name.is_none_or(|n| !text(tail).contains(&format!("</{n}>")))
}

/// Zeros at the end of a text that no program writes: an UTF-16 letter has one, a text closed as in C one or two.
const BLANK: usize = 8;

/// Whether a text of no fixed structure ends with zeros.
pub fn blank(bytes: &[u8]) -> bool {
    bytes.iter().rev().take_while(|b| **b == 0).count() >= BLANK
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_file_whose_root_is_not_closed_stops() {
        let whole =
            "<?xml version=\"1.0\"?>\n<!-- a list -->\n<list n=\"1\"><scan>2</scan></list>\r\n";
        assert!(!stops(whole.as_bytes()));
        let wide: Vec<u8> = whole.encode_utf16().flat_map(u16::to_le_bytes).collect();
        assert!(!stops(&wide));
        let mut cut = whole.as_bytes()[..whole.len() - 5].to_vec();
        assert!(stops(&cut));
        cut.resize(whole.len(), 0);
        assert!(stops(&cut) && stops(&[]));
    }

    #[test]
    fn zeros_after_a_text_are_a_copy_that_stopped() {
        let wide: Vec<u8> = "MODE=SIM\r\n"
            .encode_utf16()
            .flat_map(u16::to_le_bytes)
            .collect();
        assert!(!blank(&wide) && !blank(b"text\0"));
        assert!(blank(&[&wide[..], &[0; 8]].concat()));
    }
}
