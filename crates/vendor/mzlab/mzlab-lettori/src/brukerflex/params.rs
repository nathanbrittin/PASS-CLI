//! `acqus` (or `acqu`, the same parameters before the run): lines `##$NAME= value`, texts in `<...>`, arrays as `(0..n)` with their values on the lines below.

/// The largest parameter file read: a real one is about 10 kB.
pub const MAX_SIZE: u64 = 4 << 20;

pub struct Params {
    /// Name and value in the order of the file; a text without its `<` and `>`.
    list: Vec<(String, String)>,
    /// A byte zero, which no text has: a block of the file was never written.
    hole: bool,
}

impl Params {
    /// The file is Latin-1: every byte is one character.
    pub fn new(bytes: &[u8]) -> Params {
        let text: String = bytes.iter().map(|&b| char::from(b)).collect();
        let mut list = Vec::new();
        // a value runs to the next `##` at the start of a line
        for part in format!("\n{text}").split("\n##").skip(1) {
            let Some((name, value)) = part.split_once('=') else {
                continue;
            };
            let value = value.trim();
            let bare = value
                .strip_prefix('<')
                .and_then(|v| v.strip_suffix('>'))
                .unwrap_or(value);
            let name = name.trim_start_matches('$').trim();
            list.push((name.to_string(), bare.trim().to_string()));
        }
        Params {
            list,
            hole: bytes.contains(&0),
        }
    }

    /// Names and values read elsewhere (`container.rs`).
    pub fn of(list: Vec<(String, String)>) -> Params {
        Params { list, hole: false }
    }

    /// Whether the file is text up to its last line, `##END=`.
    pub fn whole(&self) -> bool {
        !self.hole && self.list.last().is_some_and(|(n, _)| n == "END")
    }

    pub fn text(&self, name: &str) -> Option<&str> {
        let hit = self.list.iter().find(|(n, _)| n == name)?;
        Some(hit.1.as_str()).filter(|v| !v.is_empty())
    }

    pub fn number(&self, name: &str) -> Option<f64> {
        self.text(name)?
            .parse()
            .ok()
            .filter(|v: &f64| v.is_finite())
    }

    /// The parameters with one value, in the order of the file: arrays and the calibration strings (hundreds of numbers) are left out.
    pub fn scalars(&self) -> impl Iterator<Item = (&str, &str)> {
        self.list
            .iter()
            .map(|(n, v)| (n.as_str(), v.as_str()))
            .filter(|(n, v)| {
                let long = v.contains('\n') || v.contains("V1.0") || v.contains("V3.0");
                !v.is_empty() && !long && *n != "END"
            })
    }
}

/// Milliseconds since 1970 (UTC) of `2021-08-10T18:08:18.370+02:00`; a date without its offset counts as UTC.
pub fn epoch_ms(date: &str) -> Option<i64> {
    let b = date.as_bytes();
    let n = |from: usize, to: usize| -> Option<i64> {
        let d = b.get(from..to)?;
        d.iter()
            .all(u8::is_ascii_digit)
            .then(|| d.iter().fold(0, |v, &c| v * 10 + i64::from(c - b'0')))
    };
    let (y, m, d) = (n(0, 4)?, n(5, 7)?, n(8, 10)?);
    let time = (n(11, 13)? * 60 + n(14, 16)?) * 60 + n(17, 19)?;
    if !(1..=12).contains(&m) || !(1..=31).contains(&d) || time > 86_400 {
        return None;
    }
    let mut rest = date.get(19..)?;
    let mut ms = 0;
    if let Some(f) = rest.strip_prefix('.') {
        let end = f
            .bytes()
            .position(|c| !c.is_ascii_digit())
            .unwrap_or(f.len());
        ms = format!("{:0<3}", &f[..end]).get(..3)?.parse().ok()?;
        rest = &f[end..];
    }
    let offset = match rest.as_bytes() {
        [] | [b'Z'] => 0,
        [s @ (b'+' | b'-'), h1, h2, b':', m1, m2] => {
            let two = |a: u8, b: u8| {
                (a.is_ascii_digit() && b.is_ascii_digit())
                    .then(|| i64::from(a - b'0') * 10 + i64::from(b - b'0'))
            };
            let v = two(*h1, *h2)? * 60 + two(*m1, *m2)?;
            if *s == b'-' {
                -v
            } else {
                v
            }
        }
        _ => return None,
    };
    // days since 1970-01-01, with the year starting in March
    let (y, m) = if m > 2 { (y, m - 3) } else { (y - 1, m + 9) };
    let days = 365 * y + y / 4 - y / 100 + y / 400 + (153 * m + 2) / 5 + d - 1 - 719_468;
    Some(((days * 86_400 + time) - offset * 60) * 1000 + ms)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_texts_and_arrays() {
        let p = Params::new(b"##TITLE=  x\n##$TD= 12 \n##$CMT1= <a \xb5 b>\n##$NO= <> \n##$D= (0..3) \n0 0 0 0 \n##$DW= 0.5\n##END= \n");
        assert_eq!((p.number("TD"), p.number("DW")), (Some(12.0), Some(0.5)));
        assert_eq!((p.text("CMT1"), p.text("NO")), (Some("a \u{b5} b"), None));
        let names: Vec<&str> = p.scalars().map(|x| x.0).collect();
        assert_eq!(names, ["TITLE", "TD", "CMT1", "DW"]);
        assert!(p.whole() && !Params::new(b"##$TD= 12\n##$DW= 0.5\n##EN").whole());
        assert!(!Params::new(b"##$TD= 12\n\0\0\0\0\n##END= \n").whole());
    }

    #[test]
    fn dates_with_an_offset() {
        let a = epoch_ms("2021-08-10T18:08:18.370+02:00").unwrap();
        assert_eq!(a, 1_628_611_698_370);
        assert_eq!(epoch_ms("2021-08-10T11:08:18.37-05:00"), Some(a));
        assert_eq!(epoch_ms("2000-02-29T00:00:00Z"), Some(951_782_400_000));
        for bad in [
            "",
            "10/08/2021",
            "2021-13-01T00:00:00",
            "2021-08-10T18:08:18 CET",
        ] {
            assert_eq!(epoch_ms(bad), None, "{bad}");
        }
    }
}
