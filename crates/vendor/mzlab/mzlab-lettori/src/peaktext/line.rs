//! One line of the file: its numbers, its fields.

/// The text of a line: UTF-8, else one character per byte.
pub(super) fn decode(b: &[u8]) -> String {
    match std::str::from_utf8(b) {
        Ok(t) => t.to_string(),
        Err(_) => b.iter().map(|&c| char::from(c)).collect(),
    }
}

/// A finite number; `500,12` is one too, as some programs write it in the language of the computer.
pub(super) fn number(w: &str) -> Option<f64> {
    let v = match w.parse::<f64>() {
        Ok(v) => v,
        Err(_) if !w.contains('.') => w.replacen(',', ".", 1).parse().ok()?,
        Err(_) => return None,
    };
    v.is_finite().then_some(v)
}

/// The words of a line: parted by spaces, tabs or semicolons, else by commas.
pub(super) fn words(line: &str) -> Vec<&str> {
    let part = |c: char| c.is_whitespace() || c == ';';
    let found: Vec<&str> = line
        .split(part)
        .map(|w| w.trim_end_matches(','))
        .filter(|w| !w.is_empty())
        .collect();
    match found[..] {
        [one] => one.split(',').filter(|w| !w.is_empty()).collect(),
        _ => found,
    }
}

/// All the numbers of a line; `None` when a word of it is not a number.
pub(super) fn numbers(line: &[u8]) -> Option<Vec<f64>> {
    let t = std::str::from_utf8(line).ok()?;
    let all: Option<Vec<f64>> = words(t).into_iter().map(number).collect();
    all.filter(|v| !v.is_empty())
}

/// The m/z and the intensity at the start of a line; what follows (the charge of a fragment, a note) is not read.
pub(super) fn peak(line: &[u8]) -> Option<(f64, f32)> {
    let t = std::str::from_utf8(line).ok()?;
    let mut w = words(t).into_iter().map(number);
    let (x, y) = (w.next()??, w.next()??);
    (x > 0.0).then_some((x, y as f32))
}

/// `2+`, `+2`, `2` or `1-`: the charge without its sign (`None` for 0 or for more than one, `2+ and 3+`) and the sign, 0 when it is not written.
pub(super) fn charge(t: &str) -> (Option<i32>, i8) {
    let sign = match (t.contains('+'), t.contains('-')) {
        (true, false) => 1,
        (false, true) => -1,
        _ => 0,
    };
    let mut all = t
        .split(|c: char| !c.is_ascii_digit())
        .filter(|w| !w.is_empty());
    let one = all.next().filter(|_| all.next().is_none());
    let n = one.and_then(|w| w.parse().ok()).filter(|n| *n > 0);
    (n, sign)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_numbers_of_a_peak_in_every_way_they_are_parted() {
        for t in [
            "150.25 30",
            "150.25\t30",
            " 150.25,30",
            "150.25, 30",
            "150.25;30",
            "150,25\t30",
            "150,25;30,0",
            "150.25 30 2+",
            "1.5025e2 30",
        ] {
            assert_eq!(peak(t.as_bytes()), Some((150.25, 30.0)), "{t}");
        }
        for t in ["", "150.25", "a 30", "150.25 b", "nan 30", "0 30", "-1 30"] {
            assert_eq!(peak(t.as_bytes()), None, "{t}");
        }
    }

    #[test]
    fn a_charge_has_one_number_and_a_sign() {
        assert_eq!(charge("2+"), (Some(2), 1));
        assert_eq!(charge("+2"), (Some(2), 1));
        assert_eq!(charge("1-"), (Some(1), -1));
        assert_eq!(charge("3"), (Some(3), 0));
        assert_eq!(charge("2+ and 3+"), (None, 1));
        assert_eq!(charge("0"), (None, 0));
    }
}
