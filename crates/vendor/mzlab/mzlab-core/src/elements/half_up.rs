//! Rounding of the masses shown at few decimals: half goes up, on the decimal text.

use crate::json::round;

/// Round half up (not banker's rounding): 364.05 -> 364.1, 200.5 -> 201. Works on the decimal text of `round(x, 9)`, like `Decimal(repr(...))`.
pub fn round_half_up(x: f64, digits: usize) -> f64 {
    let r = round(x, 9);
    let neg = r < 0.0;
    let s = format!("{}", r.abs());
    let (ip, fp) = s.split_once('.').unwrap_or((&s, ""));
    let mut d: Vec<u8> = ip
        .bytes()
        .chain(fp.bytes().chain(std::iter::repeat(b'0')).take(digits + 1))
        .map(|b| b - b'0')
        .collect();
    let keep = ip.len() + digits;
    let up = d.get(keep).copied().unwrap_or(0) >= 5;
    d.truncate(keep);
    if up {
        let mut i = d.len();
        loop {
            if i == 0 {
                d.insert(0, 1);
                break;
            }
            i -= 1;
            if d[i] == 9 {
                d[i] = 0;
            } else {
                d[i] += 1;
                break;
            }
        }
    }
    let int_len = d.len() - digits;
    let t: String = d[..int_len]
        .iter()
        .map(|v| (v + b'0') as char)
        .collect::<String>()
        + "."
        + &d[int_len..]
            .iter()
            .map(|v| (v + b'0') as char)
            .collect::<String>();
    let v: f64 = t.parse().unwrap_or(0.0);
    if neg {
        -v
    } else {
        v
    }
}
