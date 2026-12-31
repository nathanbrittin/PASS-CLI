//! The signals of an LC/MSD run of ChemStation. The instrument takes up to four in turn, each with its own polarity, ion source and mode, and writes one file
//! for each: `MSD1.MS`, `MSD2.MS`... (the layout of `data.ms`). `ACQ.M/ACQ.MS`, the method in plain text, holds the settings of all of them: `Polarity=0` is the
//! first signal, `Polarity 2=0` the second. The high byte of the flag of a record is the number of its signal.

/// The files of the signals, in order.
pub(super) const FILES: [&str; 4] = ["MSD1.MS", "MSD2.MS", "MSD3.MS", "MSD4.MS"];
pub(super) const ACQ: &str = "ACQ.M/ACQ.MS";
pub(super) const INFO: &str = "MSACQINF.REG";

/// The number of the signal the file `name` holds, from 1.
pub(super) fn number(name: &str) -> Option<usize> {
    let at = FILES.iter().position(|f| f.eq_ignore_ascii_case(name))?;
    Some(at + 1)
}

/// What the method says of one signal.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Signal {
    /// As `ScanRec::polarity`: 0 positive, 1 negative, 2 not said.
    pub(super) polarity: i32,
    /// `APCI`, `ESI`, or nothing.
    pub(super) source: &'static str,
}

/// The settings of signal `n`. `Signal Summary` says source and polarity in words (`APos`, `ENeg`) and wins over the number of `Polarity`.
pub(super) fn signal(acq: Option<&[u8]>, n: usize) -> Signal {
    let text = String::from_utf8_lossy(acq.unwrap_or(&[]));
    let value = |name: &str| {
        text.lines().find_map(|l| {
            let (k, v) = l.split_once('=')?;
            let rest = k.trim().strip_prefix(name)?;
            let own = match rest.trim() {
                "" => 1,
                r => r.parse().ok()?,
            };
            (own == n).then(|| v.trim())
        })
    };
    let summary = value("Signal Summary").unwrap_or("");
    let polarity = match value("Polarity") {
        _ if summary.ends_with("Pos") => 0,
        _ if summary.ends_with("Neg") => 1,
        Some("0") => 0,
        Some("1") => 1,
        _ => 2,
    };
    let source = match summary.as_bytes() {
        [b'A', b'P' | b'N', ..] => "APCI",
        [b'E', b'P' | b'N', ..] => "ESI",
        _ => "",
    };
    Signal { polarity, source }
}

/// The model in the register of the run (`InstrumentType`, then a UTF-16 text after its length): `1956B`. The header of the data has only the name that
/// the laboratory gave to the instrument.
pub(super) fn model(reg: &[u8]) -> Option<String> {
    let key: Vec<u8> = b"InstrumentType".iter().flat_map(|c| [*c, 0]).collect();
    let at = reg.windows(key.len()).position(|w| w == key)? + key.len();
    let head = reg.get(at..at + 8)?;
    let len = usize::from(u16::from_le_bytes([head[6], head[7]]));
    let text = reg.get(at + 8..at + 8 + 2 * len)?;
    let plain = (1..=20).contains(&len)
        && head[..6] == [0xff, 0xff, 0, 0, 0, 0]
        && text
            .chunks(2)
            .all(|c| c[1] == 0 && (32..127).contains(&c[0]));
    plain.then(|| text.iter().step_by(2).map(|c| char::from(*c)).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    const ACQ: &[u8] =
        b"[General]\r\nSignal Summary=APos\r\nSignal Summary 2=ENeg\r\nSignal Summary 3=\r\n\
        Polarity=0\r\nPolarity 2=0\r\nPolarity 3=1\r\nPolarity 4=7\r\n";

    #[test]
    fn each_signal_has_its_own_settings() {
        let of = |n| signal(Some(ACQ), n);
        let is = |polarity, source| Signal { polarity, source };
        assert_eq!(
            [of(1), of(2), of(3), of(4)],
            [is(0, "APCI"), is(1, "ESI"), is(1, ""), is(2, "")]
        );
        assert_eq!(signal(None, 1), is(2, ""));
    }

    #[test]
    fn the_model_is_the_text_after_the_key() {
        let wide = |s: &str| -> Vec<u8> { s.bytes().flat_map(|c| [c, 0]).collect() };
        let mut b = vec![7u8; 5];
        b.extend(wide("InstrumentType"));
        b.extend([0xff, 0xff, 0, 0, 0, 0, 4, 0]);
        b.extend(wide("9999"));
        assert_eq!(model(&b).as_deref(), Some("9999"));
        assert_eq!(model(&b[..b.len() - 1]), None);
        assert_eq!(model(b"REGISTER FILE"), None);
    }
}
