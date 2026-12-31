//! Text of the spectrum files (MGF, MSP, MassBank, SIRIUS `.ms`): the number formats and the SIRIUS compound and feature blocks that every writer shares.
//! `fixed` is the JavaScript `toFixed` the pages used to call (the exact decimal expansion, a tie rounds away from zero), so the files keep their digits.

use std::fmt::Write;

/// `v` with `d` decimals the way `Number.prototype.toFixed` writes it: the nearest value of the exact expansion, a tie away from zero. Not finite: `""`.
pub fn fixed(v: f64, d: usize) -> String {
    if !v.is_finite() {
        return String::new();
    }
    // 60 more digits hold the whole expansion of any double of these sizes, so the digit after the last kept one is the real one
    let wide = format!("{:.*}", d + 60, v.abs());
    let (int, frac) = wide.split_once('.').unwrap_or((&wide, ""));
    let mut digits: Vec<u8> = int.bytes().chain(frac.bytes().take(d)).collect();
    if frac.as_bytes().get(d).is_some_and(|c| *c >= b'5') {
        let mut i = digits.len();
        loop {
            if i == 0 {
                digits.insert(0, b'1');
                break;
            }
            i -= 1;
            if digits[i] == b'9' {
                digits[i] = b'0';
            } else {
                digits[i] += 1;
                break;
            }
        }
    }
    let cut = digits.len() - d;
    let mut s = String::new();
    if v < 0.0 {
        s.push('-');
    }
    s.push_str(&String::from_utf8_lossy(&digits[..cut]));
    if d > 0 {
        s.push('.');
        s.push_str(&String::from_utf8_lossy(&digits[cut..]));
    }
    s
}

/// `fixed` without the trailing zeros (and without a bare point): the numbers of a `.ms` file.
pub fn trimmed(v: f64, d: usize) -> String {
    let mut s = fixed(v, d);
    if s.contains('.') {
        let keep = s.trim_end_matches('0').trim_end_matches('.').len();
        s.truncate(keep);
    }
    s
}

/// Decimals for the intensities of one spectrum: 1, as these files always had, unless that would change a peak by more than 0.01 % of the base peak or
/// write a real peak as 0 (a spectrum scaled to 1 or 100, weak ion counts); then the fewest that do not. Peaks below a millionth of the base peak do not count.
pub fn intensity_decimals(it: impl Iterator<Item = f64> + Clone) -> usize {
    let it = it.filter(|y| y.is_finite() && *y > 0.0);
    let base = it.clone().fold(0.0_f64, f64::max);
    let kept = |d: usize| {
        let unit = 10f64.powi(d as i32);
        it.clone().filter(|y| *y >= base * 1e-6).all(|y| {
            let r = (y * unit).round() / unit;
            r > 0.0 && (r - y).abs() <= base * 1e-4
        })
    };
    (1..MAX_DECIMALS).find(|&d| kept(d)).unwrap_or(MAX_DECIMALS)
}

const MAX_DECIMALS: usize = 15;

/// The (de)protonated ion a polarity and a charge give when nobody named the adduct: `[M+H]+`, `[M-H]-`, `[M+2H]2+`, `[M-3H]3-`. A multiply charged ion keeps
/// its own name also in a `.ms` file (`sirius_block`): read as `[M+H]+` its formula would be wrong.
pub fn proton_ion(negative: bool, charge: u64) -> String {
    let sign = if negative { '-' } else { '+' };
    match charge {
        0 | 1 => format!("[M{sign}H]{sign}"),
        z => format!("[M{sign}{z}H]{z}{sign}"),
    }
}

/// The first line of a SIRIUS `.ms` file.
pub const SIRIUS_HEADER: &str =
    "# mzLab export for SIRIUS 6 (.ms). Spectra only; nothing here is an identification.";

/// The line above a compound SIRIUS cannot read.
const SIRIUS_CHARGE_NOTE: &str =
    "# multiply charged: SIRIUS cannot read this ion and would give its name to the next compound, so it is left as a comment";

/// The charge an ion name ends with is 2 or more: `[M+2H]2+`, `[M-3H]3-`.
pub fn is_multiply_charged(ion: &str) -> bool {
    ion.rsplit_once(']')
        .and_then(|(_, z)| z.trim().trim_end_matches(['+', '-']).parse::<u32>().ok())
        .is_some_and(|z| z > 1)
}

/// Adds the block of a compound that `write` makes. SIRIUS 6 skips a multiply charged ion but keeps its name, and the NEXT compound of the file takes that name:
/// the lines of such an ion are written as comments, so they stay in the file and every other compound keeps its own.
fn sirius_block(o: &mut String, ion: &str, write: impl FnOnce(&mut String)) {
    if !is_multiply_charged(ion) {
        return write(o);
    }
    let mut block = String::new();
    write(&mut block);
    let _ = writeln!(o, "\n{SIRIUS_CHARGE_NOTE}");
    for l in block.lines().filter(|l| !l.is_empty()) {
        let _ = writeln!(o, "# {l}");
    }
}

/// One MS2 spectrum of a compound: its collision energy (text as the caller writes it) and its peaks.
pub struct Ms2Block<'a> {
    pub collision: Option<&'a str>,
    pub peaks: &'a [(f64, f64)],
}

/// One compound of a `.ms` file; `rt_min` is in minutes (written in seconds).
pub struct SiriusCompound<'a> {
    pub name: &'a str,
    pub mass: f64,
    pub ion: &'a str,
    pub formula: Option<&'a str>,
    pub rt_min: Option<f64>,
    pub ms1: &'a [(f64, f64)],
    pub ms2: &'a [Ms2Block<'a>],
}

fn peaks(o: &mut String, p: &[(f64, f64)]) {
    let d = intensity_decimals(p.iter().map(|x| x.1));
    for (m, y) in p {
        let _ = writeln!(o, "{} {}", trimmed(*m, 5), trimmed(*y, d));
    }
}

/// The block of one compound, led by an empty line: name, parent mass, ionisation, formula and time when known, the MS1 and each MS2.
pub fn sirius_compound(o: &mut String, c: &SiriusCompound) {
    sirius_block(o, c.ion, |o| compound_lines(o, c));
}

fn compound_lines(o: &mut String, c: &SiriusCompound) {
    let _ = writeln!(o, "\n>compound {}", c.name);
    let _ = writeln!(o, ">parentmass {}", trimmed(c.mass, 5));
    let _ = writeln!(o, ">ionization {}", c.ion);
    if let Some(f) = c.formula {
        let _ = writeln!(o, ">formula {f}");
    }
    if let Some(rt) = c.rt_min {
        let _ = writeln!(o, ">rt {}s", trimmed(rt * 60.0, 1));
    }
    if !c.ms1.is_empty() {
        o.push_str(">ms1\n");
        peaks(o, c.ms1);
    }
    for s in c.ms2 {
        match s.collision {
            Some(e) => {
                let _ = writeln!(o, ">collision {e}");
            }
            None => o.push_str(">ms2\n"),
        }
        peaks(o, s.peaks);
    }
}

/// `v` with `d` decimals as Rust writes it (`{:.d$}`), without the trailing zeros: the numbers of the feature-table `.ms`, whose bytes the Flow exports keep.
pub fn rounded(v: f64, d: usize) -> String {
    let mut s = format!("{v:.d$}");
    if s.contains('.') {
        let keep = s.trim_end_matches('0').trim_end_matches('.').len();
        s.truncate(keep);
    }
    s
}

/// One feature of a feature table in a `.ms` file: named after the row, the ionisation of the polarity, no formula (SIRIUS finds it).
pub struct SiriusFeature<'a> {
    pub name: &'a str,
    pub mass: f64,
    pub ion: &'a str,
    pub rt_min: Option<f64>,
    pub ms1: &'a [(f64, f64)],
    pub ms2: &'a [(f64, f64)],
}

fn rounded_peaks(o: &mut String, p: &[(f64, f64)]) {
    let d = intensity_decimals(p.iter().map(|x| x.1));
    for (m, y) in p {
        let _ = writeln!(o, "{} {}", rounded(*m, 5), rounded(*y, d));
    }
}

/// The block of one feature, led by an empty line: the one writer of the Flow feature-table export and of the mzFinder table export.
pub fn sirius_feature(o: &mut String, f: &SiriusFeature) {
    sirius_block(o, f.ion, |o| feature_lines(o, f));
}

fn feature_lines(o: &mut String, f: &SiriusFeature) {
    let _ = writeln!(o, "\n>compound {}", f.name);
    let _ = writeln!(o, ">parentmass {}", rounded(f.mass, 5));
    let _ = writeln!(o, ">ionization {}", f.ion);
    if let Some(rt) = f.rt_min {
        let _ = writeln!(o, ">rt {}s", rounded(rt * 60.0, 1));
    }
    if !f.ms1.is_empty() {
        o.push_str(">ms1\n");
        rounded_peaks(o, f.ms1);
    }
    o.push_str(">ms2\n");
    rounded_peaks(o, f.ms2);
}

#[cfg(test)]
#[path = "specwrite_tests.rs"]
mod tests;
