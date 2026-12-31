//! A composition as WURCS 2.0: the residues with unknown ring, anomer and configuration, and n-1 bonds that may join any two of them (the form of the
//! composition entries of GlyTouCan). GlycoCT is not written: it needs a topology, which a composition does not have.

use super::residues::{sugars, Counts, DHEX, HEX, HEXNAC, NEUAC, NEUGC};

const CODES: [(usize, &str); 5] = [
    (HEXNAC, "[uxxxxh_2*NCC/3=O]"),
    (HEX, "[uxxxxh]"),
    (DHEX, "[uxxxxm]"),
    (NEUAC, "[Aad21122h-2x_2-6_5*NCC/3=O]"),
    (NEUGC, "[Aad21122h-2x_2-6_5*NCCO/3=O]"),
];

/// None when a residue has no code here (sulfate and phosphate have no position to write) or the residues outnumber the letters.
pub fn of(c: &Counts) -> Option<String> {
    let n = sugars(c) as usize;
    let known: u32 = CODES.iter().map(|&(i, _)| u32::from(c[i])).sum();
    if n == 0 || n > 52 || c.iter().map(|&k| u32::from(k)).sum::<u32>() != known {
        return None;
    }
    let n = i64::from(n as u32);
    let (mut codes, mut seq, mut any, mut bonds) =
        (String::new(), String::new(), String::new(), String::new());
    let (mut kinds, mut at) = (0i64, 0u8);
    for &(i, code) in CODES.iter().filter(|x| c[x.0] > 0) {
        kinds += 1;
        codes.push_str(code);
        for _ in 0..c[i] {
            if at > 0 {
                seq.push('-');
                any.push('|');
            }
            seq.push_str(&kinds.to_string());
            any.push(char::from(if at < 26 { b'a' + at } else { b'A' + at - 26 }));
            any.push('?');
            at += 1;
        }
    }
    for i in 1..n {
        bonds.push_str(if i > 1 { "_" } else { "" });
        for t in [&any, "}-{", &any] {
            bonds.push_str(t);
        }
    }
    let mut out = String::from("WURCS=2.0/");
    for t in [
        &kinds.to_string(),
        ",",
        &n.to_string(),
        ",",
        &(n - 1).to_string(),
        "/",
        &codes,
        "/",
        &seq,
        "/",
        &bonds,
    ] {
        out.push_str(t);
    }
    Some(out)
}
