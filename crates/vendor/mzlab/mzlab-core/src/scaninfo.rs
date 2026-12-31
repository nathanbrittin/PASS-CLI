//! `/api/scaninfo`: every name / value pair of the header of one scan as the source has it (`source::Scansioni`), plus the fields of the scan table
//! (`Item.scan_header` in `mzlab/explore.py`). Only the header up to `<binaryDataArrayList` is read from the mzML, never the arrays.

use crate::error::{Error, Result};
use crate::idxread::{ReadAt, Scan};
use crate::json::{round, Out};
use crate::readers::Field;
use crate::source::Scansioni;

/// The field a reader gives the resolution of each peak in (`m/z:resolution` joined by `;`): `scaninfo` writes it as numbers, apart from the header pairs.
pub const PEAK_RESOLUTION: &str = "thermo:peak_resolution";
/// The field with what the instrument says of single peaks (`m/z:name+name` joined by `;`, only the flagged ones).
pub const PEAK_FLAGS: &str = "thermo:peak_flags";
/// How `scaninfo` opens its last members, the resolutions and the flags of the peaks: who does not want them cuts the document at the first one.
pub const PEAK_KEYS: [&str; 2] = [",\"peak_resolution\":", ",\"peak_flags\":"];

const MARK: &[u8] = b"<binaryDataArrayList";

/// Header of a spectrum, read in small steps until the arrays begin.
pub(crate) fn header<M: ReadAt>(mzml: &mut M, start: u64, end: u64) -> Result<String> {
    let mut buf: Vec<u8> = Vec::new();
    let mut at = start;
    while at < end {
        let n = (end - at).min(8192) as usize;
        let from = buf.len();
        buf.resize(from + n, 0);
        mzml.read_at(at, &mut buf[from..])?;
        at += n as u64;
        // the marker may straddle two reads
        let look = from.saturating_sub(MARK.len());
        if let Some(p) = buf[look..].windows(MARK.len()).position(|w| w == MARK) {
            buf.truncate(look + p);
            break;
        }
    }
    Ok(String::from_utf8_lossy(&buf).into_owned())
}

fn is_word(c: char) -> bool {
    c.is_alphanumeric() || c == '_'
}

/// `(\w+)="([^"]*)"` found left to right, as `re.findall` does.
fn attrs(body: &str) -> Vec<(String, String)> {
    let s: Vec<char> = body.chars().collect();
    let mut out = vec![];
    let mut i = 0;
    while i < s.len() {
        if !is_word(s[i]) {
            i += 1;
            continue;
        }
        let mut j = i;
        while j < s.len() && is_word(s[j]) {
            j += 1;
        }
        if j + 1 < s.len() && s[j] == '=' && s[j + 1] == '"'
            && let Some(k) = s[j + 2..].iter().position(|&c| c == '"') {
                out.push((s[i..j].iter().collect(), s[j + 2..j + 2 + k].iter().collect()));
                i = j + 2 + k + 1;
                continue;
            }
        i = j;
    }
    out
}

/// An attribute as the XML text means it: a title written `File:&quot;a.wiff&quot;` reads `File:"a.wiff"`.
fn unescape(v: &str) -> String {
    if !v.contains('&') {
        return v.to_string();
    }
    crate::method::xml_unescape(&v.replace("&apos;", "'"))
}

/// `<(cvParam|userParam)\b([^>]*?)/?>`: the name, value, unit and accession of every parameter that has a name.
pub(crate) fn campi(head: &str) -> Vec<Field> {
    let mut out = vec![];
    let mut rest = head;
    while let Some(p) = rest.find('<') {
        let tail = &rest[p + 1..];
        let tag = ["cvParam", "userParam"].into_iter().find(|t| tail.starts_with(t));
        let boundary = tag.is_some_and(|t| !tail[t.len()..].chars().next().is_some_and(is_word));
        let Some(end) = tail.find('>').filter(|_| boundary) else {
            rest = tail;
            continue;
        };
        let body = &tail[tag.unwrap().len()..end];
        let body = body.strip_suffix('/').unwrap_or(body);
        let a = attrs(body);
        let get = |k: &str| a.iter().rev().find(|(n, _)| n == k).map(|(_, v)| unescape(v));
        if let Some(name) = get("name").filter(|n| !n.is_empty()) {
            out.push(Field {
                name,
                valore: get("value").unwrap_or_default(),
                unita: get("unitName"),
                cv: get("accession"),
            });
        }
        rest = &tail[end + 1..];
    }
    out
}

/// The JSON of `/api/scaninfo` for scan `sid` of `scans` (the rows of the index); the header fields come from the source (the mzML by offset). `timed`: the file states
/// retention times (`Index::no_times`); `tic`: `Index::scan_tic`.
pub fn scaninfo<M: Scansioni + ?Sized>(scans: &[Scan], timed: bool, sid: usize, tic: Option<(f64, bool)>, mzml: &mut M) -> Result<String> {
    let sc = scans.get(sid).ok_or_else(|| Error::new("err.scan.outside"))?;
    let (peaks, fields): (Vec<_>, Vec<_>) = mzml.scan_header(sc)?.into_iter().partition(|f| [PEAK_RESOLUTION, PEAK_FLAGS].contains(&f.name.as_str()));
    let mut o = Out::default();
    o.raw("{\"sid\":").int(sid as i64).raw(",\"no\":").int(sc.number(sid)).raw(",\"filter\":").str(&sc.filter);
    o.raw(",\"rt\":").opt(timed.then(|| round(sc.rt, 4))).raw(",\"level\":").int(sc.level as i64);
    o.raw(",\"polarity\":").str(match sc.polarity {
        1 => "positive",
        -1 => "negative",
        _ => "?",
    });
    o.raw(",\"profile\":").raw(if sc.profile { "true" } else { "false" });
    // the selected ion, else the centre of the window
    let prec = match (sc.iso, sc.precursor) {
        (_, Some(p)) if p != 0.0 => Some(p),
        (Some((a, b)), _) => Some((a + b) / 2.0),
        _ => None,
    };
    o.raw(",\"prec\":").opt(prec.map(|p| round(p, 5)));
    match sc.iso {
        Some((a, b)) => o.raw(",\"iso\":[").num(round(a, 4)).raw(",").num(round(b, 4)).raw("]"),
        None => o.raw(",\"iso\":null"),
    };
    o.raw(",\"act\":");
    match &sc.act {
        Some(a) => o.str(a),
        None => o.raw("null"),
    };
    o.raw(",\"ce\":").opt(sc.collision_energy).raw(",\"res\":").opt(sc.res).raw(",\"analyzer\":");
    match &sc.an {
        Some(a) => o.str(a),
        None => o.raw("null"),
    };
    o.raw(",\"tic\":").opt(tic.map(|t| t.0));
    // the file states no total: this one is the sum of the points
    if tic.is_some_and(|t| t.1) {
        o.raw(",\"tic_summed\":true");
    }
    o.raw(",\"key\":").str(&sc.key()).raw(",\"pairs\":[");
    for (i, f) in fields.iter().enumerate() {
        let unit = f.unita.as_deref().unwrap_or("");
        o.raw(if i > 0 { "," } else { "" }).raw("{\"name\":").str(&f.name).raw(",\"value\":").str(&f.valore).raw(",\"unit\":").str(unit).raw("}");
    }
    o.raw("]");
    for f in &peaks {
        if f.name == PEAK_FLAGS {
            flags(&mut o, &f.valore);
        } else {
            resolutions(&mut o, &f.valore);
        }
    }
    o.raw("}");
    Ok(o.0)
}

/// `,"peak_resolution":{"mz":[..],"resolution":[..]}` of a `PEAK_RESOLUTION` field.
fn resolutions(o: &mut Out, text: &str) {
    let pair = |p: &str| p.split_once(':').and_then(|(m, r)| Some((m.parse::<f64>().ok()?, r.parse::<f64>().ok()?)));
    let (mz, res): (Vec<_>, Vec<_>) = text.split(';').filter_map(pair).unzip();
    o.raw(PEAK_KEYS[0]).raw("{\"mz\":").floats(&mz).raw(",\"resolution\":").floats(&res).raw("}");
}

/// `,"peak_flags":{"mz":[..],"flags":["exception","merged+fragmented",..]}` of a `PEAK_FLAGS` field.
fn flags(o: &mut Out, text: &str) {
    let pair = |p: &'_ str| p.split_once(':').and_then(|(m, f)| Some((m.parse::<f64>().ok()?, f.to_string())));
    let (mz, names): (Vec<_>, Vec<_>) = text.split(';').filter_map(pair).unzip();
    o.raw(PEAK_KEYS[1]).raw("{\"mz\":").floats(&mz).raw(",\"flags\":").strs(&names).raw("}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_pairs() {
        let h = r#"<spectrum><cvParam cvRef="MS" accession="MS:1" name="ms level" value="1"/><userParam name="x" value="a" unitName="s" /><cvParamX name="no"/><cvParam name=""/></spectrum>"#;
        let p: Vec<_> = campi(h).into_iter().map(|c| (c.name, c.valore, c.unita, c.cv)).collect();
        assert_eq!(p, vec![("ms level".into(), "1".into(), None, Some("MS:1".into())), ("x".into(), "a".into(), Some("s".into()), None)]);
    }

    #[test]
    fn unescapes_the_entities_of_a_value() {
        let h = r#"<spectrum><cvParam name="spectrum title" value="s.1. File:&quot;a.wiff&quot;, it&apos;s &lt;x&gt; &amp;amp"/></spectrum>"#;
        let p: Vec<_> = campi(h).into_iter().map(|c| c.valore).collect();
        assert_eq!(p, vec!["s.1. File:\"a.wiff\", it's <x> &amp".to_string()]);
    }

    #[test]
    fn the_resolutions_of_the_peaks_are_numbers() {
        let mut o = Out::default();
        resolutions(&mut o, "150.00012:60000;250.5:47100");
        assert_eq!(o.0, r#","peak_resolution":{"mz":[150.00012,250.5],"resolution":[60000,47100]}"#);
    }

    #[test]
    fn the_flags_of_the_peaks_are_names() {
        let mut o = Out::default();
        flags(&mut o, "150.00012:exception;250.5:merged+fragmented");
        assert_eq!(o.0, r#","peak_flags":{"mz":[150.00012,250.5],"flags":["exception","merged+fragmented"]}"#);
    }

    #[test]
    fn outside() {
        assert_eq!(scaninfo(&[], true, 0, None, &mut Vec::<u8>::new()).unwrap_err().key, "err.scan.outside");
    }
}
