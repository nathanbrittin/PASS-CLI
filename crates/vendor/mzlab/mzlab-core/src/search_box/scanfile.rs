//! Jumps to a scan or a file typed in the search box: «scan 1234», «#s1234», «index 1233» (0-based), «scan 1234 in A_01», and a piece of a file name
//! («A_01», «blank»). The page sends the open files (`files: [{k, name}]`); the scan number is turned into a time by the page, which knows the scan list.

use super::{Answer, Req, Row};

/// What a scan jump reads: the scan number (1-based) and the piece of file name after «in», if any.
pub struct ScanRef<'a> {
    pub n: u64,
    pub file: Option<&'a str>,
}

fn strip_ci<'a>(s: &'a str, p: &str) -> Option<&'a str> {
    let head = s.get(..p.len())?;
    head.eq_ignore_ascii_case(p).then(|| &s[p.len()..])
}

/// «scan 1234», «scan: 1234», «#s1234», «index 1233» (the index counts from 0), each with an optional « in NAME».
pub fn scan_ref(q: &str) -> Option<ScanRef<'_>> {
    let s = q.trim();
    let (rest, zero) = if let Some(r) = strip_ci(s, "scan") {
        (r.trim_start_matches([' ', ':', '=', '#']), 0)
    } else if let Some(r) = strip_ci(s, "#s") {
        (r, 0)
    } else {
        let r = strip_ci(s, "index")?;
        (r.trim_start_matches([' ', ':', '=']), 1)
    };
    let digits = rest.bytes().take_while(u8::is_ascii_digit).count();
    let n: u64 = rest.get(..digits)?.parse().ok()?;
    let tail = rest[digits..].trim();
    let file = if tail.is_empty() {
        None
    } else {
        Some(strip_ci(tail, "in ")?.trim()).filter(|f| !f.is_empty())
    };
    Some(ScanRef { n: n + zero, file })
}

/// A name without the signs people leave out when they type it: lower case letters and digits only.
fn plain(s: &str) -> String {
    s.chars()
        .filter(|c| c.is_alphanumeric())
        .flat_map(char::to_lowercase)
        .collect()
}

/// The open files whose name holds the typed piece, `(k, name)`, at most `max`.
fn matches<'a>(q: &'a Req, piece: &str, max: usize) -> Vec<(i64, &'a str)> {
    let want = plain(piece);
    let Some(files) = q.files.filter(|_| !want.is_empty()) else {
        return Vec::new();
    };
    files
        .iter()
        .filter_map(|f| Some((f.get("k")?.f64()? as i64, f.get("name")?.str()?)))
        .filter(|(_, name)| plain(name).contains(&want))
        .take(max)
        .collect()
}

/// The answer of a scan jump; `true` when the text was one (the rest of the search box then stays out of it).
pub(super) fn scan_rows(q: &Req, out: &mut Answer) -> bool {
    let Some(r) = scan_ref(&q.text) else {
        return false;
    };
    let file = match r.file {
        Some(f) => match matches(q, f, 1).first() {
            Some(&m) => Some(m),
            None => return true,
        },
        None => None,
    };
    if q.scans && r.n > 0 {
        let args = match file {
            Some((k, _)) => format!("{{\"n\":{},\"k\":{k}}}", r.n),
            None => format!("{{\"n\":{}}}", r.n),
        };
        let mut row = Row::new("go_rt", "pal.go.scan").v("n", &r.n.to_string());
        if let Some((_, name)) = file {
            row = Row::new("go_rt", "pal.go.scanin")
                .v("n", &r.n.to_string())
                .v("file", name);
        }
        out.groups
            .push(("jump", "pal.res.jump", vec![row.act("", "go_scan", &args)]));
    }
    true
}

/// A piece of a file name: the open files that hold it, each one a row that makes it the active file and shows it.
pub(super) fn file_rows(q: &Req, out: &mut Answer) {
    let rows: Vec<_> = matches(q, q.text.trim(), 8)
        .into_iter()
        .map(|(k, name)| {
            Row::new("file", "pal.file.pick").v("name", name).act(
                "",
                "file_pick",
                &format!("{{\"k\":{k}}}"),
            )
        })
        .collect();
    if !rows.is_empty() {
        out.groups.push(("files", "pal.res.files", rows));
    }
}
