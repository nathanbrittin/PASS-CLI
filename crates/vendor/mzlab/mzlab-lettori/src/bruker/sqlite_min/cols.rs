//! `Sqlite::righe_cols` and the record decoder it shares with `record`: rows with only the wanted columns decoded.

use super::*;

impl Sqlite {
    /// Rows of `t` with only the columns `colonne` (positions in the table, `None` = a column the file lacks, read as NULL), in that order and with the same values `righe` gives for them: the
    /// `INTEGER PRIMARY KEY` filled in from the rowid and the key of a `WITHOUT ROWID` table put back in its place. The other columns of the record are skipped, not decoded, and `f` gets a vector
    /// that is reused from row to row.
    pub fn rows_cols<F>(&mut self, t: &Table, columns: &[Option<usize>], mut f: F) -> Result<()>
    where
        F: FnMut(&[Val]) -> Result<bool>,
    {
        // where in the record each wanted column lies
        let pos: Vec<Option<usize>> = match &t.ordine {
            Some(o) => columns
                .iter()
                .map(|c| c.and_then(|c| o.iter().rposition(|&x| x == c)))
                .collect(),
            None => columns.to_vec(),
        };
        let mut masked = vec![false; pos.iter().flatten().max().map_or(0, |&m| m + 1)];
        for &p in pos.iter().flatten() {
            masked[p] = true;
        }
        // a position asked twice is cloned the first time and moved the last
        let last: Vec<bool> = (0..pos.len())
            .map(|j| pos[j].is_none() || !pos[j + 1..].contains(&pos[j]))
            .collect();
        let alias = t.alias_rowid.filter(|_| t.ordine.is_none());
        let mut out: Vec<Val> = Vec::with_capacity(columns.len());
        self.typed = t.typed;
        let read = self.walk_with(t.radice, Some(&masked), |rowid, v| {
            out.clear();
            for (j, p) in pos.iter().enumerate() {
                out.push(match p.and_then(|p| v.get_mut(p).map(|x| (p, x))) {
                    Some((p, Val::Null)) if alias == Some(p) => Val::Int(rowid),
                    Some((_, x)) if last[j] => std::mem::replace(x, Val::Null),
                    Some((_, x)) => x.clone(),
                    None => Val::Null,
                });
            }
            f(&out)
        });
        self.typed = false;
        read
    }
}

/// Whether the record `b`, of a table with a type for every column, ends with an integer made of bytes of zero: a whole zero is a value of no bytes there,
/// so these bytes were never written. A real zero takes its 8 bytes (`0.0` given as a real), so zeros there say nothing and the value before is looked at.
pub(super) fn blank_end(b: &[u8]) -> bool {
    if b.last() != Some(&0) {
        return false;
    }
    let Some((end, mut at)) = varint(b) else {
        return false;
    };
    let mut kinds = Vec::new();
    while (at as u64) < end {
        let Some((t, k)) = b.get(at..).and_then(varint) else {
            return false;
        };
        kinds.push(t);
        at += k;
    }
    let mut stop = b.len();
    for t in kinds.into_iter().rev() {
        // the size of a number by its serial type; a text or a blob may end with zeros
        let size = match t {
            0 | 8 | 9 => continue,
            1..=4 => t as usize,
            5 => 6,
            6 | 7 => 8,
            _ => return false,
        };
        let Some(start) = stop.checked_sub(size).filter(|s| *s >= at) else {
            return false;
        };
        if b[start..stop].iter().any(|x| *x != 0) {
            return false;
        }
        if t != 7 {
            return true;
        }
        stop = start;
    }
    false
}

/// `record` into `out` (cleared first). With `voglio`, only the positions it marks `true` are decoded (text and blobs are not copied for the others, which are `Val::Null`); the whole record
/// is still checked, so a damaged one is refused the same way.
pub(super) fn record_in(
    b: &[u8],
    limits: &Limits,
    want: Option<&[bool]>,
    out: &mut Vec<Val>,
) -> Result<()> {
    out.clear();
    let (hl, o0) = varint(b).ok_or_else(|| broken("record header"))?;
    let hl = usize::try_from(hl).map_err(|_| broken("record header"))?;
    if hl > b.len() || hl < o0 {
        return Err(broken("record header"));
    }
    // first the count of the serial types (and its limit), then the types again with the bodies
    let (mut o, mut n) = (o0, 0u64);
    while o < hl {
        let (_, k) = varint(&b[o..hl]).ok_or_else(|| broken("serial type"))?;
        o += k;
        n += 1;
        limits.ok_entries(n)?;
    }
    out.reserve(n as usize);
    let (mut o, mut body) = (o0, hl);
    for pos in 0..n as usize {
        let (t, k) = varint(&b[o..hl]).ok_or_else(|| broken("serial type"))?;
        o += k;
        if want.is_some_and(|m| !m.get(pos).copied().unwrap_or(false)) {
            // checked, not copied
            bytes_of(t, b, &mut body)?;
            out.push(Val::Null);
            continue;
        }
        out.push(value(t, b, &mut body)?);
    }
    Ok(())
}

/// The bytes of a value of serial type `t` at `body`, which moves past them.
fn bytes_of<'a>(t: u64, b: &'a [u8], body: &mut usize) -> Result<&'a [u8]> {
    let len = match t {
        0 | 8 | 9 => 0,
        1 => 1,
        2 => 2,
        3 => 3,
        4 => 4,
        5 => 6,
        6 | 7 => 8,
        10 | 11 => return Err(broken("serial type")),
        n => ((n - 12) / 2) as usize,
    };
    let s = b
        .get(*body..body.checked_add(len).ok_or_else(|| broken("record"))?)
        .ok_or_else(|| broken("record body"))?;
    *body += len;
    Ok(s)
}

/// The value of serial type `t` at `body`, which moves past it.
pub(super) fn value(t: u64, b: &[u8], body: &mut usize) -> Result<Val> {
    let s = bytes_of(t, b, body)?;
    Ok(match t {
        0 => Val::Null,
        8 => Val::Int(0),
        9 => Val::Int(1),
        1..=6 => {
            let mut v: i64 = if s[0] & 0x80 != 0 { -1 } else { 0 };
            for &x in s {
                v = (v << 8) | i64::from(x);
            }
            Val::Int(v)
        }
        7 => Val::Real(f64::from_be_bytes(
            s.try_into().map_err(|_| broken("real"))?,
        )),
        n if n % 2 == 0 => Val::Blob(s.to_vec()),
        _ => Val::Text(String::from_utf8_lossy(s).into_owned()),
    })
}
