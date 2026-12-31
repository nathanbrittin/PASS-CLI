//! Continuous flow. A `.dxf` has one table of points per gas, twice: as acquired (`OrigDataBlock`) and as evaluated (`RawDataBlock`, first in the file). A `.cf`
//! has one `Trace Data` per gas, as the points of a `.scn`.

use super::cups::{self, after_points, labels, of_table, Cup, Label, MOST};
use super::parts::{as_text, f32_at, find, object_at, rows, text_at, texts, words, Rows, EMPTY};

/// The traces of one gas.
pub struct Table {
    pub name: String,
    pub cups: Vec<Option<Cup>>,
    pub rows: Rows,
    /// Rows the file says it has.
    pub declared: usize,
}

/// The number of columns of `b`, the start of `size` bytes of points: the only one that makes the abscissa grow by about the same step.
fn columns_of(b: &[u8], size: usize) -> Option<usize> {
    (1..=MOST).find(|n| {
        let width = 4 + 8 * n;
        let x: Vec<f32> = (0..8)
            .filter_map(|k| f32_at(b, k * width))
            .take(b.len() / width)
            .collect();
        let step = |w: &[f32]| w[1] - w[0];
        let first = x.get(..2).map_or(0.0, step);
        size.is_multiple_of(width)
            && x.len() > 2
            && first > 0.0
            && x[0] >= 0.0
            && x.windows(2).all(|w| (step(w) - first).abs() < 0.2 * first)
    })
}

/// The table of a gas that starts at `at` (its empty comment), and where it ends.
fn gas_at(b: &[u8], at: usize) -> Option<(Table, usize)> {
    if words(b, at + 4)? != [0, 1, 1] {
        return None;
    }
    let from = object_at(b, at + 16)?;
    let [one, size] = words(b, from)?;
    let (from, size) = (from + 8, size as usize);
    if one != 1 || size == 0 {
        return None;
    }
    let end = from.checked_add(size)?;
    let points = &b[from..end.min(b.len())];
    // after the points: their size again, an empty text, the number of columns, the gas
    let after = || {
        let [again, zero] = words(b, end)?;
        let (_, p) = text_at(b, end + 8)?;
        let [_, _, columns, _, _] = words(b, p)?;
        let (gas, _) = text_at(b, p + 20)?;
        (again as usize == size && zero == 0).then_some((columns as usize, gas))
    };
    let (columns, gas) = match after() {
        Some((n, gas)) if (1..=MOST).contains(&n) && size.is_multiple_of(4 + 8 * n) => (n, gas),
        _ => (columns_of(points, size)?, String::new()),
    };
    let table = Table {
        name: gas,
        cups: Vec::new(),
        rows: rows(points, columns),
        declared: size / (4 + 8 * columns),
    };
    Some((table, end))
}

/// The gases of the block `name`, up to `to`.
fn block(b: &[u8], from: usize, to: usize) -> Vec<Table> {
    let (mut v, mut at): (Vec<Table>, usize) = (Vec::new(), from);
    // the name of the gas also comes before its points
    let mut ends: Vec<usize> = Vec::new();
    while let Some(p) = find(&b[..to], &EMPTY, at) {
        let Some((mut t, end)) = gas_at(b, p) else {
            at = p + 1;
            continue;
        };
        if t.name.is_empty() {
            let before = texts(b, p.saturating_sub(120).max(from), p).last();
            t.name = before
                .filter(|(_, _, e)| *e == p)
                .map_or(String::new(), |x| x.0);
        }
        v.push(t);
        ends.push(end);
        at = end.min(to);
    }
    for k in 0..v.len() {
        let next = ends.get(k + 1).map_or(to, |e| (*e).min(to));
        let found = after_points(b, ends[k].min(to), next);
        let n = v[k].rows.y.len();
        // the collectors of this gas are the first ones: the next gas has its own after its points
        v[k].cups = found.into_iter().take(n).map(Some).collect();
    }
    v
}

/// The gases of a `.dxf`: each from the acquired points, or from the evaluated ones when the first are missing or shorter. The number of gases the file announces.
pub fn dxf(b: &[u8], all: &[Vec<Cup>]) -> (Vec<Table>, usize) {
    let place = |t: &str| {
        let mark = as_text(t);
        let at = find(b, &mark, 0)?;
        // the name is there twice, then a count
        let twice = find(b, &mark, at + 1).unwrap_or(at);
        let [zero, _, n] = words(b, twice + mark.len())?;
        Some((at, if zero == 0 { n as usize } else { 0 }))
    };
    let (raw, orig) = (place("RawDataBlock"), place("OrigDataBlock"));
    let end = b.len();
    let mut kept = match orig {
        Some((at, _)) => block(b, at, end),
        None => Vec::new(),
    };
    let evaluated = match raw {
        Some((at, _)) => block(b, at, orig.map_or(end, |o| o.0)),
        None => Vec::new(),
    };
    for (k, t) in evaluated.into_iter().enumerate() {
        let whole = |t: &Table| t.rows.x.len() as f64 / t.declared.max(1) as f64;
        match kept.get_mut(k) {
            Some(o) if whole(o) >= whole(&t) => {
                if o.name.is_empty() {
                    o.name = t.name;
                }
                if o.cups.is_empty() {
                    o.cups = t.cups;
                }
            }
            Some(o) => *o = t,
            None => kept.push(t),
        }
    }
    for (k, t) in kept.iter_mut().enumerate() {
        let own: Vec<Cup> = t.cups.iter().flatten().copied().collect();
        t.cups = of_table(own, all, k, t.rows.y.len());
    }
    let announced = [raw, orig].into_iter().flatten().map(|(_, n)| n);
    let announced = announced.filter(|&n| n <= 64).max().unwrap_or(0);
    (kept, announced)
}

/// A table of points as `.cf` and `.scn` files write it.
pub struct Points {
    pub table: Table,
    /// Where the table starts (its two counts) and where its points end.
    pub start: usize,
    pub end: usize,
}

/// The table of points whose object holds the mark at `at`: rows and columns before it, bytes after it.
fn points_at(b: &[u8], at: usize) -> Option<Points> {
    let [two, bytes] = words(b, at + 8)?;
    // the object before the mark: a number, or the name of its class
    let named = b"\x07\x00CBinary";
    let start = if b[..at].ends_with(named) {
        at.checked_sub(named.len() + 4 + 8)?
    } else {
        at.checked_sub(2 + 8)?
    };
    let [declared, columns] = words(b, start)?;
    let (declared, columns) = (declared as usize, columns as usize);
    let size = declared.checked_mul(4 + 8 * columns)?;
    if two != 2 || !(1..=MOST).contains(&columns) || declared == 0 || size != bytes as usize {
        return None;
    }
    let (from, end) = (at + 16, at + 16 + size);
    let table = Table {
        name: String::new(),
        cups: Vec::new(),
        rows: rows(&b[from.min(b.len())..end.min(b.len())], columns),
        declared,
    };
    Some(Points { table, start, end })
}

/// Every table of points from `from` on.
pub fn all_points(b: &[u8], from: usize) -> Vec<Points> {
    let mark = [&[2, 0, 0, 0], &EMPTY[..]].concat();
    let (mut v, mut at) = (Vec::new(), from);
    while let Some(p) = find(b, &mark, at) {
        at = p + 1;
        if let Some(t) = points_at(b, p) {
            at = t.end.min(b.len());
            v.push(t);
        }
    }
    v
}

/// The gases of a `.cf`: the tables named `Trace Data`, whose labels give the masses. The `Ratio Data` beside them are computed from the same points.
pub fn cf(b: &[u8], all: &[Vec<Cup>]) -> Vec<Table> {
    let mut v: Vec<Table> = Vec::new();
    for p in all_points(b, 0) {
        let near = texts(b, p.start.saturating_sub(300), p.start);
        let Some(gas) = near
            .filter_map(|(t, _, _)| t.strip_prefix("Trace Data").map(str::to_string))
            .last()
        else {
            continue;
        };
        let n = p.table.rows.y.len();
        let own = labels(b, p.end, p.end + 2_000, n).unwrap_or_default();
        let own: Vec<Cup> = own
            .into_iter()
            .filter_map(|l| match l {
                Label::Mass(c) => Some(c),
                Label::Number(_) => None,
            })
            .collect();
        v.push(Table {
            name: gas.trim().to_string(),
            cups: cups::of_table(own, all, v.len(), n),
            ..p.table
        });
    }
    v
}
