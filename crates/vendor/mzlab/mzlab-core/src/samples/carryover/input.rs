//! Resolve ion identities before validating areas, which only matched report rows need.
use super::{bad_table, manual_id, Area, Result, Table};
use std::collections::{HashMap, HashSet};

fn parse_area([value, state, origin]: [&str; 3]) -> Result<Area> {
    let absent = origin == "no_peak" || matches!(state, "absent" | "no_peak");
    let area = if absent || value.is_empty() {
        None
    } else {
        Some(
            value
                .parse::<f64>()
                .ok()
                .filter(|v| v.is_finite())
                .ok_or_else(|| bad_table("invalid area"))?,
        )
    };
    let state = match state {
        _ if absent => "absent",
        "" if area.is_some() => "detected",
        "" => "absent",
        s => s,
    };
    Ok(Area {
        area,
        state: state.into(),
    })
}

type Input<'a> = (usize, [&'a str; 3], [&'a str; 3], &'a str, &'a str);

// Only repeated windows in matched injections need bounds. Single peaks may shift between files.
pub(super) fn index_cells(
    t: &mut Table,
    rows: Vec<Input<'_>>,
    manual: Option<[bool; 3]>,
    dry_run: bool,
) -> Result<()> {
    let matched: HashSet<_> = t.fileof.iter().flatten().copied().collect();
    let mut seen = HashSet::new();
    let repeated: HashSet<_> = rows
        .iter()
        .filter_map(|&(fi, ion, _, _, _)| {
            (manual.is_some() && matched.contains(&fi) && !seen.insert((fi, ion))).then_some(ion)
        })
        .collect();
    let mut ids = HashMap::new();
    for (fi, ion, area, start, end) in rows {
        let bounds = if repeated.contains(&ion) {
            if !matched.contains(&fi) {
                continue;
            }
            let (Ok(a), Ok(b)) = (start.parse::<f64>(), end.parse::<f64>()) else {
                return Err(bad_table("repeated windows require start_min and end_min"));
            };
            if !a.is_finite() || !b.is_finite() || a >= b {
                return Err(bad_table("invalid window bounds"));
            }
            format!(" [{a}-{b} min]")
        } else {
            String::new()
        };
        let ii = *ids.entry((ion, bounds)).or_insert_with_key(|(_, suffix)| {
            let name = manual.map_or_else(|| ion[0].to_owned(), |columns| manual_id(ion, columns));
            t.ids.push(name + suffix);
            t.ids.len() - 1
        });
        if dry_run || !matched.contains(&fi) {
            continue;
        }
        let area = parse_area(area)?;
        if let std::collections::hash_map::Entry::Vacant(e) = t.cells.entry((fi, ii)) {
            e.insert(area);
        } else if manual.is_none() {
            t.duplicates += 1;
        } else {
            return Err(bad_table("ambiguous integration windows"));
        }
    }
    Ok(())
}
