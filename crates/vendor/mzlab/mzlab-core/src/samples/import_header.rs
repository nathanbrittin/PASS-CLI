//! The first row of a metadata table (`sample import`): what each column is, what is logged as not used, and which headers are refused because two name one field.

use std::collections::BTreeSet;

use super::out::obj;
use super::{phase, study};
use crate::error::Result;
use crate::samples::csv::bad;
use crate::samples::csv_fields::Cells;
use crate::samples::{Column, Table};

/// The columns of the table that are read besides the names of `field_of`.
pub(super) struct Read<'a> {
    pub(super) columns: Vec<(usize, &'a Column)>,
    pub(super) clocks: phase::Columns,
    pub(super) studied: study::Columns,
}

pub(super) fn read<'a>(
    table: &'a Table,
    head: &Cells,
    fields: &[Option<&'static str>],
    log: &mut Vec<String>,
    mappings: &mut Vec<String>,
) -> Result<Read<'a>> {
    let at = |f: &str| fields.iter().position(|x| *x == Some(f));
    let identity = [at("file"), at("sha256"), at("sub_sample")];
    let named = [at("sample_id"), at("kind"), at("blank_kind"), at("group")];
    let mut columns = Vec::new();
    let mut clocks = phase::Columns::default();
    let mut studied = study::Columns::default();
    let mut seen = BTreeSet::new();
    for (i, (h, _)) in head.iter().enumerate() {
        if matches!(fields[i], Some("sha256" | "sub_sample" | "blank_kind"))
            && fields[..i].contains(&fields[i])
        {
            return Err(bad(1, h));
        }
        if h.trim().is_empty() || (fields[i].is_none() && !seen.insert(h.trim())) {
            return Err(bad(1, h));
        }
        if fields[i].is_none()
            && let Some(column) = table.column(h.trim())
        {
            mappings.push(mapping(h, &column.name, column.kind.name()));
            columns.push((i, column));
            continue;
        }
        let clock = match fields[i] {
            None => clocks.take(i, h)?,
            Some(_) => None,
        };
        if let Some(field) = clock.or(studied.take(i, h)?) {
            mappings.push(mapping(h, field, "field"));
            continue;
        }
        if identity.contains(&Some(i)) {
            mappings.push(mapping(h, fields[i].unwrap(), "identity"));
        } else if named.contains(&Some(i)) {
            mappings.push(mapping(h, fields[i].unwrap(), "field"));
        } else {
            mappings.push(mapping(h, "", "ignored"));
            log.push(obj(&[
                ("what", "ignored_column".into()),
                ("row", "1".into()),
                ("file", String::new()),
                ("from", h.to_string()),
                ("to", String::new()),
            ]));
        }
    }
    Ok(Read {
        columns,
        clocks,
        studied,
    })
}

fn mapping(header: &str, target: &str, usage: &str) -> String {
    obj(&[
        ("header", header.into()),
        ("target", target.into()),
        ("usage", usage.into()),
    ])
}
