//! The canonical JSON of `samples/1` (`docs/schemi/samples-1.json`) and its reader: `schema` first, then the keys in alphabetical
//! order, files sorted by injection order (then by their own bytes; as given when it is not known), columns and free values by name, so equal metadata give the same bytes
//! and the same SHA-256 whatever the order they were written in.

use super::json::{bad, number, opt_text, text};
use super::{Cell, Column, ColumnType, FileData, Sample, Table, SCHEMA};
use crate::budget::sha256_hex;
use crate::error::Result;
use crate::json::{parse, Out, Value};

fn opt_str(j: &mut Out, v: Option<&str>) {
    match v {
        Some(s) => j.str(s),
        None => j.raw("null"),
    };
}

fn cell(j: &mut Out, c: &Cell) {
    match c {
        Cell::Text(t) => j.str(t),
        Cell::Number(x) => j.num(*x),
    };
}

fn range(j: &mut Out, a: &str, b: &str, v: Option<(f64, f64)>) {
    j.raw(",\"").raw(a).raw("\":").opt(v.map(|x| x.1));
    j.raw(",\"").raw(b).raw("\":").opt(v.map(|x| x.0));
}

fn file_data(j: &mut Out, d: &FileData) {
    j.raw("{\"instrument\":").str(&d.instrument);
    j.raw(",\"method\":").str(&d.method);
    range(j, "mz_max", "mz_min", d.mz);
    range(j, "rt_max", "rt_min", d.rt);
    j.raw(",\"scans\":").opt(d.scans.map(f64::from));
    if d.polarity_mixed {
        j.raw(",\"polarity_mixed\":true");
    }
    j.raw("}");
}

fn optional_id(j: &mut Out, key: &str, value: &str) {
    if !value.is_empty() {
        j.raw(",").str(key).raw(":").str(value);
    }
}

/// One file, keys in alphabetical order.
fn one(c: &Sample) -> String {
    let mut j = Out::default();
    j.raw("{\"acquired\":");
    opt_str(&mut j, c.acquired.as_deref());
    super::phase_fields::write_clock(
        &mut j,
        "adsorption_time",
        "adsorption_time_unit",
        c.adsorption_time,
        &c.adsorption_time_unit,
    );
    j.raw(",\"batch\":").str(&c.batch);
    j.raw(",\"blank_kind\":");
    opt_str(&mut j, c.blank_kind.as_deref());
    optional_id(&mut j, "channel_id", &c.channel_id);
    j.raw(",\"compound\":").str(&c.compound);
    j.raw(",\"concentration\":").opt(c.conc);
    j.raw(",\"concentration_unit\":");
    opt_str(&mut j, c.unit.as_deref());
    optional_id(&mut j, "condition_id", &c.condition_id);
    optional_id(&mut j, "experiment_id", &c.experiment_id);
    j.raw(",\"extra\":{");
    let mut x: Vec<&(String, Cell)> = c.extra.iter().collect();
    crate::sortc::slice_by(&mut x, |a, b| a.0.cmp(&b.0));
    for (i, (k, v)) in x.into_iter().enumerate() {
        j.raw(if i > 0 { "," } else { "" }).str(k).raw(":");
        cell(&mut j, v);
    }
    j.raw("},\"file\":").str(&c.file);
    if let Some(d) = &c.file_data {
        j.raw(",\"file_data\":");
        file_data(&mut j, d);
    }
    j.raw(",\"group\":").str(&c.group);
    optional_id(&mut j, "injection_id", &c.injection_id);
    j.raw(",\"injection_order\":").int(c.order as i64);
    super::phase_fields::write_clock(
        &mut j,
        "irradiation_time",
        "irradiation_time_unit",
        c.irradiation_time,
        &c.irradiation_time_unit,
    );
    j.raw(",\"istd\":")
        .raw(if c.istd { "true" } else { "false" });
    j.raw(",\"kind\":").str(&c.kind);
    j.raw(",\"matrix\":").str(&c.matrix);
    j.raw(",\"note\":").str(&c.note);
    if !c.phase.is_empty() {
        optional_id(&mut j, "phase", &c.phase);
        j.raw(r#","phase_confirmed":"#)
            .raw(if c.phase_confirmed { "true" } else { "false" });
    }
    optional_id(&mut j, "phase_id", &c.phase_id);
    j.raw(",\"polarity\":").opt(c.polarity.map(f64::from));
    optional_id(&mut j, "reactor_id", &c.reactor_id);
    j.raw(",\"reinjection\":")
        .raw(if c.reinjection { "true" } else { "false" });
    j.raw(",\"replicate\":").int(c.replicate as i64);
    j.raw(",\"sample_id\":").str(&c.sample_id);
    j.raw(",\"series\":").str(&c.series);
    j.raw(",\"sha256\":").str(&c.sha256);
    j.raw(",\"sub_sample\":").str(&c.sub);
    j.raw(",\"time\":").opt(c.time);
    j.raw(",\"time_confirmed\":")
        .raw(if c.time_confirmed { "true" } else { "false" });
    j.raw(",\"time_min\":").opt(c.time_min);
    j.raw(",\"time_unit\":").str(&c.time_unit).raw("}");
    j.0
}

fn column(j: &mut Out, c: &Column) {
    j.raw("{\"kind\":").str(c.kind.name());
    j.raw(",\"name\":").str(&c.name);
    if c.required {
        j.raw(",\"required\":true");
    }
    if let Some(v) = &c.values {
        let mut v = v.clone();
        crate::sortc::slice_ord(&mut v);
        v.dedup();
        j.raw(",\"values\":[");
        for (i, x) in v.iter().enumerate() {
            j.raw(if i > 0 { "," } else { "" }).str(x);
        }
        j.raw("]");
    }
    j.raw("}");
}

/// `{"schema":"samples/1","columns":[...],"samples":[...]}`; the files are sorted by `injection_order`, then by their own bytes; the ones without a place come last, in the order given.
pub fn table_to_json(t: &Table) -> String {
    let mut files: Vec<(u32, String)> = t.samples.iter().map(|c| (c.order, one(c))).collect();
    // the files without a place come after the others, as they were given
    crate::sortc::slice_by(&mut files, |a, b| match (a.0, b.0) {
        (0, 0) => std::cmp::Ordering::Equal,
        (0, _) => std::cmp::Ordering::Greater,
        (_, 0) => std::cmp::Ordering::Less,
        _ => a.cmp(b),
    });
    let mut cols: Vec<&Column> = t.columns.iter().collect();
    crate::sortc::slice_by(&mut cols, |a, b| a.name.cmp(&b.name));
    let mut j = Out::default();
    j.raw("{\"schema\":").str(SCHEMA).raw(",\"columns\":[");
    for (i, c) in cols.into_iter().enumerate() {
        j.raw(if i > 0 { "," } else { "" });
        column(&mut j, c);
    }
    j.raw("],\"samples\":[");
    for (i, (_, f)) in files.iter().enumerate() {
        j.raw(if i > 0 { "," } else { "" }).raw(f);
    }
    j.raw("]}");
    j.0
}

/// SHA-256 of the canonical JSON.
pub fn table_digest(t: &Table) -> String {
    sha256_hex(table_to_json(t).as_bytes())
}

fn polarity(v: &Value) -> Result<Option<i8>> {
    match number(v, "polarity")? {
        None => Ok(None),
        Some(x) if x == 1.0 || x == -1.0 => Ok(Some(x as i8)),
        _ => Err(bad()),
    }
}

fn cell_of(v: &Value) -> Result<Cell> {
    match v {
        Value::Num(x) if x.is_finite() => Ok(Cell::Number(*x)),
        Value::Str(s) => Ok(Cell::Text(s.clone())),
        _ => Err(bad()),
    }
}

fn range_of(d: &Value, hi: &str, lo: &str) -> Result<Option<(f64, f64)>> {
    Ok(number(d, lo)?.zip(number(d, hi)?))
}

/// The fields `samples/1` adds, all optional (a `samples/1` has none): read into `c`.
pub(super) fn read_new(v: &Value, c: &mut Sample) -> Result<()> {
    let s = |k: &str| -> Result<String> { Ok(opt_text(v, k, &[])?.unwrap_or_default()) };
    c.channel_id = s("channel_id")?;
    c.condition_id = s("condition_id")?;
    c.experiment_id = s("experiment_id")?;
    c.injection_id = s("injection_id")?;
    c.phase_id = s("phase_id")?;
    c.reactor_id = s("reactor_id")?;
    super::phase_fields::read(v, c)?;
    c.sub = s("sub_sample")?;
    c.reinjection = v.get("reinjection").and_then(|x| x.bool()).unwrap_or(false);
    c.sample_id = s("sample_id")?;
    c.matrix = s("matrix")?;
    c.batch = s("batch")?;
    c.group = s("group")?;
    c.acquired = opt_text(v, "acquired", &[])?;
    c.polarity = polarity(v)?;
    if let Some(Value::Obj(o)) = v.get("extra") {
        for (k, x) in o {
            c.set_extra(k, cell_of(x)?);
        }
    }
    if let Some(d @ Value::Obj(_)) = v.get("file_data") {
        c.file_data = Some(FileData {
            instrument: opt_text(d, "instrument", &[])?.unwrap_or_default(),
            method: opt_text(d, "method", &[])?.unwrap_or_default(),
            mz: range_of(d, "mz_max", "mz_min")?,
            rt: range_of(d, "rt_max", "rt_min")?,
            scans: number(d, "scans")?.map(|x| x as u32),
            polarity_mixed: d
                .get("polarity_mixed")
                .and_then(|x| x.bool())
                .unwrap_or(false),
        });
    }
    Ok(())
}

fn read_column(v: &Value) -> Result<Column> {
    let kind = ColumnType::from_name(&text(v, "kind")?).ok_or_else(bad)?;
    let mut c = Column::new(&text(v, "name")?, kind);
    c.required = v.get("required").and_then(|x| x.bool()).unwrap_or(false);
    if let Some(a) = v.get("values") {
        c.values = Some(
            a.arr()
                .iter()
                .map(|x| x.str().map(str::to_string).ok_or_else(bad))
                .collect::<Result<_>>()?,
        );
    }
    Ok(c)
}

/// Reads a `samples/1` document: the files in the order written, the declared columns (none when the document has no `columns`).
pub fn table_from_value(doc: &Value) -> Result<Table> {
    let samples = super::from_value(doc)?;
    let columns = doc
        .get("columns")
        .map(|a| a.arr().iter().map(read_column).collect::<Result<_>>())
        .transpose()?
        .unwrap_or_default();
    Ok(Table { samples, columns })
}

pub fn table_from_json(bytes: &[u8]) -> Result<Table> {
    table_from_value(&parse(bytes)?)
}
