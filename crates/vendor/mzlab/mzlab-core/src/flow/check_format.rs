//! The formats of the ports in `flow check`: the format of a file by its name, and whether what a step writes fits what another reads (`err.flow.port.format`).

use super::check::{add, Ctx};
use super::{Instance, Ref};
use crate::step::{DataType, Port};

/// The format an input file has by its name: only the extensions whose format is certain; any other name is unknown.
pub(super) fn file_format(name: &str) -> Option<&'static str> {
    let n = name.to_ascii_lowercase();
    [(".mzfeat", "mzfeat"), (".csv", "csv")]
        .into_iter()
        .find(|(ext, _)| n.ends_with(ext))
        .map(|(_, f)| f)
}

/// Whether a writer of `writes` fits a reader of `reads`: the same name, or a plain name against a specific one of the same family (`csv` against `csv:table`),
/// which is not known to differ. Two specific names of one family (`csv:annotations`, `csv:table`) differ.
fn format_fits(writes: &str, reads: &str) -> bool {
    let base = |f: &str| f.split_once(':').map_or(f.len(), |(b, _)| b.len());
    writes == reads
        || (!writes.contains(':') && writes == &reads[..base(reads)])
        || (!reads.contains(':') && reads == &writes[..base(writes)])
}

/// A datum of the right type in a format the input does not read: refused only when both the format and what the input reads are known.
pub(super) fn format_fit(
    c: &mut Ctx,
    i: &Instance,
    port: &Port,
    r: &Ref,
    ty: DataType,
    format: Option<&str>,
) {
    let reads: Vec<&str> = if !port.formats.is_empty() {
        port.formats.clone()
    } else if ty == port.ty {
        port.ty.default_format().into_iter().collect()
    } else {
        Vec::new()
    };
    let Some(writes) =
        format.filter(|f| !reads.is_empty() && !reads.iter().any(|r| format_fits(f, r)))
    else {
        return;
    };
    let text = match r {
        Ref::File(name) => name.clone(),
        Ref::Out { instance, port } => format!("{instance}.{port}"),
    };
    let p = [
        ("ref", text.as_str()),
        ("writes", writes),
        ("reads", &reads.join(" / ")),
    ];
    add(c, i, port.name, "err.flow.port.format", &p);
}
