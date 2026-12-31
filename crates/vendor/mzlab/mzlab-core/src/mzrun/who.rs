//! Which scan input of a run a role of the roles file speaks of. The name decides between the samples of one container, which share its SHA-256.

use crate::json::Value;

/// A scan input of the plan: its name (`FILE` or `FILE@ID`) and, for a sample of a container with several, the name `flow run` gave its column.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ScanName<'a> {
    pub alias: &'a str,
    pub column: Option<&'a str>,
}

/// The last part of a path.
fn base(name: &str) -> &str {
    name.rsplit(['/', '\\']).next().unwrap_or(name)
}

/// The container and the sample id of the input `FILE@ID`; `None` for a file of its own.
fn sample_of(alias: &str) -> Option<(&str, &str)> {
    let (file, id) = alias.rsplit_once('@')?;
    (!id.is_empty() && id.bytes().all(|b| b.is_ascii_digit())).then_some((base(file), id))
}

fn stem(name: &str) -> &str {
    name.rsplit_once('.').map_or(name, |s| s.0)
}

/// A sample name as every table of roles writes it: the extension is `.wiff` for the CLI and `.mzML` for the page, the `#` of a tie `_`.
fn sample_key(name: &str) -> String {
    stem(name).replace('#', "_")
}

impl<'a> ScanName<'a> {
    /// The input `alias` of the run `prov` (`prov/1`) records: the label of its entity is the column when it is not the alias itself.
    pub fn of(alias: &'a str, prov: &'a Value) -> Self {
        let entity = prov.get("entity").map_or(&[][..], Value::entries);
        let label = entity
            .iter()
            .find(|(k, _)| k.strip_prefix("file:") == Some(alias))
            .and_then(|(_, e)| e.get("label")?.str());
        ScanName {
            alias,
            column: label.filter(|l| *l != alias),
        }
    }

    /// One sample of a container.
    pub fn is_sample(&self) -> bool {
        sample_of(self.alias).is_some()
    }

    /// How well `file`, the name in a role, is the name of this input: 4 the name itself, 3 its last path part, 2 the name of the sample, 1 the container
    /// (its role is the one of every sample in it), 0 another name.
    pub fn rank(&self, file: &str) -> u8 {
        if file == self.alias {
            4
        } else if base(file) == base(self.alias) {
            3
        } else if self
            .column
            .is_some_and(|c| sample_key(c) == sample_key(file))
        {
            2
        } else if let Some((c, id)) = sample_of(self.alias) {
            // the tie `NAME (FILE #ID)` (`readers::label`) says which sample it is, also when the run held one sample of that NAME
            let tie = format!(" ({} _{id})", stem(c));
            if sample_key(file).ends_with(&tie) {
                2
            } else {
                u8::from(c == base(file))
            }
        } else {
            0
        }
    }
}
