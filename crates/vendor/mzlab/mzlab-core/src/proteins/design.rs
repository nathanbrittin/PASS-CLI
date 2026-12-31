//! Which sample is in which channel of which run. The runs of one labelled mixture are a plex: its channels are compared with each other in every spectrum,
//! never with those of another plex, except through a bridge, the same material in both.

use crate::csv_out::csv_cells;
use crate::csv_safe::{records, sheet, strip_guard};
use crate::error::{Error, Result};

/// The rows of a table, each with its line: cells without quotes and without spaces around them.
pub(super) fn rows(text: &str) -> Vec<(usize, Vec<String>)> {
    let text = sheet(text);
    let used = |r: &str| !r.trim().is_empty() && !r.trim_start().starts_with('#');
    let clean = |c: String| strip_guard(c.trim()).to_string();
    records(&text)
        .filter(|(_, r)| used(r))
        .map(|(n, r)| (n, csv_cells(r).into_iter().map(clean).collect()))
        .collect()
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Role {
    Sample,
    /// The same material in every plex.
    Bridge,
    /// Nothing was put in this channel: what it shows comes from the others.
    Blank,
}

impl Role {
    pub fn name(self) -> &'static str {
        match self {
            Role::Sample => "sample",
            Role::Bridge => "bridge",
            Role::Blank => "blank",
        }
    }
}

/// One channel of one plex.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Sample {
    pub name: String,
    pub plex: usize,
    pub channel: usize,
    pub role: Role,
}

#[derive(Debug, Clone, PartialEq, Default)]
pub(crate) struct Design {
    pub plexes: Vec<String>,
    /// The plex of each run.
    pub of: Vec<usize>,
    pub samples: Vec<Sample>,
}

fn wrong(row: usize) -> Error {
    Error::new("err.proteins.design").with("row", row)
}

/// A row of the table.
struct Row {
    line: usize,
    /// Empty = every run.
    file: String,
    plex: String,
    channel: usize,
    name: String,
    role: Role,
}

/// A table with the columns `channel` and `sample`, and if wanted `file` (a run; without it all the runs are one mixture), `plex` (the runs that share it
/// are one mixture, such as fractions) and `role` (`sample`, `bridge`, `blank`). A channel without a row is not used.
fn table(text: &str, channels: &[&str]) -> Result<Vec<Row>> {
    let all = rows(text);
    let (first, head) = all.first().ok_or_else(|| wrong(1))?;
    let column = |name: &str| head.iter().position(|h| h.eq_ignore_ascii_case(name));
    let (Some(channel), Some(sample)) = (column("channel"), column("sample")) else {
        return Err(wrong(*first));
    };
    let (file, plex, role) = (column("file"), column("plex"), column("role"));
    let mut out = vec![];
    for (line, cells) in &all[1..] {
        let cell = |k: Option<usize>| k.and_then(|k| cells.get(k)).map_or("", String::as_str);
        let wanted = cell(Some(channel));
        let same = |c: &&str| {
            c.eq_ignore_ascii_case(wanted)
                || (*c == "131N" && wanted == "131" && channels.len() == 10)
        };
        let role = match cell(role).to_ascii_lowercase().as_str() {
            "" | "sample" => Role::Sample,
            "bridge" => Role::Bridge,
            "blank" => Role::Blank,
            _ => return Err(wrong(*line)),
        };
        let name = match (cell(Some(sample)), role) {
            ("", Role::Sample) => return Err(wrong(*line)),
            ("", _) => role.name(),
            (name, _) => name,
        };
        out.push(Row {
            line: *line,
            file: cell(file).to_string(),
            plex: cell(plex).to_string(),
            channel: channels.iter().position(same).ok_or_else(|| wrong(*line))?,
            name: name.to_string(),
            role,
        });
    }
    match out.is_empty() {
        true => Err(wrong(*first)),
        false => Ok(out),
    }
}

/// Whether the table can be read; which runs it names is known at the end.
pub(super) fn check(text: &str, channels: &[&str]) -> Result<()> {
    table(text, channels).map(|_| ())
}

fn stem(name: &str) -> &str {
    let name = name.rsplit(['/', '\\']).next().unwrap_or(name);
    name.rsplit_once('.').map_or(name, |p| p.0)
}

impl Design {
    /// A run whose channels nobody named is a mixture of its own, and each channel is a sample.
    pub fn new(text: Option<&str>, channels: &[&str], runs: &[&str]) -> Result<Design> {
        let mut out = Design::default();
        let Some(text) = text else {
            for (plex, run) in runs.iter().enumerate() {
                out.plexes.push((*run).to_string());
                out.of.push(plex);
                out.samples
                    .extend(channels.iter().enumerate().map(|(channel, name)| Sample {
                        name: match runs.len() {
                            1 => (*name).to_string(),
                            _ => format!("{} {name}", stem(run)),
                        },
                        plex,
                        channel,
                        role: Role::Sample,
                    }));
            }
            return Ok(out);
        };
        let rows = table(text, channels)?;
        let is = |r: &Row, run: &str| {
            r.file == run || (!r.file.is_empty() && stem(&r.file) == stem(run))
        };
        if let Some(r) =
            (rows.iter()).find(|r| !r.file.is_empty() && !runs.iter().any(|n| is(r, n)))
        {
            return Err(Error::new("err.proteins.designFile")
                .with("name", &r.file)
                .with("row", r.line));
        }
        for run in runs {
            let mine: Vec<&Row> = rows
                .iter()
                .filter(|r| r.file.is_empty() || is(r, run))
                .collect();
            let Some(first) = mine.first() else {
                return Err(Error::new("err.proteins.designRun").with("name", *run));
            };
            // without a name for the mixture: the run, or all of them when the table names no file
            let plex = match (first.plex.as_str(), first.file.as_str()) {
                ("", "") => "1",
                ("", _) => run,
                (p, _) => p,
            };
            if let Some(odd) = mine.iter().find(|r| r.plex != first.plex) {
                return Err(wrong(odd.line));
            }
            let samples: Vec<Sample> = mine
                .iter()
                .map(|r| Sample {
                    name: r.name.clone(),
                    plex: out.plexes.len(),
                    channel: r.channel,
                    role: r.role,
                })
                .collect();
            if let Some(k) = (0..samples.len()).find(|k| {
                samples[..*k]
                    .iter()
                    .any(|s| s.channel == samples[*k].channel)
            }) {
                return Err(wrong(mine[k].line));
            }
            if let Some(known) = out.plexes.iter().position(|p| p == plex) {
                // another run of a mixture: the same samples in the same channels
                let before = out.samples.iter().filter(|s| s.plex == known);
                let same = |a: &Sample, b: &Sample| {
                    (&a.name, a.channel, a.role) == (&b.name, b.channel, b.role)
                };
                if before.clone().count() != samples.len()
                    || samples.iter().any(|s| !before.clone().any(|b| same(s, b)))
                {
                    return Err(wrong(first.line));
                }
                out.of.push(known);
                continue;
            }
            out.of.push(out.plexes.len());
            out.plexes.push(plex.to_string());
            out.samples.extend(samples);
        }
        Ok(out)
    }
}
