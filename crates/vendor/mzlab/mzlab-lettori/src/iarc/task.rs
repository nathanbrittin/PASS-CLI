//! One sample of the sequence (`Task_<identifier>`): its name, the values the analyst typed, and the acquisitions, each with its start and end.

use super::bags::{guid, text};
use mzlab_core::xmltree::El;

/// Ticks of 100 ns, the last digit of the dates of the archive.
const SECOND: i64 = 10_000_000;

/// An acquisition of one gas: its points are in `<id>.hdf5`.
pub struct Acquisition {
    pub id: String,
    pub start: Option<i64>,
    pub end: Option<i64>,
}

#[derive(Default)]
pub struct Task {
    /// The identifier in the name of its file, which the results of the processing list repeat.
    pub id: String,
    pub name: String,
    pub notes: Option<String>,
    pub start: Option<i64>,
    pub list: String,
    pub method: Option<String>,
    /// How the run ended (`Success`).
    pub state: Option<String>,
    /// (identifier of the column, value).
    pub values: Vec<(String, String)>,
    pub runs: Vec<Acquisition>,
}

/// `2014-10-08T18:33:13.6212873` as ticks from 1970 on the clock that wrote it; what follows (an offset) is left out.
pub fn ticks(t: &str) -> Option<i64> {
    let b = t.as_bytes();
    let marks = [(4, b'-'), (7, b'-'), (10, b'T'), (13, b':'), (16, b':')];
    if b.len() < 19 || marks.iter().any(|(k, c)| b[*k] != *c) {
        return None;
    }
    let n = |a: usize, z: usize| t.get(a..z)?.parse::<u16>().ok().map(i64::from);
    let (y, m, d) = (n(0, 4)?, n(5, 7)?, n(8, 10)?);
    let clock = (n(11, 13)? * 60 + n(14, 16)?) * 60 + n(17, 19)?;
    if y == 0 || !(1..=12).contains(&m) || !(1..=31).contains(&d) || clock > 86_400 {
        return None;
    }
    // days from a civil date, on years that start in March
    let (y, m) = if m > 2 { (y, m - 3) } else { (y - 1, m + 9) };
    let days = 365 * y + y / 4 - y / 100 + y / 400 + (153 * m + 2) / 5 + d - 1 - 719_468;
    let part = b.get(19).filter(|c| **c == b'.').map_or(0, |_| {
        let digits = b[20..].iter().take_while(|c| c.is_ascii_digit());
        let padded = digits.chain(std::iter::repeat(&b'0')).take(7);
        padded.fold(0, |a, c| a * 10 + i64::from(c - b'0'))
    });
    Some((days * 86_400 + clock) * SECOND + part)
}

/// Seconds from `a` to `b`.
pub fn seconds(a: i64, b: i64) -> f64 {
    (b - a) as f64 / SECOND as f64
}

/// Whole seconds from 1970.
pub fn whole_seconds(t: i64) -> i64 {
    t.div_euclid(SECOND)
}

impl Task {
    pub fn read(id: &str, root: &El) -> Task {
        let own = |n: &str| text(root, n).map(str::to_string);
        let date = |e: &El, n: &str| text(e, n).and_then(ticks);
        let values = root.find("Values").into_iter();
        let sets = root.find("DataSets").into_iter();
        // the others are results and signals of the elemental analyser, whose points are not in the archive
        let runs = sets
            .flat_map(|s| s.findall("SerialisableDataSet"))
            .filter(|s| text(s, "TypeIdentifier") == Some("Acquire"));
        let mut runs: Vec<Acquisition> = runs
            .filter_map(|s| {
                Some(Acquisition {
                    id: text(s, "Id")?.to_string(),
                    start: date(s, "AcquireStartDate"),
                    end: date(s, "AcquireEndDate"),
                })
            })
            .collect();
        runs.sort_by_key(|r| r.start);
        Task {
            id: guid(id),
            name: own("Name").unwrap_or_default(),
            notes: own("Notes"),
            start: date(root, "AcquisitionStartDate"),
            list: guid(text(root, "ProcessingListTypeIdentifier").unwrap_or_default()),
            method: own("MethodId"),
            state: own("CompletionState"),
            values: values
                .flat_map(|v| v.findall("SerialisableTaskValue"))
                .filter_map(|v| {
                    Some((
                        guid(text(v, "ParameterIdentifier")?),
                        text(v, "Value")?.into(),
                    ))
                })
                .collect(),
            runs,
        }
    }
}

/// The names of the values of a sample, from a `Method_<number>`.
pub fn columns(method: &El) -> Vec<(String, String)> {
    let mut all = Vec::new();
    method.iter("SerialisedFlowParameter", &mut all);
    let one = |p: &&El| {
        let name = text(p, "DisplayName").or(text(p, "Name"))?;
        Some((guid(text(p, "Id")?), name.to_string()))
    };
    all.iter().filter_map(one).collect()
}

#[cfg(test)]
mod tests {
    use super::{seconds, ticks, whole_seconds};

    #[test]
    fn a_date_of_the_archive_is_ticks_and_a_wrong_one_is_none() {
        let t = |s| ticks(s).unwrap();
        assert_eq!(whole_seconds(t("1970-01-01T00:00:00")), 0);
        assert_eq!(whole_seconds(t("2000-02-29T00:00:01.9+01:00")), 951_782_401);
        let (a, b) = (
            t("2023-12-31T23:59:59.75"),
            t("2024-01-01T00:00:00.0000001"),
        );
        assert_eq!(seconds(a, b), 0.2500001);
        for bad in [
            "",
            "2023-13-01T00:00:00",
            "2023-12-31 23:59:59",
            "2023-12-31T2x:59:59",
            "2023-12-3é1T23:59:59",
        ] {
            assert_eq!(ticks(bad), None, "{bad}");
        }
    }
}
