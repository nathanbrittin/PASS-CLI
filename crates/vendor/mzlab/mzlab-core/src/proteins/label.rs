//! The labels that put several samples in one run. A reporter label (TMT, iTRAQ) is one mass on the peptide and one small ion for each sample in the
//! fragment spectrum; a SILAC label is a heavier peptide for each sample in the survey scan. The two are read in different ways (`reporter`, `silac`).

use super::mixture::Shares;
use crate::elements::{nuclide, C13_STEP};
use crate::error::{Error, Result};
use crate::pepsearch::ModRule;

/// A reporter ion.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Reporter {
    pub name: &'static str,
    pub mz: f64,
    /// Heavy carbons and nitrogens beyond the first channel: what an impurity of the reagent changes. The iTRAQ reporters are not built that way.
    heavy: Option<(i32, i32)>,
}

#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Kind {
    Reporter(Vec<Reporter>),
    /// The plain form, then the heavy ones, by name.
    Silac(Vec<String>),
}

#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Label {
    pub name: String,
    pub kind: Kind,
    /// The rules of the search it adds: a reporter label is on every lysine and every start.
    pub fixed: Vec<String>,
    pub forms: Vec<Vec<ModRule>>,
}

/// The reporters of TMT and TMTpro: the name, 13C and 15N beyond the first.
const TMT: [(&str, i32, i32); 18] = [
    ("126", 0, 0),
    ("127N", 0, 1),
    ("127C", 1, 0),
    ("128N", 1, 1),
    ("128C", 2, 0),
    ("129N", 2, 1),
    ("129C", 3, 0),
    ("130N", 3, 1),
    ("130C", 4, 0),
    ("131N", 4, 1),
    ("131C", 5, 0),
    ("132N", 5, 1),
    ("132C", 6, 0),
    ("133N", 6, 1),
    ("133C", 7, 0),
    ("134N", 7, 1),
    ("134C", 8, 0),
    ("135N", 8, 1),
];
/// The six of TMT6plex, one for each whole mass.
const SIX: [(&str, i32, i32); 6] = [
    ("126", 0, 0),
    ("127", 0, 1),
    ("128", 2, 0),
    ("129", 2, 1),
    ("130", 4, 0),
    ("131", 4, 1),
];
/// m/z of the first reporter, C8H16N+.
const FIRST: f64 = 126.127_726;
/// The reporters of iTRAQ with the impurities the maker states (% two below, one below, one above, two above): one table for all lots.
type Itraq = (&'static str, f64, [f64; 4]);
const FOUR: [Itraq; 4] = [
    ("114", 114.111_23, [0.0, 1.0, 5.9, 0.2]),
    ("115", 115.108_26, [0.0, 2.0, 5.6, 0.1]),
    ("116", 116.111_62, [0.0, 3.0, 4.5, 0.1]),
    ("117", 117.114_97, [0.1, 4.0, 3.5, 0.1]),
];
const EIGHT: [Itraq; 8] = [
    ("113", 113.107_87, [0.0, 0.0, 6.89, 0.22]),
    ("114", 114.111_23, [0.0, 0.94, 5.90, 0.16]),
    ("115", 115.108_26, [0.0, 1.88, 4.90, 0.10]),
    ("116", 116.111_62, [0.0, 2.82, 3.90, 0.07]),
    ("117", 117.114_97, [0.06, 3.77, 2.99, 0.0]),
    ("118", 118.112_01, [0.09, 4.71, 1.88, 0.0]),
    ("119", 119.115_30, [0.14, 5.66, 0.87, 0.0]),
    ("121", 121.122_00, [0.27, 7.44, 0.18, 0.0]),
];
/// The heavy residues by the names used in the laboratory.
const HEAVY: [(&str, &str); 5] = [
    ("K4", "Label:2H(4)@K"),
    ("K6", "Label:13C(6)@K"),
    ("K8", "Label:13C(6)15N(2)@K"),
    ("R6", "Label:13C(6)@R"),
    ("R10", "Label:13C(6)15N(4)@R"),
];

fn bad(name: &str, value: &str) -> Error {
    Error::new("err.request.badValue")
        .with("name", name)
        .with("value", value)
}

fn tmt(table: &[(&'static str, i32, i32)]) -> Kind {
    let n15 = nuclide("N", Some(15)).map_or(0.0, |n| n.1);
    let n14 = nuclide("N", Some(14)).map_or(0.0, |n| n.1);
    let one = |&(name, c, n): &(&'static str, i32, i32)| Reporter {
        name,
        mz: FIRST + f64::from(c) * C13_STEP + f64::from(n) * (n15 - n14),
        heavy: Some((c, n)),
    };
    Kind::Reporter(table.iter().map(one).collect())
}

fn itraq(table: &[Itraq]) -> Kind {
    let one = |r: &Itraq| Reporter {
        name: r.0,
        mz: r.1,
        heavy: None,
    };
    Kind::Reporter(table.iter().map(one).collect())
}

impl Label {
    /// `tmt6`, `tmt10`, `tmt11`, `tmtpro16`, `tmtpro18`, `itraq4`, `itraq8`, or `silac:K8+R10` with a comma before each other heavy form
    /// (`silac:K4+R6,K8+R10`).
    pub fn of(text: &str) -> Result<Label> {
        let low = text.trim().to_ascii_lowercase();
        if let Some(forms) = low.strip_prefix("silac:") {
            return Label::silac(text, &forms.to_ascii_uppercase());
        }
        let (kind, tag) = match low.as_str() {
            "tmt6" => (tmt(&SIX), "TMT6plex"),
            "tmt10" => (tmt(&TMT[..10]), "TMT6plex"),
            "tmt11" => (tmt(&TMT[..11]), "TMT6plex"),
            "tmtpro16" => (tmt(&TMT[..16]), "TMTpro"),
            "tmtpro18" => (tmt(&TMT), "TMTpro"),
            "itraq4" => (itraq(&FOUR), "iTRAQ4plex"),
            "itraq8" => (itraq(&EIGHT), "iTRAQ8plex"),
            _ => return Err(bad("label", text)),
        };
        Ok(Label {
            name: low,
            kind,
            fixed: vec![format!("{tag}@K,N-term")],
            forms: vec![],
        })
    }

    fn silac(text: &str, forms: &str) -> Result<Label> {
        let mut names = vec!["light".to_string()];
        let mut all = vec![];
        for form in forms.split(',').map(str::trim) {
            let mut rules = vec![];
            for one in form.split('+').map(str::trim) {
                let known = HEAVY.iter().find(|(n, _)| *n == one);
                let (_, rule) = known.ok_or_else(|| bad("label", text))?;
                rules.push(ModRule::parse(rule)?);
            }
            // each residue has one mass in a form, and no two forms are the same
            let twice = |r: &ModRule| rules.iter().filter(|o| o.targets == r.targets).count() > 1;
            if rules.iter().any(twice) || all.contains(&rules) {
                return Err(bad("label", text));
            }
            names.push(form.to_string());
            all.push(rules);
        }
        if all.len() > 4 {
            return Err(bad("label", text));
        }
        Ok(Label {
            name: format!("silac:{}", names[1..].join(",")),
            kind: Kind::Silac(names),
            fixed: vec![],
            forms: all,
        })
    }

    pub fn channels(&self) -> Vec<&str> {
        match &self.kind {
            Kind::Reporter(r) => r.iter().map(|r| r.name).collect(),
            Kind::Silac(names) => names.iter().map(String::as_str).collect(),
        }
    }

    pub fn is_tmt(&self) -> bool {
        self.name.starts_with("tmt")
    }

    /// Whether the same set has two reporters 6 mDa apart, which only a high resolving power separates.
    pub fn close(&self) -> bool {
        matches!(&self.kind, Kind::Reporter(r) if r.windows(2).any(|w| w[1].mz - w[0].mz < 0.5))
    }

    /// The impurities of the reagents: `table` as `impurities` reads it, else the ones of iTRAQ; none for a TMT lot nobody described.
    pub fn shares(&self, table: Option<&str>) -> Result<Option<Shares>> {
        let Kind::Reporter(reporters) = &self.kind else {
            return match table {
                Some(_) => Err(Error::new("err.proteins.impurities").with("row", 1)),
                None => Ok(None),
            };
        };
        if let Some(text) = table {
            return impurities(text, reporters).map(Some);
        }
        let known: &[Itraq] = match self.name.as_str() {
            "itraq4" => &FOUR,
            "itraq8" => &EIGHT,
            _ => return Ok(None),
        };
        let mut out = Lot::new(reporters);
        for (k, row) in known.iter().enumerate() {
            for (step, percent) in [-2, -1, 1, 2].into_iter().zip(row.2) {
                out.put(k, Step::Mass(step), percent);
            }
        }
        Ok(Some(out.shares()))
    }
}

/// Where an impurity of a reagent is measured.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Step {
    /// The channel of this number.
    To(usize),
    /// So many whole masses away.
    Mass(i32),
    /// So many 13C and 15N more.
    Heavy(i32, i32),
}

struct Lot<'a> {
    reporters: &'a [Reporter],
    /// `[row * n + k]`: % of reagent `k` measured in `row`.
    percent: Vec<f64>,
    /// % of each reagent that is not in its own channel.
    gone: Vec<f64>,
}

impl<'a> Lot<'a> {
    fn new(reporters: &'a [Reporter]) -> Lot<'a> {
        let n = reporters.len();
        Lot {
            reporters,
            percent: vec![0.0; n * n],
            gone: vec![0.0; n],
        }
    }

    fn put(&mut self, k: usize, step: Step, percent: f64) {
        let own = &self.reporters[k];
        let to = self.reporters.iter().position(|r| match step {
            Step::To(_) => false,
            Step::Mass(d) => (r.mz - own.mz - f64::from(d)).abs() < 0.1,
            Step::Heavy(c, n) => (r.heavy.zip(own.heavy))
                .is_some_and(|(to, from)| (to.0 - from.0, to.1 - from.1) == (c, n)),
        });
        let to = match step {
            Step::To(k) => Some(k),
            _ => to,
        };
        if to == Some(k) {
            return;
        }
        self.gone[k] += percent;
        if let Some(to) = to {
            self.percent[to * self.reporters.len() + k] += percent;
        }
    }

    fn shares(self) -> Shares {
        let n = self.reporters.len();
        let mut shares: Vec<f64> = self.percent.iter().map(|p| p / 100.0).collect();
        for (k, gone) in self.gone.iter().enumerate() {
            shares[k * n + k] = 1.0 - gone / 100.0;
        }
        Shares { n, shares }
    }
}

/// `-2`, `+1`, or as the certificates of TMTpro write them: `-2x13C`, `+15N+13C`.
fn step(head: &str, whole: bool) -> Option<Step> {
    let text: String = head.chars().filter(|c| !c.is_whitespace()).collect();
    if let Ok(n) = text.parse::<i32>() {
        return Some(if whole {
            Step::Mass(n)
        } else {
            Step::Heavy(n, 0)
        });
    }
    let (mut c, mut n, mut rest) = (0, 0, text.as_str());
    while !rest.is_empty() {
        let sign = match rest.as_bytes()[0] {
            b'+' => 1,
            b'-' => -1,
            _ => return None,
        };
        rest = &rest[1..];
        let end = rest.find(['+', '-']).unwrap_or(rest.len());
        let one = rest[..end].to_ascii_lowercase();
        let (times, what) = one.split_once('x').unwrap_or(("1", &one));
        let times: i32 = times.parse().ok()?;
        match what {
            "13c" => c += sign * times,
            "15n" => n += sign * times,
            _ => return None,
        }
        rest = &rest[end..];
    }
    ((c, n) != (0, 0)).then_some(Step::Heavy(c, n))
}

/// The certificate of a lot as a table: a row for each channel, a column for each place its impurities are measured at, by the name of the channel or by
/// what is more or less than in the reagent (`-1`, `+13C`). The numbers are %; what is left is in the channel itself.
fn impurities(text: &str, reporters: &[Reporter]) -> Result<Shares> {
    let wrong = |row: usize| Error::new("err.proteins.impurities").with("row", row);
    let rows = super::design::rows(text);
    let mut rows = rows.iter();
    let (_, head) = rows.next().ok_or_else(|| wrong(1))?;
    let whole = reporters.windows(2).all(|w| w[1].mz - w[0].mz > 0.5);
    let channel = |name: &str| {
        let name = name.trim();
        let name = name.strip_prefix("TMTpro-").unwrap_or(name);
        let name = name
            .strip_prefix("TMT")
            .unwrap_or(name)
            .trim_start_matches('-');
        // the last one of TMT10 has no letter in its certificates
        (reporters.iter()).position(|r| r.name == name || (name == "131" && r.name == "131N"))
    };
    let steps: Option<Vec<Step>> = (head.iter().skip(1))
        .map(|h| channel(h).map(Step::To).or_else(|| step(h, whole)))
        .collect();
    let steps = steps.filter(|s| !s.is_empty()).ok_or_else(|| wrong(1))?;
    let mut out = Lot::new(reporters);
    let mut seen = vec![false; reporters.len()];
    for (line, row) in rows {
        let wrong = || wrong(*line);
        let k = row.first().and_then(|n| channel(n)).ok_or_else(wrong)?;
        if std::mem::replace(&mut seen[k], true) || row.len() > steps.len() + 1 {
            return Err(wrong());
        }
        for (step, cell) in steps.iter().zip(&row[1..]) {
            // `6.9% (126)`: the number first
            let end = cell.find(|c: char| !(c.is_ascii_digit() || c == '.'));
            let number = &cell[..end.unwrap_or(cell.len())];
            let percent = match (number, cell.as_str()) {
                (_, "" | "-" | "N/A") => 0.0,
                _ => number.parse::<f64>().map_err(|_| wrong())?,
            };
            out.put(k, *step, percent);
        }
        // a reagent that is mostly something else is a table read the wrong way
        if out.gone[k] >= 50.0 {
            return Err(wrong());
        }
    }
    match seen.iter().all(|s| *s) {
        true => Ok(out.shares()),
        false => Err(wrong(1)),
    }
}
