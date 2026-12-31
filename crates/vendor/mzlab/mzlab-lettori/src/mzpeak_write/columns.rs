//! The columns of a metadata table that hold one controlled term, and the mapping that the index gives for them.
use mzlab_core::json::Out;
use mzlab_parquet::write::{Kind, Node, Val};

use super::param::{opt, text, Param};

pub const MINUTE: &str = "UO:0000031";

/// How many `unit` of time make a minute.
pub fn per_minute(unit: &str) -> Option<f64> {
    match unit {
        "" | MINUTE => Some(1.0),
        "UO:0000010" => Some(60.0),
        "UO:0000028" => Some(60_000.0),
        _ => None,
    }
}

enum Unit {
    /// The unit of the first value; a value with another one stays among the parameters.
    First(Option<String>),
    /// The format wants minutes.
    Minutes,
}

/// A column of numbers or texts.
pub struct Col {
    name: &'static str,
    path: &'static str,
    acc: &'static str,
    kind: Kind,
    unit: Unit,
}

fn col(path: &'static str, acc: &'static str, name: &'static str, kind: Kind) -> Col {
    let unit = match path {
        "scan_start_time" => Unit::Minutes,
        _ => Unit::First(None),
    };
    Col {
        name,
        path,
        acc,
        kind,
        unit,
    }
}

impl Col {
    /// The value of the column in a row whose terms are `p`: the term leaves `p`. A term that is there twice stays there both times.
    fn take(&mut self, p: &mut Vec<Param>) -> Val {
        let mut found = (0..p.len()).filter(|&i| p[i].acc == self.acc);
        let (Some(i), None) = (found.next(), found.next()) else {
            return Val::Null;
        };
        let q = &p[i];
        let per = match &self.unit {
            Unit::Minutes => per_minute(&q.unit),
            Unit::First(None) => Some(1.0),
            Unit::First(Some(u)) => (*u == q.unit).then_some(1.0),
        };
        let Some(per) = per else {
            return Val::Null;
        };
        let v = match self.kind {
            Kind::Text => text(&q.value),
            Kind::F64 => q.number().map_or(Val::Null, |v| Val::Float(v / per)),
            Kind::U8 => q
                .value
                .trim()
                .parse()
                .map_or(Val::Null, |v: u8| Val::Int(v.into())),
            Kind::U32 => q
                .value
                .trim()
                .parse()
                .map_or(Val::Null, |v: u32| Val::Int(v.into())),
            _ => q
                .value
                .trim()
                .parse()
                .map_or(Val::Null, |v: i32| Val::Int(v.into())),
        };
        if v != Val::Null {
            if let Unit::First(u @ None) = &mut self.unit {
                *u = Some(q.unit.clone());
            }
            p.remove(i);
        }
        v
    }
    fn unit(&self) -> &str {
        match &self.unit {
            Unit::First(u) => u.as_deref().unwrap_or_default(),
            Unit::Minutes => MINUTE,
        }
    }
}

/// The columns of a table or of one of its groups.
pub struct Cols {
    cols: Vec<Col>,
    /// The group they are in (`isolation_window.`).
    prefix: &'static str,
}

impl Cols {
    pub fn nodes(&self) -> Vec<Node> {
        let one = |c: &Col| Node::leaf(c.path, c.kind);
        self.cols.iter().map(one).collect()
    }
    pub fn take(&mut self, p: &mut Vec<Param>) -> Vec<Val> {
        self.cols.iter_mut().map(|c| c.take(p)).collect()
    }
    pub fn mapping(&self, m: &mut Mapping) {
        for c in &self.cols {
            m.add(
                c.name,
                &format!("{}{}", self.prefix, c.path),
                c.acc,
                c.unit(),
                false,
            );
        }
    }
}

/// `column_mapping` of a member.
pub struct Mapping(pub Out);

impl Default for Mapping {
    fn default() -> Self {
        let mut o = Out::default();
        o.raw("[");
        Mapping(o)
    }
}

impl Mapping {
    pub fn add(&mut self, name: &str, path: &str, acc: &str, unit: &str, marker: bool) {
        let o = &mut self.0;
        o.raw(if o.0.len() > 1 {
            ",{\"name\":"
        } else {
            "{\"name\":"
        });
        o.str(name).raw(",\"path\":").str(path);
        o.raw(",\"accession\":").str(acc).raw(",\"unit\":");
        opt(o, unit);
        o.raw(if marker {
            ",\"term_marker\":true}"
        } else {
            "}"
        });
    }
    pub fn json(mut self) -> String {
        self.0.raw("]");
        self.0 .0
    }
}

pub fn spectrum() -> Cols {
    let f = Kind::F64;
    Cols {
        prefix: "",
        cols: vec![
            col("ms_level", "MS:1000511", "ms level", Kind::U8),
            col("lowest_observed_mz", "MS:1000528", "lowest observed m/z", f),
            col(
                "highest_observed_mz",
                "MS:1000527",
                "highest observed m/z",
                f,
            ),
            col("base_peak_mz", "MS:1000504", "base peak m/z", f),
            col(
                "base_peak_intensity",
                "MS:1000505",
                "base peak intensity",
                f,
            ),
            col("total_ion_current", "MS:1000285", "total ion current", f),
        ],
    }
}

pub fn wavelength() -> Cols {
    let f = Kind::F64;
    let (low, high) = ("lowest_observed_wavelength", "highest_observed_wavelength");
    Cols {
        prefix: "",
        cols: vec![
            col(low, "MS:1000619", "lowest observed wavelength", f),
            col(high, "MS:1000618", "highest observed wavelength", f),
            col(
                "base_peak_intensity",
                "MS:1000505",
                "base peak intensity",
                f,
            ),
            col("total_ion_current", "MS:1000285", "total ion current", f),
        ],
    }
}

pub fn chromatogram() -> Cols {
    Cols {
        prefix: "",
        cols: Vec::new(),
    }
}

pub fn scan() -> Cols {
    let (f, t) = (Kind::F64, Kind::Text);
    let preset = "preset scan configuration";
    Cols {
        prefix: "",
        cols: vec![
            col("scan_start_time", "MS:1000016", "scan start time", f),
            col("preset_scan_configuration", "MS:1000616", preset, Kind::U32),
            col("filter_string", "MS:1000512", "filter string", t),
            col("ion_injection_time", "MS:1000927", "ion injection time", f),
        ],
    }
}

pub fn scan_window() -> Cols {
    let f = Kind::F64;
    let (low, high) = ("scan window lower limit", "scan window upper limit");
    Cols {
        prefix: "scan_windows.",
        cols: vec![
            col("scan_window_lower_limit", "MS:1000501", low, f),
            col("scan_window_upper_limit", "MS:1000500", high, f),
        ],
    }
}

pub fn isolation() -> Cols {
    let f = Kind::F64;
    let (t, l, u) = (
        "isolation window target m/z",
        "isolation window lower offset",
        "isolation window upper offset",
    );
    Cols {
        prefix: "isolation_window.",
        cols: vec![
            col("isolation_window_target", "MS:1000827", t, f),
            col("isolation_window_lower_offset", "MS:1000828", l, f),
            col("isolation_window_upper_offset", "MS:1000829", u, f),
        ],
    }
}

pub fn activation() -> Cols {
    let (path, name) = ("collision_energy", "collision energy");
    Cols {
        prefix: "activation.",
        cols: vec![col(path, "MS:1000045", name, Kind::F64)],
    }
}

pub fn ion() -> Cols {
    let f = Kind::F64;
    Cols {
        prefix: "",
        cols: vec![
            col("selected_ion_mz", "MS:1000744", "selected ion m/z", f),
            col("charge_state", "MS:1000041", "charge state", Kind::I32),
            col("peak_intensity", "MS:1000042", "peak intensity", f),
        ],
    }
}

/// The scalar mobility of a scan or of an ion: its value and its term. One in another unit than the usual one stays a parameter.
pub fn mobility(p: &mut Vec<Param>) -> [Val; 2] {
    let known = |p: &Param| {
        matches!(
            (p.unit.as_str(), p.acc.as_str()),
            ("MS:1002814" | "", "MS:1002815")
                | ("UO:0000028" | "", "MS:1002476")
                | ("UO:0000218" | "", "MS:1001581")
        )
    };
    let Some((i, v)) = (p.iter().position(known)).and_then(|i| Some((i, p[i].number()?))) else {
        return [Val::Null, Val::Null];
    };
    [Val::Float(v), Val::Text(p.remove(i).acc)]
}

/// The first of the terms of `p` that is one of a kind (a spectrum type, a dissociation method); it leaves `p`.
pub fn marker(p: &mut Vec<Param>, is: impl Fn(&str) -> bool) -> Option<String> {
    let i = p.iter().position(|p| is(&p.acc))?;
    Some(p.remove(i).acc)
}

pub fn dissociation(acc: &str) -> bool {
    // the children of MS:1000044 in psi-ms.obo 4.2.6
    const METHODS: [u32; 22] = [
        1000133, 1000134, 1000135, 1000136, 1000242, 1000250, 1000262, 1000282, 1000422, 1000433,
        1000435, 1000598, 1000599, 1001880, 1002000, 1002472, 1002481, 1002678, 1002679, 1003246,
        1003247, 1003294,
    ];
    one_of(acc, &METHODS)
}

/// Whether a term says what a processing step did.
pub fn transformation(acc: &str) -> bool {
    // the children of MS:1000452 in psi-ms.obo 4.2.18
    const STEPS: [u32; 47] = [
        1000033, 1000034, 1000035, 1000530, 1000543, 1000544, 1000545, 1000546, 1000592, 1000593,
        1000594, 1000741, 1000745, 1000746, 1000778, 1000779, 1000780, 1000781, 1000782, 1000783,
        1000784, 1000785, 1000801, 1000802, 1001484, 1001485, 1001486, 1001994, 1001995, 1001996,
        1001997, 1001998, 1001999, 1002839, 1003220, 1003222, 1003240, 1003241, 1003242, 1003367,
        1003368, 1003369, 1003370, 1003375, 1003576, 1003901, 1003902,
    ];
    one_of(acc, &STEPS)
}

fn one_of(acc: &str, list: &[u32]) -> bool {
    let n = acc.strip_prefix("MS:").and_then(|n| n.parse().ok());
    n.is_some_and(|n| list.contains(&n))
}
