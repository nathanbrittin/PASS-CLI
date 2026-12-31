//! The judgement of an ion ratio (qualifier area over quantifier area) against the median ratio of the standards, shared by the integration table
//! (`manint_ionratio.rs`) and the target list (`quant.targets`): the historic band of Commission Decision 2002/657/EC and the +-40 % of
//! Regulation (EU) 2021/808. Which ions belong together is the caller's to say.

use crate::json::round;

/// The header cells of the group, with the leading comma.
pub const IONRATIO_HEAD: &str = ",ion_ratio,ion_ratio_ref,ion_ratio_tol,ion_ratio_eu,ion_ratio_40";
/// How far apart (min) the apexes of a qualifier and its quantifier may be for the two to be one peak.
pub const APEX_TOL: f64 = 0.25;

/// The +-40 % relative deviation of Regulation (EU) 2021/808, Annex I, point 1.2.4.1, against the ratio of the standards. One band for every intensity; it alone does not show compliance.
pub const TOL_2021_808: f64 = 0.40;

/// Relative tolerance of a qualifier ratio by relative ion intensity (qualifier over the most intense ion): above 50 % +-20 %, above 20-50 % +-25 %,
/// above 10-20 % +-30 %, 10 % or less +-50 %.
pub fn eu_tol(relative: f64) -> f64 {
    match relative {
        r if r > 0.5 => 0.20,
        r if r > 0.2 => 0.25,
        r if r > 0.1 => 0.30,
        _ => 0.50,
    }
}

/// What a row says of its ion ratio: nothing for a quantifier, for an ion alone or for a qualifier with no quantifier peak.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Judged {
    pub ratio: Option<f64>,
    pub reference: Option<f64>,
    pub tol: Option<f64>,
    pub pass: Option<bool>,
    pub pass40: Option<bool>,
}

fn word(v: Option<bool>) -> &'static str {
    match v {
        Some(true) => "pass",
        Some(false) => "fail",
        None => "",
    }
}

impl Judged {
    /// `ratio` against the `reference` of the standards; `top` is the largest reference of the compound (at least 1, the quantifier's own).
    pub fn of(ratio: f64, reference: Option<f64>, top: f64) -> Self {
        let tol = reference.map(|m| eu_tol(m / top));
        let within = |t: f64| reference.map(|m| (ratio - m).abs() / m <= t + 1e-12);
        Judged {
            ratio: Some(ratio),
            reference,
            tol,
            pass: tol.and_then(within),
            pass40: within(TOL_2021_808),
        }
    }

    /// The five values as written: the numbers rounded, the verdicts as words, empty when there is none.
    pub fn texts(&self) -> [String; 5] {
        let n = |v: Option<f64>, d: usize| v.map_or(String::new(), |x| format!("{}", round(x, d)));
        [
            n(self.ratio, 4),
            n(self.reference, 4),
            n(self.tol, 2),
            word(self.pass).into(),
            word(self.pass40).into(),
        ]
    }

    /// The five cells with the leading commas.
    pub fn cells(&self) -> String {
        format!(",{}", self.texts().join(","))
    }
}
