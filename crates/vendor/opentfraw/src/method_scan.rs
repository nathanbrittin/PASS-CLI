//! The one full scan of a run whose file declares no scan events (GC TSQ 9000): polarity, ionization and mass range come from the instrument
//! method text (`Scan #1`, `Ion polarity:`, `Start mass:`, `End mass:`, `Ionization mode:`), as msconvert's filter shows them.

use crate::types::Polarity;

/// The scan of a method that names a single scan, with the three values the filter needs.
#[derive(Debug, Clone, PartialEq)]
pub struct MethodScan {
    pub polarity: Polarity,
    /// `EI` and the like, as the method writes it; `None` when the method has no ionization line.
    pub ionization: Option<String>,
    pub start_mass: f64,
    pub end_mass: f64,
}

impl MethodScan {
    /// The scan of `text`, or `None` when the method has no scan block, more than one (the values would not say which scan is which), or
    /// a block without a polarity and a positive, increasing mass range.
    pub fn parse(text: &str) -> Option<Self> {
        let mut blocks = text.lines().filter(|l| l.trim_start().starts_with("Scan #"));
        blocks.next()?;
        if blocks.next().is_some() {
            return None;
        }
        let value = |label: &str| text.lines().find_map(|l| l.trim().strip_prefix(label)).map(str::trim);
        let number = |label: &str| {
            let v = value(label)?;
            v.split_whitespace()
                .next()?
                .parse::<f64>()
                .ok()
                .filter(|x| x.is_finite() && *x > 0.0)
        };
        let polarity = match value("Ion polarity:")?.to_ascii_lowercase().as_str() {
            "positive" => Polarity::Positive,
            "negative" => Polarity::Negative,
            _ => return None,
        };
        let (start_mass, end_mass) = (number("Start mass:")?, number("End mass:")?);
        (start_mass < end_mass).then(|| Self {
            polarity,
            ionization: value("Ionization mode:")
                .map(|v| v.split_whitespace().collect::<Vec<_>>().join(" "))
                .filter(|v| !v.is_empty()),
            start_mass,
            end_mass,
        })
    }

    /// `+ c EI Full ms [50.000-500.000]`: the filter of msconvert for a centroid full scan. Without an ionization line the field is left out.
    pub fn filter(&self) -> String {
        self.text(3)
    }

    fn text(&self, decimals: usize) -> String {
        let ion = self.ionization.as_deref().map(|i| format!("{i} ")).unwrap_or_default();
        format!(
            "{} c {ion}Full ms [{:.decimals$}-{:.decimals$}]",
            self.polarity.symbol(),
            self.start_mass,
            self.end_mass
        )
    }
}

impl MethodScan {
    /// `{0,0} + c EI Full ms [50.00-500.00]`: the filter msconvert shows for a single quadrupole (ISQ): segment and event first, two decimals.
    pub fn single_quad_filter(&self, segment: u16, event: u16) -> String {
        format!("{{{segment},{event}}} {}", self.text(2))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const METHOD: &str = "Ionization mode:                        EI\n\n  Scan #1\n\n    Ion polarity:                       Positive\n    Start mass:                         50 amu\n    End mass:                           500 amu\n    Scan time:                          0.2 sec\n";

    #[test]
    fn a_single_scan_block_gives_the_filter_of_a_centroid_full_scan() {
        let s = MethodScan::parse(METHOD).expect("one scan");
        assert_eq!(s.polarity, Polarity::Positive);
        assert_eq!(s.filter(), "+ c EI Full ms [50.000-500.000]");
        assert_eq!(s.single_quad_filter(0, 1), "{0,1} + c EI Full ms [50.00-500.00]");
    }

    #[test]
    fn negative_polarity_and_a_missing_ionization_line() {
        let t = "  Scan #1\n    Ion polarity: Negative\n    Start mass: 100.5 amu\n    End mass: 300 amu\n";
        assert_eq!(
            MethodScan::parse(t).expect("scan").filter(),
            "- c Full ms [100.500-300.000]"
        );
    }

    #[test]
    fn several_scans_a_bad_range_or_a_missing_polarity_give_nothing() {
        assert_eq!(MethodScan::parse(&format!("{METHOD}\n  Scan #2\n")), None);
        assert_eq!(MethodScan::parse(&METHOD.replace("500 amu", "40 amu")), None);
        assert_eq!(MethodScan::parse(&METHOD.replace("Ion polarity:", "Ion pol:")), None);
        assert_eq!(MethodScan::parse("Start mass: 50 amu"), None);
    }
}
