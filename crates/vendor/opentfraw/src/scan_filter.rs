/// Scan filter string builder - reproduces Thermo's canonical scan filter
/// syntax for interoperability with downstream tools.
///
/// A Thermo scan filter is a single-line textual summary of a scan's
/// acquisition parameters. It is consumed by virtually every proteomics
/// tool (Proteome Discoverer, MSFragger, MaxQuant, DIA-NN, Skyline,
/// pyteomics, ...) and is the natural key for correlating peptide
/// identifications back to source scans.
///
/// ## Grammar
///
/// ```text
/// <analyzer> <polarity> <scan_mode> <ionization> [<dependent>] <scan_type>
///   ms<n>  [<precursor>@<method><energy> ...]  [<range>]
/// ```
///
/// ## Examples (verified against Thermo output)
///
/// - `FTMS + p NSI Full ms [350.0000-1500.0000]`
/// - `FTMS + c NSI d Full ms2 645.8311@hcd28.00 [150.0000-2000.0000]`
/// - `ITMS + c NSI d Full ms2 520.2400@cid35.00 [135.0000-1060.0000]`
/// - `FTMS + c NSI d Full ms2 649.1234@etd35.00@hcd28.00 [150.0000-2000.0000]` (EThcD)
/// - `ITMS + c NSI d Full ms3 810.50@cid35.00 265.27@cid35.00 [100.0000-1000.0000]` (MS3)
/// - `FTMS + p ESI d Full ms3 942.5482@ptr5.00 997.9305@hcd80.00 [120.0000-140.0000]` (proton transfer step)
use std::fmt::Write as _;

use crate::scan_event::ScanEvent;
use crate::scan_index::ScanIndexEntry;
use crate::types::{Activation, Analyzer, MsPower, ScanType};

/// Resolve the activation filter-string token for a given activation code and
/// analyzer. `ScanEvent::activation` already tells CID from beam-type HCD on FTMS scans, so
/// the token is the activation's own.
pub fn activation_str(_analyzer: Option<Analyzer>, act: Activation) -> &'static str {
    act.as_str()
}

/// Build the canonical Thermo scan filter string for a single scan event.
///
/// - `event` - the scan event record (provides analyzer, polarity, activation, etc.)
/// - `index_entry` - provides the authoritative m/z scan window
/// - `precursor_mz` - final-stage precursor m/z from scan_params `Monoisotopic M/Z:`
/// - `activation_energy` - primary activation energy (eV or NCE %) from scan_params
/// - `supplemental_energy` - supplemental HCD energy for EThcD scans; `None` for all other types
///
/// For MS2+ scans the function first attempts to build the full precursor chain
/// from `event.reactions` (populated for both pre-v66 and v66 files). If reactions
/// are empty, it falls back to the single `precursor_mz` / `activation_energy` pair.
pub fn build_filter(
    event: &ScanEvent,
    index_entry: &ScanIndexEntry,
    precursor_mz: Option<f64>,
    activation_energy: Option<f64>,
    supplemental_energy: Option<f64>,
) -> String {
    build_filter_with(
        event,
        index_entry,
        precursor_mz,
        activation_energy,
        supplemental_energy,
        4,
    )
}

/// Where the analyzer sits in the event preamble (the preamble of the first LCQ files ends before it).
const ANALYZER_BYTE: usize = 40;
/// The analyzer byte of an event that names none.
const NO_ANALYZER: u8 = 6;

/// An m/z with a fixed number of decimals as Xcalibur writes it: a value exactly half way goes up, where Rust picks the even digit. So does an msconvert
/// of the years of .NET Framework; one built on .NET (3.0.26056) picks the even digit too.
struct Mz(f64, usize);

impl std::fmt::Display for Mz {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let Mz(mz, decimals) = *self;
        let scale = 10f64.powi(decimals as i32);
        let scaled = mz * scale;
        // half way only when the product is exact: 1.005 is stored just below its half and stays there
        let half = mz > 0.0 && scaled.fract() == 0.5 && mz.mul_add(scale, -scaled) == 0.0;
        let mz = if half { f64::from_bits(mz.to_bits() + 1) } else { mz };
        write!(f, "{mz:.decimals$}")
    }
}

/// [`build_filter`] with the decimals of the m/z values (precursors and scan range): the LTQ family writes 2, the others 4.
pub fn build_filter_with(
    event: &ScanEvent,
    index_entry: &ScanIndexEntry,
    precursor_mz: Option<f64>,
    activation_energy: Option<f64>,
    supplemental_energy: Option<f64>,
    mz_decimals: usize,
) -> String {
    let mut out = String::with_capacity(96);
    let p = &event.preamble;
    let analyzer = p.analyzer();

    // Analyzer (FTMS, ITMS, TQMS, ...)
    if let Some(a) = analyzer {
        out.push_str(a.as_str());
        out.push(' ');
    } else if p.bytes.get(ANALYZER_BYTE).is_some_and(|&b| b != NO_ANALYZER) {
        out.push_str("MS ");
    }
    // else: the event of the first LCQ files has no analyzer byte, that of a GC trap or quadrupole says there is none, and Xcalibur writes none

    // The segment and the number of the event, when it carries them (an ISQ, the first Exactive)
    if let Some((segment, number)) = p.method_place() {
        let _ = write!(out, "{{{segment},{number}}} ");
    }

    // Polarity
    if let Some(pol) = p.polarity() {
        out.push(pol.symbol());
    } else {
        out.push('+');
    }
    out.push(' ');

    // Scan mode (c/p)
    if let Some(m) = p.scan_mode() {
        out.push(m.symbol());
        out.push(' ');
    }

    // Ionization
    if let Some(ion) = p.ionization() {
        out.push_str(ion.as_str());
        out.push(' ');
    }

    // The voltages of the scan, as the event lists them: source fragmentation first, then the FAIMS compensation voltage.
    let mut voltages = event.voltages.iter();
    if p.source_fragmentation() {
        if let Some(v) = voltages.next() {
            let _ = write!(out, "sid={v:.2} ");
        }
    }
    if p.compensation_voltage() {
        if let Some(v) = voltages.next() {
            let _ = write!(out, "cv={v:.2} ");
        }
    }
    if let Some(rate) = p.scan_rate_letter() {
        out.push(rate);
        out.push(' ');
    }

    // Dependent-scan flag
    if p.is_dependent() {
        out.push_str("d ");
    }
    // Wideband activation, an MSn flag
    if p.is_wideband() && !matches!(p.ms_power(), Some(MsPower::Ms1) | Some(MsPower::Undefined) | None) {
        out.push_str("w ");
    }
    if p.supplemental_activation() {
        out.push_str("sa ");
    }

    // Scan type
    match p.scan_type() {
        Some(ScanType::Full) => out.push_str("Full"),
        Some(ScanType::Zoom) => out.push('Z'),
        Some(ScanType::Sim) => out.push_str("SIM"),
        Some(ScanType::Srm) => out.push_str("SRM"),
        Some(ScanType::Crm) => out.push_str("CRM"),
        Some(ScanType::Q1) => out.push_str("Q1MS"),
        Some(ScanType::Q3) => out.push_str("Q3MS"),
        _ => out.push_str("Full"),
    }
    out.push(' ');

    // ms<n> level
    let n = match p.ms_power() {
        Some(MsPower::Ms1) | Some(MsPower::Undefined) | None => 1,
        Some(MsPower::Ms2) => 2,
        Some(MsPower::Ms3) => 3,
        Some(MsPower::Ms4) => 4,
        Some(MsPower::Ms5) => 5,
        Some(MsPower::Ms6) => 6,
        Some(MsPower::Ms7) => 7,
        Some(MsPower::Ms8) => 8,
    };
    let steps = if n >= 2 {
        crate::reaction::chain(event, &crate::reaction::FinalReaction::default())
    } else {
        Vec::new()
    };
    // several precursors isolated together (MSX)
    if steps.iter().any(|s| s.multiple) {
        out.push_str("msx ");
    }
    if let Some(kind) = p.parent_scan() {
        out.push_str(kind.filter_word());
        if let Some(r) = event.reactions.first() {
            let _ = write!(out, " {}", Mz(r.precursor_mz, mz_decimals));
        }
    } else if n == 1 {
        // a scan of one quadrupole is named by it: `Q1MS [100.000-400.000]`
        if matches!(p.scan_type(), Some(ScanType::Q1 | ScanType::Q3)) {
            out.pop();
        } else {
            out.push_str("ms");
        }
    } else {
        let _ = write!(out, "ms{n}");
    }

    // Precursor chain (only for MSn scans)
    if n >= 2 {
        let act = event.activation();
        let reactions = &event.reactions;

        // Detect EThcD from tribrid instruments (Eclipse, Fusion Lumos).
        // These encode EThcD as CID/HCD activation (byte 24 = 4 or 1) with
        // n_reactions = 2 in the body, where only the first reaction has a
        // valid non-zero precursor m/z.  The preamble activation byte is
        // never EThcD (12) for these instruments.
        let n_valid_precursors = reactions.iter().filter(|r| r.precursor_mz > 0.0).count();
        let is_tribrid_ethcd = n == 2
            && reactions.len() >= 2
            && n_valid_precursors == 1
            && matches!(analyzer, Some(Analyzer::FTMS))
            && matches!(
                event.preamble_activation(),
                Some(Activation::CID) | Some(Activation::HCD)
            );

        if is_tribrid_ethcd {
            // Eclipse / Fusion Lumos EThcD: one valid precursor, two-clause filter.
            // activation_energy from scan_params "HCD Energy:" = supplemental HCD NCE%.
            if let Some(rx) = reactions.iter().find(|r| r.precursor_mz > 0.0) {
                out.push(' ');
                let _ = write!(out, "{}", Mz(rx.precursor_mz, mz_decimals));
                out.push('@');
                out.push_str("etd");
                out.push('@');
                out.push_str("hcd");
                if let Some(e) = activation_energy {
                    let _ = write!(out, "{e:.2}");
                }
            }
        } else if !reactions.is_empty() {
            // Full precursor chain from parsed reactions.
            // For MS3: reactions[0] = parent MS2 precursor, reactions[1] = MS3 precursor.
            // Each intermediate reaction uses its stored energy; the final reaction uses
            // activation_energy from scan_params when available (more accurate label).
            let last = reactions.len() - 1;
            // each clause carries the activation of its own step (MS3 CID then HCD: `@cid35.00 ... @hcd30.00`)
            let several = steps.len() >= 2;
            let mut step = steps.iter();
            for (i, rx) in reactions.iter().enumerate() {
                let mz = rx.precursor_mz;
                if mz <= 0.0 {
                    continue;
                }
                out.push(' ');
                let _ = write!(out, "{}", Mz(mz, mz_decimals));
                if event.is_supplemental(i) {
                    // the collision added to the step before it: a clause of its own, with its own energy
                    let name = rx.activation().map_or("", |a| activation_str(analyzer, a));
                    let _ = write!(out, "@{name}{:.2}", rx.energy);
                    continue;
                }
                // a step whose activation is not known gets no `@<activation>` clause (the chain does not lend it the final step's)
                let own = step.next().and_then(|s| s.activation);
                if let Some(a) = own {
                    out.push('@');
                    let is_last = i == last;
                    let is_ethcd = a == Activation::EThcD;

                    // EThcD: final precursor gets two clauses (@etd<e>@hcd<se>).
                    if is_last && is_ethcd {
                        out.push_str("etd");
                        if let Some(e) = activation_energy {
                            let _ = write!(out, "{e:.2}");
                        }
                        out.push('@');
                        out.push_str("hcd");
                        if let Some(se) = supplemental_energy {
                            let _ = write!(out, "{se:.2}");
                        }
                    } else {
                        let astr = activation_str(analyzer, a);
                        out.push_str(astr);
                        let energy = if is_last && !several {
                            activation_energy.or({
                                if rx.energy > 0.0 {
                                    Some(rx.energy)
                                } else {
                                    None
                                }
                            })
                        } else {
                            if rx.energy > 0.0 {
                                Some(rx.energy)
                            } else {
                                activation_energy
                            }
                        };
                        if let Some(e) = energy {
                            let _ = write!(out, "{e:.2}");
                        }
                    }
                }
            }
        } else if let Some(mz) = precursor_mz {
            // Fallback: single precursor from scan_params.
            out.push(' ');
            let _ = write!(out, "{}", Mz(mz, mz_decimals));
            if let Some(a) = act {
                out.push('@');
                if a == Activation::EThcD {
                    out.push_str("etd");
                    if let Some(e) = activation_energy {
                        let _ = write!(out, "{e:.2}");
                    }
                    out.push('@');
                    out.push_str("hcd");
                    if let Some(se) = supplemental_energy {
                        let _ = write!(out, "{se:.2}");
                    }
                } else {
                    out.push_str(activation_str(analyzer, a));
                    if let Some(e) = activation_energy {
                        let _ = write!(out, "{e:.2}");
                    }
                }
            }
        }
    }

    // A SIM event names each of its windows
    if event.fraction_collectors.len() > 1 && matches!(p.scan_type(), Some(ScanType::Sim)) {
        out.push_str(" [");
        for (i, fc) in event.fraction_collectors.iter().enumerate() {
            if i > 0 {
                out.push_str(", ");
            }
            let _ = write!(out, "{}-{}", Mz(fc.low_mz, mz_decimals), Mz(fc.high_mz, mz_decimals));
        }
        out.push(']');
        return out;
    }

    // Scan range [low-high]: the one the method asked for. The index has the one the analyzer recorded, some m/z wider on a Q Exactive UHMR
    let asked = event.fraction_collectors.first();
    let asked = asked.map(|fc| (fc.low_mz, fc.high_mz));
    let ranges = [asked, Some((index_entry.low_mz, index_entry.high_mz))];
    let sound = |&(low, high): &(f64, f64)| low > 0.0 && high > low && high.is_finite();
    if let Some((low, high)) = ranges.into_iter().flatten().find(sound) {
        let _ = write!(out, " [{}-{}]", Mz(low, mz_decimals), Mz(high, mz_decimals));
    }

    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scan_event::{FractionCollector, Reaction, ScanEvent, ScanEventPreamble};
    use crate::scan_index::ScanIndexEntry;

    fn make_preamble(polarity: u8, scan_mode: u8, ms_power: u8, scan_type: u8) -> ScanEventPreamble {
        let mut bytes = vec![0u8; 136];
        bytes[4] = polarity;
        bytes[5] = scan_mode;
        bytes[6] = ms_power;
        bytes[7] = scan_type;
        bytes[11] = 5; // NSI
        bytes[28..32].fill(0xFF); // no segment and event
        bytes[40] = 4; // FTMS
                       // source fragmentation, turbo scan and compensation voltage off, as a real event without them has
        (bytes[8], bytes[9], bytes[122]) = (1, 1, 1);
        ScanEventPreamble { bytes }
    }

    /// `sid=`, `cv=`, the scan-rate letter and `w` stand where the instrument's own filter has them: after the ionization, around `d`.
    #[test]
    fn the_voltages_the_scan_rate_and_wideband_are_named() {
        let event = |edit: &dyn Fn(&mut Vec<u8>), power: u8, voltages: &[f64]| {
            let mut preamble = make_preamble(1, 0, power, 0);
            preamble.bytes[10] = u8::from(power >= 2);
            edit(&mut preamble.bytes);
            let reactions = if power >= 2 {
                vec![Reaction {
                    precursor_mz: 512.25,
                    unknown_double: 0.0,
                    energy: 30.0,
                    unknown_long1: 11,
                    unknown_long2: 0,
                }]
            } else {
                Vec::new()
            };
            let e = ScanEvent {
                preamble,
                reactions,
                fraction_collectors: Vec::new(),
                coefficients: Vec::new(),
                voltages: voltages.to_vec(),
            };
            build_filter(&e, &make_index(150.0, 900.0), None, None, None)
        };
        let head = |f: String| f.split(" Full").next().unwrap().to_string();
        assert_eq!(head(event(&|b| b[8] = 0, 1, &[10.0])), "FTMS + c NSI sid=10.00");
        assert_eq!(head(event(&|b| b[122] = 0, 1, &[-45.0])), "FTMS + c NSI cv=-45.00");
        let both = event(&|b| (b[8], b[122]) = (0, 0), 2, &[15.0, -60.0]);
        assert_eq!(head(both), "FTMS + c NSI sid=15.00 cv=-60.00 d");
        assert_eq!(
            head(event(&|b| (b[122], b[129]) = (0, 1), 2, &[-45.0])),
            "FTMS + c NSI cv=-45.00 r d"
        );
        assert_eq!(head(event(&|b| b[9] = 0, 2, &[])), "FTMS + c NSI t d");
        assert_eq!(head(event(&|b| b[32] = 1, 2, &[])), "FTMS + c NSI d w");
        // a flag that is on with no voltage in the event names nothing; wideband is an MSn flag
        assert_eq!(head(event(&|b| b[8] = 0, 1, &[])), "FTMS + c NSI");
        assert_eq!(head(event(&|b| b[32] = 1, 1, &[])), "FTMS + c NSI");
    }

    fn make_index(low: f64, high: f64) -> ScanIndexEntry {
        ScanIndexEntry {
            index: 0,
            scan_event: 0,
            scan_segment: 0,
            packet_type: 0,
            data_size: 0,
            start_time: 0.0,
            total_current: 0.0,
            base_intensity: 0.0,
            base_mz: 0.0,
            low_mz: low,
            high_mz: high,
            offset: 0,
        }
    }

    #[test]
    fn the_segment_and_the_number_of_the_event_follow_the_analyzer() {
        let mut preamble = make_preamble(1, 1, 1, 0);
        preamble.bytes[28..32].copy_from_slice(&[1, 0, 2, 0]);
        let mut event = ScanEvent {
            preamble,
            reactions: vec![],
            fraction_collectors: vec![FractionCollector {
                low_mz: 150.0,
                high_mz: 900.0,
            }],
            coefficients: vec![],
            voltages: vec![],
        };
        let entry = make_index(150.0, 900.0);
        let filter = |e: &ScanEvent| build_filter_with(e, &entry, None, None, None, 2);
        assert_eq!(filter(&event), "FTMS {1,2} + p NSI Full ms [150.00-900.00]");
        event.preamble.bytes[40] = NO_ANALYZER;
        assert_eq!(filter(&event), "{1,2} + p NSI Full ms [150.00-900.00]");
        // the 41 bytes of the first LCQ files say something else there
        event.preamble.bytes.truncate(41);
        event.preamble.bytes[40] = 4;
        assert_eq!(filter(&event), "FTMS + p NSI Full ms [150.00-900.00]");
    }

    #[test]
    fn an_mz_half_way_between_two_decimals_goes_up() {
        assert_eq!(Mz(500.125, 2).to_string(), "500.13");
        assert_eq!(Mz(500.375, 2).to_string(), "500.38");
        assert_eq!(Mz(500.12, 2).to_string(), "500.12");
        assert_eq!(Mz(1.005, 2).to_string(), "1.00");
        assert_eq!(Mz(500.03125, 4).to_string(), "500.0313");
        assert_eq!(Mz(500.03125, 5).to_string(), "500.03125");
    }

    #[test]
    fn ltq_filters_use_two_decimals_and_a_sim_names_each_window() {
        let sim = ScanEvent {
            preamble: make_preamble(1, 0, 1, 2),
            reactions: vec![],
            fraction_collectors: vec![
                FractionCollector {
                    low_mz: 428.0,
                    high_mz: 438.0,
                },
                FractionCollector {
                    low_mz: 646.5,
                    high_mz: 651.5,
                },
            ],
            coefficients: vec![],
            voltages: Vec::new(),
        };
        let idx = make_index(428.0, 651.5);
        assert_eq!(
            build_filter_with(&sim, &idx, None, None, None, 2),
            "FTMS + c NSI SIM ms [428.00-438.00, 646.50-651.50]"
        );
        let full = ScanEvent {
            preamble: make_preamble(1, 1, 1, 0),
            reactions: vec![],
            fraction_collectors: vec![],
            coefficients: vec![],
            voltages: Vec::new(),
        };
        assert_eq!(
            build_filter_with(&full, &make_index(400.0, 1400.0), None, None, None, 2),
            "FTMS + p NSI Full ms [400.00-1400.00]"
        );
    }

    /// A scan of one quadrupole is named by it, with no `ms` after.
    #[test]
    fn a_scan_of_one_quadrupole_has_no_ms_word() {
        for (byte, name) in [(6u8, "Q1MS"), (7, "Q3MS")] {
            let e = ScanEvent {
                preamble: make_preamble(1, 0, 1, byte),
                reactions: vec![],
                fraction_collectors: vec![],
                coefficients: vec![],
                voltages: vec![],
            };
            let f = build_filter_with(&e, &make_index(30.0, 350.0), None, None, None, 3);
            assert!(f.ends_with(&format!("{name} [30.000-350.000]")), "{f}");
        }
    }

    #[test]
    fn ms1_full_profile() {
        let ev = ScanEvent {
            preamble: make_preamble(1, 1, 1, 0),
            reactions: vec![],
            fraction_collectors: vec![FractionCollector {
                low_mz: 350.0,
                high_mz: 1500.0,
            }],
            coefficients: vec![],
            voltages: Vec::new(),
        };
        let idx = make_index(350.0, 1500.0);
        let s = build_filter(&ev, &idx, None, None, None);
        assert_eq!(s, "FTMS + p NSI Full ms [350.0000-1500.0000]");
        // the index may hold a wider range than the one asked for, and stands in for it only when the event has none
        let recorded = make_index(345.5, 1520.25);
        let s = build_filter(&ev, &recorded, None, None, None);
        assert_eq!(s, "FTMS + p NSI Full ms [350.0000-1500.0000]");
        let bare = ScanEvent {
            fraction_collectors: vec![],
            ..ev
        };
        let s = build_filter(&bare, &recorded, None, None, None);
        assert_eq!(s, "FTMS + p NSI Full ms [345.5000-1520.2500]");
    }

    #[test]
    fn ms2_centroid_hcd_scan_params() {
        let mut pre = make_preamble(1, 0, 2, 0);
        pre.bytes[10] = 1; // dependent
        pre.bytes[24] = 1; // HCD (code 1)
        let ev = ScanEvent {
            preamble: pre,
            reactions: vec![],
            fraction_collectors: vec![FractionCollector {
                low_mz: 150.0,
                high_mz: 2000.0,
            }],
            coefficients: vec![],
            voltages: Vec::new(),
        };
        let idx = make_index(150.0, 2000.0);
        let s = build_filter(&ev, &idx, Some(645.8311), Some(28.0), None);
        assert_eq!(s, "FTMS + c NSI d Full ms2 645.8311@hcd28.00 [150.0000-2000.0000]");
    }

    /// The MS2 of an Orbitrap Astral carry analyzer code 7: the filter names it `ASTMS`, as msconvert does (values invented).
    #[test]
    fn astral_ms2_code_7_is_astms() {
        let mut pre = make_preamble(1, 0, 2, 0);
        pre.bytes[24] = 1; // HCD (code 1)
        pre.bytes[40] = 7;
        let ev = ScanEvent {
            preamble: pre,
            reactions: vec![],
            fraction_collectors: vec![FractionCollector {
                low_mz: 120.0,
                high_mz: 1800.0,
            }],
            coefficients: vec![],
            voltages: Vec::new(),
        };
        let idx = make_index(120.0, 1800.0);
        let s = build_filter(&ev, &idx, Some(512.3456), Some(27.0), None);
        assert_eq!(s, "ASTMS + c NSI Full ms2 512.3456@hcd27.00 [120.0000-1800.0000]");
    }

    #[test]
    fn the_first_lcq_events_have_no_analyzer_byte_and_the_filter_no_analyzer_word() {
        let mut pre = make_preamble(1, 0, 1, 0);
        pre.bytes.truncate(40);
        let ev = ScanEvent {
            preamble: pre,
            reactions: Vec::new(),
            fraction_collectors: vec![FractionCollector {
                low_mz: 450.0,
                high_mz: 2000.0,
            }],
            coefficients: vec![],
            voltages: Vec::new(),
        };
        let idx = make_index(450.0, 2000.0);
        let s = build_filter_with(&ev, &idx, None, None, None, 2);
        assert_eq!(s, "+ c NSI Full ms [450.00-2000.00]");
    }

    #[test]
    fn ms2_reactions_chain() {
        let mut pre = make_preamble(1, 0, 2, 0);
        pre.bytes[10] = 1; // dependent
        pre.bytes[40] = 0; // ITMS
        pre.bytes[24] = 4; // CID
        let rxn = Reaction {
            precursor_mz: 440.254,
            unknown_double: 1.0,
            energy: 35.0,
            unknown_long1: 0,
            unknown_long2: 0,
        };
        let ev = ScanEvent {
            preamble: pre,
            reactions: vec![rxn],
            fraction_collectors: vec![FractionCollector {
                low_mz: 116.0,
                high_mz: 892.0,
            }],
            coefficients: vec![],
            voltages: Vec::new(),
        };
        let idx = make_index(116.0, 892.0);
        let s = build_filter(&ev, &idx, Some(440.254), Some(35.0), None);
        // ITMS + CID code 4 → "cid"
        assert_eq!(s, "ITMS + c NSI d Full ms2 440.2540@cid35.00 [116.0000-892.0000]");
    }

    #[test]
    fn ms3_chain() {
        let mut pre = make_preamble(1, 0, 3, 0);
        pre.bytes[10] = 1; // dependent
        pre.bytes[40] = 0; // ITMS
        pre.bytes[24] = 4; // CID
        let ev = ScanEvent {
            preamble: pre,
            reactions: vec![
                Reaction {
                    precursor_mz: 810.50,
                    unknown_double: 1.0,
                    energy: 35.0,
                    unknown_long1: 1, // CID coded by the reaction
                    unknown_long2: 0,
                },
                Reaction {
                    precursor_mz: 265.27,
                    unknown_double: 1.0,
                    energy: 35.0,
                    unknown_long1: 0,
                    unknown_long2: 0,
                },
            ],
            fraction_collectors: vec![FractionCollector {
                low_mz: 100.0,
                high_mz: 1000.0,
            }],
            coefficients: vec![],
            voltages: Vec::new(),
        };
        let idx = make_index(100.0, 1000.0);
        let s = build_filter(&ev, &idx, Some(265.27), Some(35.0), None);
        assert_eq!(
            s,
            "ITMS + c NSI d Full ms3 810.5000@cid35.00 265.2700@cid35.00 [100.0000-1000.0000]"
        );
    }

    #[test]
    fn an_earlier_step_without_its_own_code_gets_no_activation_clause() {
        let mut pre = make_preamble(1, 0, 3, 0);
        pre.bytes[10] = 1;
        pre.bytes[40] = 0; // ITMS
        pre.bytes[24] = 4;
        let ev = ScanEvent {
            preamble: pre,
            reactions: vec![rxn(810.5, 35.0, 0), rxn(265.27, 35.0, 0)],
            fraction_collectors: vec![FractionCollector {
                low_mz: 100.0,
                high_mz: 1000.0,
            }],
            coefficients: vec![],
            voltages: Vec::new(),
        };
        let s = build_filter(&ev, &make_index(100.0, 1000.0), Some(265.27), Some(35.0), None);
        assert_eq!(
            s,
            "ITMS + c NSI d Full ms3 810.5000 265.2700@cid35.00 [100.0000-1000.0000]"
        );
    }

    /// Preamble code 12 (EThcD in the firmware documentation) was never seen in a real file: the filter names the precursor and no activation.
    #[test]
    fn an_unconfirmed_preamble_code_gives_no_activation_clause() {
        let mut pre = make_preamble(1, 0, 2, 0);
        pre.bytes[10] = 1; // dependent
        pre.bytes[40] = 4; // FTMS
        pre.bytes[24] = 12;
        let ev = ScanEvent {
            preamble: pre,
            reactions: vec![],
            fraction_collectors: vec![FractionCollector {
                low_mz: 150.0,
                high_mz: 2000.0,
            }],
            coefficients: vec![],
            voltages: Vec::new(),
        };
        let idx = make_index(150.0, 2000.0);
        let s = build_filter(&ev, &idx, Some(649.12), Some(35.0), Some(28.0));
        assert_eq!(s, "FTMS + c NSI d Full ms2 649.1200 [150.0000-2000.0000]");
    }

    fn rxn(mz: f64, energy: f64, flags: u32) -> Reaction {
        Reaction {
            precursor_mz: mz,
            unknown_double: 1.0,
            energy,
            unknown_long1: flags,
            unknown_long2: 0,
        }
    }

    fn ftms_event(power: u8, code: u8, reactions: Vec<Reaction>) -> ScanEvent {
        let mut pre = make_preamble(1, 0, power, 0);
        pre.bytes[10] = 1; // dependent
        pre.bytes[24] = code;
        ScanEvent {
            preamble: pre,
            reactions,
            fraction_collectors: vec![],
            coefficients: vec![],
            voltages: Vec::new(),
        }
    }

    /// Every clause carries the activation of its own step; the single-step and same-activation chains read as they always did.
    #[test]
    fn filters_of_the_reaction_chains_do_not_change() {
        let idx = make_index(50.0, 500.0);
        let ms3 = ftms_event(3, 4, vec![rxn(500.0, 35.0, 1), rxn(300.0, 0.0, 11)]);
        assert_eq!(
            build_filter(&ms3, &idx, Some(300.0), Some(40.0), None),
            "FTMS + c NSI d Full ms3 500.0000@cid35.00 300.0000@hcd40.00 [50.0000-500.0000]"
        );
        let hcd = ftms_event(2, 1, vec![rxn(300.5, 0.0, 11)]);
        assert_eq!(
            build_filter(&hcd, &idx, Some(300.5), Some(30.0), None),
            "FTMS + c NSI d Full ms2 300.5000@hcd30.00 [50.0000-500.0000]"
        );
        let ms8 = ftms_event(
            8,
            4,
            [317.0, 261.0, 244.0, 200.0, 172.0, 145.0, 112.0]
                .map(|m| rxn(m, 25.0, 1))
                .to_vec(),
        );
        let f = build_filter(&ms8, &idx, Some(112.0), Some(25.0), None);
        assert!(
            f.starts_with("FTMS + c NSI d Full ms8 317.0000@cid25.00 261.0000@cid25.00 "),
            "{f}"
        );
        assert!(f.ends_with(" 112.0000@cid25.00 [50.0000-500.0000]"), "{f}");
        let tri = ftms_event(2, 1, vec![rxn(649.1, 0.0, 0), rxn(0.0, 0.0, 11)]);
        assert_eq!(
            build_filter(&tri, &idx, Some(649.1), Some(28.0), None),
            "FTMS + c NSI d Full ms2 649.1000@etd@hcd28.00 [50.0000-500.0000]"
        );
    }

    #[test]
    fn rare_activations_get_their_own_token() {
        let idx = make_index(50.0, 500.0);
        // ITMS: the final step takes the event's activation (code 4 = CID); the steps before it take their own flags
        let mut ms3 = ftms_event(3, 4, vec![rxn(500.0, 35.0, 3 << 1 | 1), rxn(300.0, 0.0, 1)]);
        ms3.preamble.bytes[40] = 0;
        assert_eq!(
            build_filter(&ms3, &idx, Some(300.0), Some(30.0), None),
            "ITMS + c NSI d Full ms3 500.0000@pqd35.00 300.0000@cid30.00 [50.0000-500.0000]"
        );
        let mut uvpd = ftms_event(3, 4, vec![rxn(500.0, 5.0, 11 << 1 | 1), rxn(300.0, 0.0, 11)]);
        uvpd.preamble.bytes[40] = 0;
        assert!(build_filter(&uvpd, &idx, Some(300.0), Some(30.0), None).contains(" 500.0000@uvpd5.00 "));
    }

    #[test]
    fn simultaneous_precursors_are_msx_with_one_clause_each() {
        let idx = make_index(50.0, 500.0);
        let msx = ftms_event(2, 1, vec![rxn(400.0, 0.0, 11), rxn(410.0, 0.0, 11)]);
        assert_eq!(
            build_filter(&msx, &idx, Some(410.0), Some(30.0), None),
            "FTMS + c NSI d Full msx ms2 400.0000@hcd30.00 410.0000@hcd30.00 [50.0000-500.0000]"
        );
        // each step's own energy wins over the trailer's one value
        let own = ftms_event(2, 1, vec![rxn(400.0, 27.0, 11), rxn(410.0, 33.0, 11)]);
        assert!(
            build_filter(&own, &idx, Some(410.0), Some(30.0), None).contains(" 400.0000@hcd27.00 410.0000@hcd33.00 ")
        );
    }

    #[test]
    fn an_added_collision_is_named_sa_with_a_clause_of_its_own() {
        let idx = make_index(50.0, 500.0);
        let mut e = ftms_event(2, 1, vec![rxn(400.0, 20.0, 9), rxn(400.0, 15.0, 11)]);
        e.preamble.bytes[120] = 1;
        assert_eq!(
            build_filter(&e, &idx, Some(400.0), Some(30.0), None),
            "FTMS + c NSI d sa Full ms2 400.0000@etd20.00 400.0000@hcd15.00 [50.0000-500.0000]"
        );
        e.reactions.pop();
        assert_eq!(
            build_filter(&e, &idx, Some(400.0), None, None),
            "FTMS + c NSI d sa Full ms2 400.0000@etd20.00 [50.0000-500.0000]"
        );
    }

    /// An earlier step activated by proton transfer (reaction code 8) has its own clause, as msconvert writes it (invented values).
    #[test]
    fn a_proton_transfer_step_is_named_ptr() {
        let ptr = ftms_event(3, 4, vec![rxn(812.5, 4.0, 17), rxn(845.25, 0.0, 11)]);
        assert_eq!(
            build_filter(&ptr, &make_index(100.0, 400.0), None, Some(70.0), None),
            "FTMS + c NSI d Full ms3 812.5000@ptr4.00 845.2500@hcd70.00 [100.0000-400.0000]"
        );
    }
}
