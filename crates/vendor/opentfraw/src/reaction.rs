//! Per-reaction view of an MSn scan: precursor, activation and energy of every step of the chain, built from the scan event and the final reaction's
//! trailer values. Used by `mzml::PrecursorInfo::reactions` and by the mzLab reader.

use crate::scan_event::{Reaction, ScanEvent};
use crate::types::{Activation, Analyzer, MsPower};

/// One step of the precursor chain (MS2 has one, MS3 two, ... MS8 seven). What is not understood stays `raw_*`.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ReactionInfo {
    pub precursor_mz: f64,
    /// Isolation width of the step: of its own record in a chain of version 66 or later, where the trailer's `MS2 Isolation Width` is the first step's;
    /// of the trailer otherwise (final step only). `None` when the record says -1 (several notches, SPS).
    pub isolation_width: Option<f64>,
    pub activation: Option<Activation>,
    /// Supplemental activation (EThcD: HCD; ETciD: CID).
    pub supplemental: Option<Activation>,
    pub energy: Option<f64>,
    /// Reaction time (ms) of an ETD, NETD, proton transfer or UVPD step, which has no energy of its own ([`Activation::energy_is_time`]).
    pub reaction_time: Option<f64>,
    /// True when the trailer says the energy is an NCE (dimensionless %); false means the unit is not known (not that it is eV).
    pub energy_is_nce: bool,
    /// Stepped NCE (`20,35,60`): every step, `energy` keeps the single value the trailer gives.
    pub energy_steps: Vec<f64>,
    pub supplemental_energy: Option<f64>,
    /// `unknown_double` of the reaction: the isolation width of the step in version 66 or later (equal to the widths of the instrument method and, where
    /// it writes one, to msconvert's on MS3 runs); a flag before.
    pub raw_double: f64,
    pub raw_flags: u32,
    /// `unknown_long2` of the reaction; unverified against RFR (isolation offset? multiplex count?).
    pub raw_long2: u32,
    /// Several precursors isolated together at this level (MSX, multi-band DIA): more steps than the level has, so they are not a chain.
    pub multiple: bool,
    /// Selected ion and charge of this step, when the trailer's monoisotopic m/z and charge are known to be this step's.
    pub selected_mz: Option<f64>,
    pub charge: Option<i32>,
}

/// What the trailer says about the final reaction.
#[derive(Debug, Clone, Default)]
pub struct FinalReaction {
    pub isolation_width: Option<f64>,
    pub energy: Option<f64>,
    pub energy_is_nce: bool,
    pub energy_steps: Vec<f64>,
    pub supplemental_energy: Option<f64>,
    /// A plain MS2 of version 66 or later keeps its isolation width in the reaction record (`unknown_double`): msconvert's offsets are half of it
    /// (ion trap and Orbitrap files), and every step of an MSn chain keeps its own. Older versions keep 1.0 there as a flag.
    pub width_in_reaction: bool,
}

impl Reaction {
    /// Activation coded in `unknown_long1`: bit 0 says the energy is set, the rest is the Thermo activation type (0 CID, 1 MPD, 2 ECD, 3 PQD, 4 ETD,
    /// 5 HCD, 8 PTR, 9 NETD, 10 NPTR, 11 UVPD). Only CID (1) and HCD (11) are seen in the corpus, the others come from the public Thermo enumeration and are
    /// unverified against RFR (tests build one event per code).
    pub fn activation(&self) -> Option<Activation> {
        if self.unknown_long1 & 1 == 0 {
            return None;
        }
        Some(match self.unknown_long1 >> 1 {
            0 => Activation::CID,
            1 => Activation::MPID,
            2 => Activation::ECD,
            3 => Activation::PQD,
            4 => Activation::ETD,
            5 => Activation::HCD,
            8 => Activation::PTR,
            9 => Activation::NETD,
            10 => Activation::NPTR,
            11 => Activation::UVPD,
            _ => return None,
        })
    }
}

/// The width a step's own reaction record gives, when the file's version keeps it there.
fn own_width(rx: &Reaction, fin: &FinalReaction) -> Option<f64> {
    Some(rx.unknown_double).filter(|&w| fin.width_in_reaction && w > 0.0 && w.is_finite())
}

impl ReactionInfo {
    /// The step with its stored number under the right name: a time for an ion-ion reaction, an energy for the others.
    fn timed(mut self) -> Self {
        if self.activation.is_some_and(Activation::energy_is_time) {
            self.reaction_time = self.energy.take();
            self.energy_is_nce = false;
        }
        self
    }
}

/// The chain of `event`: one entry per reaction with a precursor, in order. Empty without reactions. The reactions are read as `scan_filter` reads
/// them, so the two always agree on which steps exist and which one is the final.
pub fn chain(event: &ScanEvent, fin: &FinalReaction) -> Vec<ReactionInfo> {
    let rs = &event.reactions;
    let sa = event.preamble.supplemental_activation();
    let act = event.activation();
    let info = |rx: &Reaction| ReactionInfo {
        precursor_mz: rx.precursor_mz,
        energy: Some(rx.energy).filter(|&e| e > 0.0),
        raw_double: rx.unknown_double,
        raw_flags: rx.unknown_long1,
        raw_long2: rx.unknown_long2,
        ..Default::default()
    };
    let valid = event.isolations().count();
    // an MSn scan has n-1 isolation steps; more valid reactions than that are simultaneous precursors
    let multiple = match event.preamble.ms_power() {
        Some(MsPower::Ms2) => valid > 1,
        Some(MsPower::Ms3) => valid > 2,
        Some(MsPower::Ms4) => valid > 3,
        Some(MsPower::Ms5) => valid > 4,
        Some(MsPower::Ms6) => valid > 5,
        Some(MsPower::Ms7) => valid > 6,
        Some(MsPower::Ms8) => valid > 7,
        _ => false,
    };
    let tribrid_ethcd = event.preamble.ms_power() == Some(MsPower::Ms2)
        && rs.iter().any(|r| r.precursor_mz <= 0.0)
        && valid == 1
        && event.preamble.analyzer() == Some(Analyzer::FTMS)
        && matches!(event.preamble_activation(), Some(Activation::CID | Activation::HCD));
    if tribrid_ethcd {
        let Some(rx) = rs.iter().find(|r| r.precursor_mz > 0.0) else {
            return Vec::new();
        };
        let second = rs.iter().find(|r| r.precursor_mz <= 0.0).and_then(Reaction::activation);
        return vec![ReactionInfo {
            activation: Some(Activation::ETD),
            supplemental: second.or(act),
            supplemental_energy: fin.energy,
            isolation_width: fin.isolation_width,
            ..info(rx)
        }
        .timed()];
    }
    let last = event.isolations().next_back().map_or(0, |(i, _)| i);
    event
        .isolations()
        .map(|(i, rx)| {
            let mut out = ReactionInfo { multiple, ..info(rx) };
            if sa && rx.activation().is_some_and(Activation::energy_is_time) {
                // the collision is a reaction of its own (Fusion); an older trap does not list it, and has only collisions in the trap
                let added = rs.get(i + 1).filter(|_| event.is_supplemental(i + 1));
                out.supplemental = added.map_or(Some(Activation::CID), Reaction::activation);
                out.supplemental_energy = added.map(|r| r.energy).filter(|&e| e > 0.0);
            }
            // precursors isolated together: each has its own window. The trailer's one width can be the span from the first to the last (Exploris)
            if multiple {
                out.isolation_width = own_width(rx, fin).or(fin.isolation_width);
            } else if valid > 1 {
                out.isolation_width = own_width(rx, fin);
            }
            if i != last {
                // an earlier step says its activation itself or it is not known: the final step's is not lent to it
                out.activation = rx.activation();
                out.energy_is_nce = fin.energy_is_nce;
                return out.timed();
            }
            if valid == 1 {
                out.isolation_width = fin.isolation_width.or(own_width(rx, fin));
            } else if !fin.width_in_reaction {
                out.isolation_width = fin.isolation_width;
            }
            // with several steps the trailer's one energy may be any step's: each step keeps its own, the trailer only fills a step without one
            if valid >= 2 && out.energy.is_some() {
                out.energy_is_nce = fin.energy_is_nce;
            } else if act.is_some_and(Activation::energy_is_time) {
                out.energy = out.energy.or(fin.energy);
            } else {
                out.energy = fin.energy.or(out.energy);
                out.energy_is_nce = fin.energy.is_some() && fin.energy_is_nce;
            }
            out.energy_steps = fin.energy_steps.clone();
            out.activation = act;
            out.timed()
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scan_event::{FractionCollector, ScanEventPreamble};

    fn rx(mz: f64, energy: f64, flags: u32) -> Reaction {
        Reaction {
            precursor_mz: mz,
            unknown_double: 2.0,
            energy,
            unknown_long1: flags,
            unknown_long2: 0,
        }
    }

    fn event(power: u8, analyzer: u8, code: u8, reactions: Vec<Reaction>) -> ScanEvent {
        let mut bytes = vec![0u8; 136];
        bytes[6] = power;
        bytes[10] = 1;
        bytes[24] = code;
        bytes[40] = analyzer;
        ScanEvent {
            preamble: ScanEventPreamble { bytes },
            reactions,
            fraction_collectors: vec![FractionCollector {
                low_mz: 50.0,
                high_mz: 500.0,
            }],
            coefficients: Vec::new(),
            voltages: Vec::new(),
        }
    }

    fn fin(energy: f64, nce: bool) -> FinalReaction {
        FinalReaction {
            isolation_width: Some(1.2),
            energy: Some(energy),
            energy_is_nce: nce,
            ..Default::default()
        }
    }

    #[test]
    fn a_plain_ms2_without_a_trailer_width_takes_it_from_its_reaction_in_version_66() {
        let mut one = rx(300.5, 0.0, 1);
        one.unknown_double = 2.0;
        let ev = event(2, 4, 1, vec![one]);
        let bare = |on| FinalReaction {
            width_in_reaction: on,
            ..Default::default()
        };
        assert_eq!(chain(&ev, &bare(true))[0].isolation_width, Some(2.0));
        // an older version keeps 1.0 there as a flag: no width
        assert_eq!(chain(&ev, &bare(false))[0].isolation_width, None);
        // the trailer's own width wins when it has one
        assert_eq!(chain(&ev, &fin(30.0, true))[0].isolation_width, Some(1.2));
    }

    #[test]
    fn ms2_hcd_has_one_step_with_the_trailer_values() {
        let c = chain(&event(2, 4, 1, vec![rx(300.5, 0.0, 11)]), &fin(30.0, true));
        assert_eq!(c.len(), 1);
        let r = &c[0];
        assert_eq!((r.precursor_mz, r.activation), (300.5, Some(Activation::HCD)));
        assert_eq!(
            (r.energy, r.energy_is_nce, r.isolation_width),
            (Some(30.0), true, Some(1.2))
        );
        assert_eq!(r.raw_flags, 11);
    }

    #[test]
    fn each_step_of_a_version_66_chain_has_its_own_width_and_several_notches_have_none() {
        let (mut a, mut b) = (rx(500.0, 35.0, 1), rx(300.0, 45.0, 11));
        (a.unknown_double, b.unknown_double) = (0.7, 2.5);
        // the trailer's `MS2 Isolation Width` repeats the first step's
        let last = FinalReaction {
            width_in_reaction: true,
            isolation_width: Some(0.7),
            ..fin(45.0, true)
        };
        let widths = |a: &Reaction, b: &Reaction| -> Vec<_> {
            chain(&event(3, 4, 4, vec![a.clone(), b.clone()]), &last)
                .iter()
                .map(|r| r.isolation_width)
                .collect()
        };
        assert_eq!(widths(&a, &b), [Some(0.7), Some(2.5)]);
        b.unknown_double = -1.0;
        assert_eq!(widths(&a, &b), [Some(0.7), None]);
    }

    #[test]
    fn ms2_cid_on_ftms_is_cid_in_ev() {
        let c = chain(&event(2, 4, 4, vec![rx(300.5, 0.0, 1)]), &fin(35.0, false));
        assert_eq!(
            (c[0].activation, c[0].energy, c[0].energy_is_nce),
            (Some(Activation::CID), Some(35.0), false)
        );
    }

    #[test]
    fn ms3_cid_then_hcd_keeps_each_activation() {
        let e = event(3, 4, 4, vec![rx(500.0, 35.0, 1), rx(300.0, 0.0, 11)]);
        let c = chain(&e, &fin(40.0, true));
        let got: Vec<_> = c.iter().map(|r| (r.precursor_mz, r.activation, r.energy)).collect();
        assert_eq!(
            got,
            vec![
                (500.0, Some(Activation::CID), Some(35.0)),
                (300.0, Some(Activation::HCD), Some(40.0))
            ]
        );
        assert_eq!((c[0].isolation_width, c[1].isolation_width), (None, Some(1.2)));
        assert_eq!(c[0].raw_double, 2.0);
    }

    #[test]
    fn ms8_chain_has_seven_steps() {
        let mz = [317.0, 261.0, 244.0, 200.0, 172.0, 145.0, 112.0];
        let e = event(8, 4, 4, mz.iter().map(|&m| rx(m, 25.0, 1)).collect());
        let c = chain(&e, &fin(25.0, true));
        assert_eq!(c.iter().map(|r| r.precursor_mz).collect::<Vec<_>>(), mz);
        assert!(c.iter().all(|r| r.activation == Some(Activation::CID)));
    }

    #[test]
    fn an_unconfirmed_preamble_code_leaves_the_activation_unknown() {
        let fin = FinalReaction {
            supplemental_energy: Some(28.0),
            ..fin(35.0, true)
        };
        // preamble 12 (EThcD in the firmware documentation, never seen) and a reaction that codes nothing
        let c = chain(&event(2, 4, 12, vec![rx(649.1, 0.0, 0)]), &fin);
        assert_eq!((c[0].activation, c[0].supplemental), (None, None));
        assert_eq!(c[0].energy, Some(35.0));
        // the same event whose reaction codes ETD (4 << 1 | 1)
        let c = chain(&event(2, 4, 12, vec![rx(649.1, 0.0, 9)]), &fin);
        assert_eq!(c[0].activation, Some(Activation::ETD));
    }

    #[test]
    fn tribrid_ethcd_and_etcid_read_the_second_reaction() {
        let hcd = chain(
            &event(2, 4, 1, vec![rx(649.1, 0.0, 0), rx(0.0, 0.0, 11)]),
            &fin(28.0, true),
        );
        let cid = chain(
            &event(2, 4, 4, vec![rx(649.1, 0.0, 0), rx(0.0, 0.0, 1)]),
            &fin(28.0, true),
        );
        assert_eq!(
            (hcd[0].activation, hcd[0].supplemental, hcd[0].supplemental_energy),
            (Some(Activation::ETD), Some(Activation::HCD), Some(28.0))
        );
        assert_eq!(cid[0].supplemental, Some(Activation::CID));
    }

    /// One precursor and two activations: the second reaction is the collision added to the first, not a second precursor.
    #[test]
    fn a_collision_added_to_an_electron_transfer_is_no_second_precursor() {
        let sa = |rs: Vec<Reaction>| {
            let mut e = event(2, 4, 1, rs);
            e.preamble.bytes[120] = 1;
            e
        };
        let two = || vec![rx(649.1, 20.0, 9), rx(649.1, 15.0, 11)];
        let c = chain(&sa(two()), &fin(28.0, true));
        assert_eq!(c.len(), 1);
        assert!(!c[0].multiple);
        assert_eq!(
            (c[0].activation, c[0].reaction_time, c[0].energy),
            (Some(Activation::ETD), Some(20.0), None)
        );
        assert_eq!(
            (c[0].supplemental, c[0].supplemental_energy),
            (Some(Activation::HCD), Some(15.0))
        );
        // an older trap says it in the event only, and has no other collision than its own
        let c = chain(&sa(vec![rx(649.1, 100.0, 9)]), &fin(28.0, true));
        assert_eq!(
            (c[0].supplemental, c[0].supplemental_energy),
            (Some(Activation::CID), None)
        );
        // without the mark of the event they are two windows, and so are two precursors with it
        assert_eq!(chain(&event(2, 4, 1, two()), &fin(28.0, true)).len(), 2);
        let c = chain(&sa(vec![rx(649.1, 20.0, 9), rx(700.2, 15.0, 11)]), &fin(28.0, true));
        assert!(c.len() == 2 && c.iter().all(|r| r.multiple));
    }

    #[test]
    fn stepped_nce_stays_a_list() {
        let fin = FinalReaction {
            energy_steps: vec![20.0, 35.0, 60.0],
            ..fin(35.0, true)
        };
        let c = chain(&event(2, 4, 1, vec![rx(300.5, 0.0, 11)]), &fin);
        assert_eq!(c[0].energy_steps, vec![20.0, 35.0, 60.0]);
    }

    #[test]
    fn no_reactions_no_chain() {
        assert!(chain(&event(2, 4, 1, vec![]), &FinalReaction::default()).is_empty());
    }

    /// The bytes of a counted v66 MS3 event (CID then HCD flags) read back into the chain.
    #[test]
    fn a_counted_event_from_bytes_gives_the_chain() {
        use crate::scan_event::{counted_tests::counted_event, COUNTED_BODY};
        let mut bytes = counted_event(&[500.0, 300.0]);
        bytes[24] = 1; // preamble: HCD family code, FTMS below
        bytes[40] = 4;
        for (i, flags) in [1u32, 11].into_iter().enumerate() {
            let at = 136 + 4 + i * 56 + 24;
            bytes[at..at + 4].copy_from_slice(&flags.to_le_bytes());
        }
        let mut r = crate::reader::BinaryReader::new(std::io::Cursor::new(bytes));
        let e = ScanEvent::read(&mut r, 66, [COUNTED_BODY; 3]).unwrap();
        // the trailer's 40 may be either step's: each step keeps the energy of its own reaction
        let c = chain(&e, &fin(40.0, true));
        let got: Vec<_> = c.iter().map(|r| (r.precursor_mz, r.activation, r.energy)).collect();
        assert_eq!(
            got,
            vec![
                (500.0, Some(Activation::CID), Some(25.0)),
                (300.0, Some(Activation::HCD), Some(25.0))
            ]
        );
    }

    #[test]
    fn every_activation_code_has_an_event_that_reads_back() {
        // flags: bit 0 = energy set, the rest the Thermo activation type; each code builds one MS2 event
        for (code, want) in [
            (0u32, Activation::CID),
            (1, Activation::MPID),
            (2, Activation::ECD),
            (3, Activation::PQD),
            (4, Activation::ETD),
            (5, Activation::HCD),
            (11, Activation::UVPD),
        ] {
            let r = rx(500.0, 20.0, code << 1 | 1);
            assert_eq!(r.activation(), Some(want), "code {code}");
            let c = chain(&event(2, 0, 4, vec![r]), &fin(20.0, false));
            assert_eq!(c[0].raw_flags, code << 1 | 1);
        }
        assert_eq!(rx(500.0, 20.0, 0).activation(), None);
        assert_eq!(rx(500.0, 20.0, 13 << 1 | 1).activation(), None);
    }

    #[test]
    fn an_ion_trap_ms3_keeps_etd_and_pqd_of_the_early_steps() {
        let e = event(3, 0, 4, vec![rx(600.0, 100.0, 4 << 1 | 1), rx(400.0, 30.0, 3 << 1 | 1)]);
        let c = chain(&e, &fin(30.0, false));
        assert_eq!(c[0].activation, Some(Activation::ETD));
        // the number of an ETD step is its reaction time, not an energy
        assert_eq!((c[0].energy, c[0].reaction_time), (None, Some(100.0)));
        assert_eq!((c[1].energy, c[1].reaction_time), (Some(30.0), None));
        assert!(!c[0].multiple && !c[1].multiple);
    }

    #[test]
    fn simultaneous_precursors_are_marked_multiple_and_a_chain_is_not() {
        let new = FinalReaction {
            width_in_reaction: true,
            ..fin(30.0, true)
        };
        let msx = chain(
            &event(
                2,
                4,
                1,
                vec![rx(400.0, 0.0, 11), rx(410.0, 0.0, 11), rx(420.0, 0.0, 11)],
            ),
            &new,
        );
        assert_eq!(msx.len(), 3);
        assert!(msx.iter().all(|r| r.multiple));
        // each window has the width of its own reaction, the trailer's only where the file keeps none there
        assert!(msx.iter().all(|r| r.isolation_width == Some(2.0)));
        let pair = event(2, 4, 1, vec![rx(400.0, 0.0, 11), rx(410.0, 0.0, 11)]);
        assert!((chain(&pair, &fin(30.0, true)).iter()).all(|r| r.isolation_width == Some(1.2)));
        let ms3 = chain(
            &event(3, 4, 4, vec![rx(500.0, 35.0, 1), rx(300.0, 0.0, 11)]),
            &fin(40.0, true),
        );
        assert!(ms3.iter().all(|r| !r.multiple));
        let tribrid = chain(
            &event(2, 4, 1, vec![rx(649.1, 0.0, 0), rx(0.0, 0.0, 11)]),
            &fin(28.0, true),
        );
        assert!(!tribrid[0].multiple);
    }
}
