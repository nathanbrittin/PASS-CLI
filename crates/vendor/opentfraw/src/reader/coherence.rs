//! A cheap check of the scan events at open: an MSn scan whose event holds no precursor means the event layout was misread for this file version.
//! It is a hint in the warnings, never a reason to refuse a file.

use super::RawFileReader;
use crate::robust::Warning;
use crate::scan_event::ScanEvent;
use crate::MsPower;

/// The scans looked at from the start of the run.
const FIRST_SCANS: usize = 2000;

/// How many of `events` are MSn (level 2 or more) without a precursor to isolate.
fn msn_without_isolation<'a>(events: impl Iterator<Item = &'a ScanEvent>) -> usize {
    events
        .filter(|e| {
            matches!(
                e.preamble.ms_power(),
                Some(
                    MsPower::Ms2
                        | MsPower::Ms3
                        | MsPower::Ms4
                        | MsPower::Ms5
                        | MsPower::Ms6
                        | MsPower::Ms7
                        | MsPower::Ms8
                )
            ) && e.final_reaction().is_none()
        })
        .count()
}

impl RawFileReader {
    /// One warning with the count when MSn scans among the first ones have no isolation; nothing is added otherwise.
    pub(super) fn check_event_coherence(&mut self) {
        let events: Vec<ScanEvent> = (0..self.scan_index.len().min(FIRST_SCANS))
            .filter_map(|k| self.scan_event(k))
            .collect();
        let n = msn_without_isolation(events.iter());
        if n > 0 {
            self.warnings.push(Warning::Skipped {
                stage: "EventCheck",
                offset: 0,
                detail: format!(
                    "{n} of the first {} scans are MSn with no isolation: the event layout may be misread",
                    events.len()
                ),
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scan_event::{Reaction, ScanEventPreamble};

    fn event(ms_power: u8, precursors: &[f64]) -> ScanEvent {
        let mut bytes = vec![0u8; 136];
        bytes[6] = ms_power;
        ScanEvent {
            preamble: ScanEventPreamble { bytes },
            reactions: precursors
                .iter()
                .map(|&p| Reaction {
                    precursor_mz: p,
                    unknown_double: 0.0,
                    energy: 0.0,
                    unknown_long1: 0,
                    unknown_long2: 0,
                })
                .collect(),
            fraction_collectors: Vec::new(),
            coefficients: Vec::new(),
            voltages: Vec::new(),
        }
    }

    #[test]
    fn counts_only_msn_events_without_a_precursor() {
        let ev = [event(1, &[]), event(2, &[500.0]), event(2, &[]), event(3, &[0.0])];
        assert_eq!(msn_without_isolation(ev.iter()), 2);
        assert_eq!(msn_without_isolation(ev[..2].iter()), 0);
    }
}
