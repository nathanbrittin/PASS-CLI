use crate::error::Result;
use crate::reader::BinaryReader;
use std::io::{Read, Seek};

/// Precursor reaction info for MS2+ scans (32 bytes).
#[derive(Debug, Clone)]
pub struct Reaction {
    pub precursor_mz: f64,
    pub unknown_double: f64,
    pub energy: f64,
    pub unknown_long1: u32,
    pub unknown_long2: u32,
}

/// M/z acquisition range.
#[derive(Debug, Clone)]
pub struct FractionCollector {
    pub low_mz: f64,
    pub high_mz: f64,
}

/// Scan event preamble - byte array encoding scan parameters.
#[derive(Debug, Clone)]
pub struct ScanEventPreamble {
    pub bytes: Vec<u8>,
}

/// The ion source code of an event that states none.
const ANY_SOURCE: u8 = 10;

/// Complete scan event.
#[derive(Debug, Clone)]
pub struct ScanEvent {
    pub preamble: ScanEventPreamble,
    pub reactions: Vec<Reaction>,
    pub fraction_collectors: Vec<FractionCollector>,
    pub coefficients: Vec<f64>,
    /// The voltages the scan was taken at, as the filter names them: source fragmentation (`sid=`) first, then the FAIMS compensation
    /// voltage (`cv=`), each present when the preamble says it is on.
    pub voltages: Vec<f64>,
}

/// The scan events of a file, one per scan, kept compactly: the preambles (136 bytes, a handful of distinct ones in a DDA file) once each, and the reactions,
/// the fraction collectors and the calibration coefficients of all the events in three flat tables with the end of each event's part. [`Self::get`] builds the
/// event of a scan when asked.
#[derive(Debug, Clone, Default)]
pub struct ScanEventTable {
    presets: Vec<ScanEventPreamble>,
    preset_of: Vec<u32>,
    reactions: Vec<Reaction>,
    reactions_end: Vec<u32>,
    collectors: Vec<FractionCollector>,
    collectors_end: Vec<u32>,
    coefficients: Vec<f64>,
    coefficients_end: Vec<u32>,
    voltages: Vec<f64>,
    voltages_end: Vec<u32>,
}

impl ScanEventTable {
    pub fn with_capacity(n: usize) -> Self {
        Self {
            preset_of: Vec::with_capacity(n),
            reactions_end: Vec::with_capacity(n),
            collectors_end: Vec::with_capacity(n),
            coefficients_end: Vec::with_capacity(n),
            ..Self::default()
        }
    }

    /// The TSQ Quantum and Vantage write 25 as the energy of every SRM event, whatever the energies of the method (one scan covers products of several
    /// energies): when all the reactions hold it, it is no energy of the run and becomes 0 ("none"). `srm`: the run is known to measure transitions; else the
    /// product ranges of its events must all be those of transitions (a product scan covers a wide range, and its energy is its own).
    pub(crate) fn drop_default_srm_energy(&mut self, srm: bool) {
        const DEFAULT: f64 = 25.0;
        const WIDEST_TRANSITION: f64 = 5.0;
        let narrow = |w: &FractionCollector| w.high_mz - w.low_mz <= WIDEST_TRANSITION;
        let srm = srm || (!self.collectors.is_empty() && self.collectors.iter().all(narrow));
        if srm && self.reactions.iter().all(|r| r.energy == DEFAULT) {
            self.reactions.iter_mut().for_each(|r| r.energy = 0.0);
        }
    }

    /// The ion source of events that do not state one (byte 11 = 10, "any": an LCQ writes it on every scan) is the one of the method's own events,
    /// when those name a single one. Dependent scans keep none, as in their filter from the instrument.
    pub(crate) fn source_unstated(&self) -> bool {
        self.presets.iter().any(|p| p.bytes.get(11) == Some(&ANY_SOURCE))
    }

    pub(crate) fn state_source(&mut self, method: &ScanEventTable) {
        let mut codes = method
            .presets
            .iter()
            .filter_map(|p| p.bytes.get(11).copied())
            .filter(|&c| crate::Ionization::from_byte(c).is_some());
        let Some(code) = codes.next() else { return };
        if codes.any(|c| c != code) {
            return;
        }
        for p in &mut self.presets {
            if p.is_dependent() {
                continue;
            }
            if let Some(b) = p.bytes.get_mut(11).filter(|b| **b == ANY_SOURCE) {
                *b = code;
            }
        }
    }

    /// Appends an event (its preamble is shared with an earlier one that has the same bytes).
    pub fn push(&mut self, e: ScanEvent) {
        let i = match self.presets.iter().rposition(|p| p.bytes == e.preamble.bytes) {
            Some(i) => i,
            None => {
                self.presets.push(e.preamble);
                self.presets.len() - 1
            }
        };
        self.preset_of.push(i as u32);
        self.reactions.extend(e.reactions);
        self.reactions_end.push(self.reactions.len() as u32);
        self.collectors.extend(e.fraction_collectors);
        self.collectors_end.push(self.collectors.len() as u32);
        self.coefficients.extend(e.coefficients);
        self.coefficients_end.push(self.coefficients.len() as u32);
        self.voltages.extend(e.voltages);
        self.voltages_end.push(self.voltages.len() as u32);
    }

    pub fn len(&self) -> usize {
        self.preset_of.len()
    }

    pub fn is_empty(&self) -> bool {
        self.preset_of.is_empty()
    }

    /// Event `i`.
    pub fn get(&self, i: usize) -> Option<ScanEvent> {
        let start = |ends: &[u32]| if i == 0 { 0 } else { ends[i - 1] as usize };
        let preamble = self.presets.get(*self.preset_of.get(i)? as usize)?.clone();
        Some(ScanEvent {
            preamble,
            reactions: self.reactions[start(&self.reactions_end)..self.reactions_end[i] as usize].to_vec(),
            fraction_collectors: self.collectors[start(&self.collectors_end)..self.collectors_end[i] as usize].to_vec(),
            coefficients: self.coefficients[start(&self.coefficients_end)..self.coefficients_end[i] as usize].to_vec(),
            voltages: self.voltages[start(&self.voltages_end)..self.voltages_end[i] as usize].to_vec(),
        })
    }

    pub fn first(&self) -> Option<ScanEvent> {
        self.get(0)
    }

    /// The positions of the events that hold what no instrument writes: a preamble whose polarity, mode, MS power, scan type and ionization bytes are
    /// mostly codes nobody defines (one unknown code is an acquisition mode this reader does not name; three of five is junk), or a reaction with a
    /// precursor or an energy that is not a finite number in a mass range. Each distinct preamble is judged once. Layouts before the Thermo 57 files
    /// put these bytes elsewhere: none is judged there (`min_version`).
    pub fn implausible(&self, min_version: u32, version: u32) -> Vec<usize> {
        if version < min_version {
            return Vec::new();
        }
        let bad_preset: Vec<bool> = self
            .presets
            .iter()
            .map(|p| {
                [
                    p.polarity().is_none(),
                    p.scan_mode().is_none(),
                    p.ms_power_unknown(),
                    p.scan_type().is_none(),
                    p.ionization().is_none(),
                ]
                .iter()
                .filter(|&&unknown| unknown)
                .count()
                    >= 3
            })
            .collect();
        let bad_reaction = |r: &Reaction| {
            !(r.precursor_mz.is_finite()
                && (0.0..=1e5).contains(&r.precursor_mz)
                && r.energy.is_finite()
                && r.energy.abs() <= 1e5)
        };
        (0..self.len())
            .filter(|&i| {
                let from = if i == 0 { 0 } else { self.reactions_end[i - 1] as usize };
                bad_preset[self.preset_of[i] as usize]
                    || self.reactions[from..self.reactions_end[i] as usize]
                        .iter()
                        .any(bad_reaction)
            })
            .collect()
    }

    pub fn iter(&self) -> impl Iterator<Item = ScanEvent> + '_ {
        (0..self.len()).filter_map(|i| self.get(i))
    }
}

impl ScanEventPreamble {
    pub(crate) fn size_for_version(version: u32) -> usize {
        match version {
            0..=8 => 41,
            47 => 32,
            50 => 40,
            57 | 60 => 80,
            62 => 120,
            63 | 64 => 128,
            _ => 136, // v66+
        }
    }

    /// Polarity: byte 4.
    pub fn polarity(&self) -> Option<crate::Polarity> {
        self.bytes.get(4).and_then(|&b| crate::Polarity::from_byte(b))
    }

    /// Scan mode (centroid/profile): byte 5.
    pub fn scan_mode(&self) -> Option<crate::ScanMode> {
        self.bytes.get(5).and_then(|&b| crate::ScanMode::from_byte(b))
    }

    /// MS power: byte 6.
    pub fn ms_power(&self) -> Option<crate::MsPower> {
        self.bytes.get(6).and_then(|&b| crate::MsPower::from_byte(b))
    }

    /// The kind of a precursor-ion, neutral-loss or neutral-gain scan (byte 6).
    pub fn parent_scan(&self) -> Option<crate::ParentScan> {
        match self.bytes.get(6)? {
            255 => Some(crate::ParentScan::Precursor),
            254 => Some(crate::ParentScan::NeutralLoss),
            253 => Some(crate::ParentScan::NeutralGain),
            _ => None,
        }
    }

    /// Whether byte 6 holds an MS order that neither [`crate::MsPower`] nor [`Self::parent_scan`] names (MS9 and above): its level is not decoded.
    pub fn ms_power_unknown(&self) -> bool {
        self.parent_scan().is_none()
            && self
                .bytes
                .get(6)
                .is_some_and(|&b| crate::MsPower::from_byte(b).is_none())
    }

    /// Scan type: byte 7.
    pub fn scan_type(&self) -> Option<crate::ScanType> {
        self.bytes.get(7).and_then(|&b| crate::ScanType::from_byte(b))
    }

    /// The segment and the number of the event, bytes 28 to 31, when the event carries them (an ISQ and the first Exactive do, the others write -1): Xcalibur writes them after the analyzer.
    pub fn method_place(&self) -> Option<(i16, i16)> {
        let at = |k: usize| Some(i16::from_le_bytes([*self.bytes.get(k)?, *self.bytes.get(k + 1)?]));
        let place = (at(28)?, at(30)?);
        // the short preamble of the first LCQ files has something else there
        (self.bytes.len() >= 80 && place.0 >= 0 && place.1 >= 0).then_some(place)
    }

    /// Dependent scan flag: byte 10.
    pub fn is_dependent(&self) -> bool {
        self.bytes.get(10).copied() == Some(1)
    }

    /// True if this scan is a Data-Independent Acquisition (DIA) MS2+ scan:
    /// ms_power >= 2 and the dependent flag is NOT set.  In DIA mode the
    /// instrument selects a wide isolation window and fragments all ions in
    /// that window together, without targeting a specific precursor.
    pub fn is_dia(&self) -> bool {
        let ms_power = self.bytes.get(6).copied().unwrap_or(0);
        ms_power >= 2 && !self.is_dependent()
    }

    /// Ionization mode: byte 11.
    pub fn ionization(&self) -> Option<crate::Ionization> {
        self.bytes.get(11).and_then(|&b| crate::Ionization::from_byte(b))
    }

    /// Activation method: byte 24.
    pub fn activation(&self) -> Option<crate::Activation> {
        self.bytes.get(24).and_then(|&b| crate::Activation::from_byte(b))
    }

    /// Wideband (broadband isolation) flag: byte 32.
    pub fn is_wideband(&self) -> bool {
        self.bytes.get(32).copied() == Some(1)
    }

    /// Source fragmentation is on: byte 8 is 0 (1 off, 2 any). Seen on LTQ Orbitrap XL and Stellar events whose filter carries `sid=`.
    pub fn source_fragmentation(&self) -> bool {
        self.bytes.get(8).copied() == Some(0)
    }

    /// Is a collision added to the electron transfer of the scan (`sa` in the filter: EThcD, ETciD, ETcaD)? 1 in every such scan of an LTQ Orbitrap and
    /// of a Fusion, 0 in the others.
    pub fn supplemental_activation(&self) -> bool {
        self.bytes.get(120).copied() == Some(1)
    }

    /// The FAIMS compensation voltage is on: byte 122 is 0 (1 off, 2 any). Seen on Eclipse and Lumos events whose filter carries `cv=`.
    pub fn compensation_voltage(&self) -> bool {
        self.bytes.get(122).copied() == Some(0)
    }

    /// The letter of the ion-trap scan rate the filter carries: `t` (turbo, byte 9 is 0: Stellar) or `r` (rapid, byte 129 is 1: Eclipse);
    /// none for the other rates, which no checked file writes.
    pub fn scan_rate_letter(&self) -> Option<char> {
        if self.bytes.get(9).copied() == Some(0) {
            Some('t')
        } else if self.bytes.get(129).copied() == Some(1) {
            Some('r')
        } else {
            None
        }
    }

    /// Analyzer type: byte 40.
    pub fn analyzer(&self) -> Option<crate::Analyzer> {
        self.bytes.get(40).and_then(|&b| crate::Analyzer::from_byte(b))
    }

    /// Raw value of the activation byte (byte 24). Useful for diagnostics when
    /// `activation()` returns `None` (unrecognised code).
    pub fn activation_byte(&self) -> u8 {
        self.bytes.get(24).copied().unwrap_or(0)
    }
}

/// The product ranges of a v66 SRM event (TSQ run with one reaction per event, at body offset 4): the count follows the reaction block, the
/// pairs follow the count, one per monitored product. `None` unless every pair is a plausible window inside the body.
fn srm_ranges(preamble: &ScanEventPreamble, reactions: &[Reaction], body: &[u8]) -> Option<Vec<FractionCollector>> {
    if preamble.scan_type() != Some(crate::ScanType::Srm) || reactions.len() != 1 {
        return None;
    }
    let count_at = 4 + 32 + 24;
    let n = crate::bytes::read_u32_le(body, count_at).ok()? as usize;
    if n == 0 || count_at + 4 + n * 16 > body.len() {
        return None;
    }
    (0..n)
        .map(|i| {
            let at = count_at + 4 + i * 16;
            let low_mz = crate::bytes::read_f64_le(body, at).ok()?;
            let high_mz = crate::bytes::read_f64_le(body, at + 8).ok()?;
            (low_mz.is_finite() && low_mz >= 0.1 && low_mz <= high_mz && high_mz <= 50_000.0)
                .then_some(FractionCollector { low_mz, high_mz })
        })
        .collect()
}

/// `unknown_long1` of a reaction whose activation is CID (an HCD reaction carries 11).
pub(crate) const CID_REACTION_FLAG: u32 = 1;

/// Preamble activation codes (byte 24) seen in real files: 1 HCD (Q Exactive), 4 CID or HCD (see `ScanEvent::preamble_activation`). The other
/// codes `Activation::from_byte` names come from firmware documentation and were never checked: an event with one of them has no activation
/// unless its reaction codes one.
pub const CONFIRMED_ACTIVATION_CODES: [u8; 2] = [1, 4];

/// Marks `sizes` of `ScanEvent::read` for a v66 table of counted events (see `read_counted`).
pub(crate) const COUNTED_BODY: usize = usize::MAX;
/// Marks `sizes` of `ScanEvent::read` for a v66 table of events that give their own lengths (see `read_described`).
pub(crate) const DESCRIBED_BODY: usize = usize::MAX - 1;
/// Body of an event without reactions (an MS1 scan) and bytes added by each reaction.
pub(crate) const COUNTED_BASE: usize = 96;
pub(crate) const COUNTED_STEP: usize = 56;
/// Largest reaction count believed (MS8 has seven).
pub(crate) const COUNTED_MAX: usize = 16;

/// Reactions of a fixed-size v66 body that opens with a count followed by `COUNTED_STEP`-byte slots;
/// empty unless the count fits the body and every precursor m/z is plausible.
fn counted_reactions(body: &[u8]) -> Vec<Reaction> {
    let Ok(n) = crate::bytes::read_u32_le(body, 0) else {
        return Vec::new();
    };
    let n = n as usize;
    if n == 0 || n > COUNTED_MAX || 4 + (n - 1) * COUNTED_STEP + 32 > body.len() {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let off = 4 + i * COUNTED_STEP;
        let (Ok(mz), Ok(unk), Ok(energy), Ok(ul1), Ok(ul2)) = (
            crate::bytes::read_f64_le(body, off),
            crate::bytes::read_f64_le(body, off + 8),
            crate::bytes::read_f64_le(body, off + 16),
            crate::bytes::read_u32_le(body, off + 24),
            crate::bytes::read_u32_le(body, off + 28),
        ) else {
            return Vec::new();
        };
        if !(mz.is_finite() && mz > 0.0 && mz < 50_000.0) {
            return Vec::new();
        }
        out.push(Reaction {
            precursor_mz: mz,
            unknown_double: unk,
            energy,
            unknown_long1: ul1,
            unknown_long2: ul2,
        });
    }
    out
}

/// The voltages of a fixed-size v66 body, a count at `at` and one f64 each; none unless the count is one or two (source fragmentation,
/// compensation voltage) and every value is a voltage an instrument can apply.
fn fixed_voltages(body: &[u8], at: usize) -> Vec<f64> {
    let Ok(n) = crate::bytes::read_u32_le(body, at) else {
        return Vec::new();
    };
    let values: Vec<f64> = (0..n.min(3) as usize)
        .filter_map(|i| crate::bytes::read_f64_le(body, at + 4 + i * 8).ok())
        .collect();
    let plausible =
        (1..=2).contains(&n) && values.len() == n as usize && values.iter().all(|v| v.is_finite() && v.abs() <= 1000.0);
    if plausible {
        values
    } else {
        Vec::new()
    }
}

impl ScanEvent {
    /// Activation of the scan (its final step). The final reaction's own code wins when it has one (`Reaction::activation`, the public
    /// Thermo enumeration; a code it does not name stays unknown). Without one the preamble decides, and only with the codes seen in real
    /// files (`preamble_activation`); any other code is unknown, not guessed.
    pub fn activation(&self) -> Option<crate::Activation> {
        match self.final_reaction() {
            Some(r) if r.unknown_long1 & 1 == 1 => r.activation(),
            _ => self.preamble_activation(),
        }
    }

    /// Is reaction `i` the collision added to the one before it? A Fusion lists it as a second reaction of the same precursor.
    pub fn is_supplemental(&self, i: usize) -> bool {
        let mz = |k: usize| self.reactions.get(k).map(|r| r.precursor_mz);
        self.preamble.supplemental_activation() && i > 0 && mz(i) > Some(0.0) && mz(i) == mz(i - 1)
    }

    /// The reactions that isolate a precursor, with their place: not a collision added to the one before.
    pub fn isolations(&self) -> impl DoubleEndedIterator<Item = (usize, &Reaction)> {
        let all = self.reactions.iter().enumerate();
        all.filter(|(i, r)| r.precursor_mz > 0.0 && !self.is_supplemental(*i))
    }

    /// The reaction of the final step: the last one that isolates a precursor.
    pub fn final_reaction(&self) -> Option<&Reaction> {
        self.isolations().next_back().map(|(_, r)| r)
    }

    /// Activation from the preamble alone, for the codes of [`CONFIRMED_ACTIVATION_CODES`]: code 4 on an FTMS scan is CID (collisions in
    /// the ion trap) when the first reaction's `unknown_long1` is 1 and beam-type HCD otherwise (11 in the Fusion and Exploris files that
    /// mix both). Tells the tribrid EThcD events (preamble CID or HCD, two reactions) apart.
    pub fn preamble_activation(&self) -> Option<crate::Activation> {
        if !CONFIRMED_ACTIVATION_CODES.contains(&self.preamble.activation_byte()) {
            return None;
        }
        let act = self.preamble.activation();
        let beam = self.preamble.analyzer() == Some(crate::Analyzer::FTMS)
            && self
                .reactions
                .first()
                .is_some_and(|r| r.unknown_long1 != CID_REACTION_FLAG);
        match act {
            Some(crate::Activation::CID) if beam => Some(crate::Activation::HCD),
            other => other,
        }
    }

    /// Read one scan event.
    ///
    /// For v66 files, `body_primary` is the body size for primary (MS1) scans
    /// and `body_dependent` is the body size for dependent (MS2+) scans.
    /// For uniform-event files these two values are identical.
    /// Pass `(0, 0)` for pre-v66 files (body size is self-describing).
    pub(crate) fn read<R: Read + Seek>(r: &mut BinaryReader<R>, version: u32, sizes: [usize; 3]) -> Result<Self> {
        let [body_primary, body_dependent, body_independent] = sizes;
        if version >= 66 && sizes == [COUNTED_BODY; 3] {
            return Self::read_counted(r, version);
        }
        if version >= 66 && sizes == [DESCRIBED_BODY; 3] {
            let bytes = r.read_bytes(ScanEventPreamble::size_for_version(version))?;
            return Self::read_described(r, ScanEventPreamble { bytes }, true);
        }
        let preamble_size = ScanEventPreamble::size_for_version(version);
        let preamble_bytes = r.read_bytes(preamble_size)?;
        let preamble = ScanEventPreamble { bytes: preamble_bytes };

        if version >= 66 {
            // Select body size: primary (MS1) vs dependent (MS2+).
            // Primary = ms_power <= Ms1 AND not dependent.
            let is_primary =
                preamble.bytes.get(6).copied().unwrap_or(0) <= 1 && preamble.bytes.get(10).copied() != Some(1);
            let body_size = if is_primary {
                body_primary
            } else if preamble.bytes.get(10).copied() != Some(1) {
                body_independent
            } else {
                body_dependent
            };
            // Tribrid instruments (Eclipse, Fusion Lumos) use variable-length events
            // detected when body_primary != body_dependent.  Dependent events on
            // these instruments use a different body layout than QExactive/Exploris.
            let is_tribrid_dep =
                body_primary != body_dependent && !is_primary && preamble.bytes.get(10).copied() == Some(1);
            Self::read_v66(r, preamble, body_size, is_tribrid_dep, 32)
        } else {
            Self::read_described(r, preamble, false)
        }
    }

    /// V66 scan events have a fixed-size body (size determined by the caller
    /// from the stream's address-space: body_size = event_size - preamble_size).
    ///
    /// Two body layouts are in use across instrument families:
    ///
    /// **QExactive / Exploris / uniform-event files** (body_primary == body_dependent):
    ///   body[0..4]:   u32 unknown_long[0] (always 1)
    ///   body[4..8]:   u32 flags (0 for MS1, 0xA0000000 for MS2)
    ///   body[8..64]:  opaque fields (precursor-related for MS2, range aux for MS1)
    ///   body[fc_off..fc_off+16]: FractionCollector (scan window) at body_size-64
    ///
    /// **Tribrid dependent events** (Eclipse, Fusion Lumos; is_tribrid_dep=true):
    ///   body[0..4]:   u32 n_reactions  (0 for MS1, 1 for HCD, 2 for EThcD)
    ///   body[4..]:    n_reactions * 32-byte Reaction records
    ///   body[body_size-88..body_size-72]: FractionCollector (scan window)
    ///
    /// In both cases nparam + coefficients live at body[body_size-64..].
    /// An event of a table whose events grow with the number of reactions (Fusion MSn chains): the body is
    /// `COUNTED_BASE + COUNTED_STEP * n` bytes, `n` being the u32 that opens it, and each reaction takes
    /// `COUNTED_STEP` bytes (the 32-byte record and 24 more).
    fn read_counted<R: Read + Seek>(r: &mut BinaryReader<R>, version: u32) -> Result<Self> {
        let preamble = ScanEventPreamble {
            bytes: r.read_bytes(ScanEventPreamble::size_for_version(version))?,
        };
        let at = r.position();
        let n = r.read_u32()? as usize;
        r.seek_to(at)?;
        Self::read_v66(
            r,
            preamble,
            COUNTED_BASE + COUNTED_STEP * n.min(COUNTED_MAX),
            true,
            COUNTED_STEP,
        )
    }

    /// `stride` is the distance between two reaction records of a tribrid event.
    fn read_v66<R: Read + Seek>(
        r: &mut BinaryReader<R>,
        preamble: ScanEventPreamble,
        body_size: usize,
        is_tribrid_dep: bool,
        stride: usize,
    ) -> Result<Self> {
        let body = r.read_bytes(body_size)?;

        // FractionCollector (scan window) location varies by instrument family:
        //   - Q Exactive / Exploris / Astral (body_size ≥ 136): offset 64
        //   - Orbitrap Elite / Fusion / Fusion Lumos / Velos Pro (body_size=96):
        //     MS1 → offset 8, MS2 → offset 64
        //   - Orbitrap Ascend (body_size=152) MS2 → offset 128
        //   - LTQ ion-trap only files (body_size < 96): offset 8
        // Empirically verified across a 24-file multi-instrument corpus.
        //
        // Strategy: try a small list of candidate offsets in priority order
        // and accept the first that yields a plausible m/z window. This is
        // robust across the observed zoo of body layouts.
        // Tribrid dependent events (Eclipse, Fusion Lumos) store the FractionCollector
        // at body[body_size-88] = body[120] for a 208-byte body.  All other v66
        // instruments use one of the legacy candidate offsets.
        let tribrid_fc = body_size.saturating_sub(88);
        let tribrid_candidates;
        let legacy_candidates;
        let several_candidates;
        // several reactions in slots, in a table where every event has as many: the window follows the last slot and its own count
        let slots = if is_tribrid_dep || preamble.bytes.get(6).is_none_or(|&b| b < 2) {
            0
        } else {
            counted_reactions(&body).len()
        };
        let candidates: &[usize] = if is_tribrid_dep {
            tribrid_candidates = [tribrid_fc, 8usize, 64, 128];
            &tribrid_candidates
        } else if slots > 1 {
            several_candidates = [8 + slots * COUNTED_STEP, 64, 8, 128];
            &several_candidates
        } else {
            legacy_candidates = [64usize, 8, 128, body_size.saturating_sub(80)];
            &legacy_candidates
        };
        let fc_match = candidates.iter().copied().find_map(|off| {
            if off + 16 > body_size {
                return None;
            }
            let low_mz = crate::bytes::read_f64_le(&body, off).ok()?;
            let high_mz = crate::bytes::read_f64_le(&body, off + 8).ok()?;
            // A valid scan window must be finite, monotonic, and within
            // physically realistic m/z bounds (instruments top out well
            // below 1e5 m/z). Accept lo == hi as well because some
            // SIM / tSIM scans use a single-point window.
            if low_mz.is_finite() && high_mz.is_finite() && low_mz >= 0.1 && low_mz <= high_mz && high_mz <= 50_000.0 {
                Some((off, FractionCollector { low_mz, high_mz }))
            } else {
                None
            }
        });
        let (fc_offset, mut fraction_collectors) = match fc_match {
            Some((off, fc)) => (Some(off), vec![fc]),
            None => (None, Vec::new()),
        };

        // The nparam + coefficients block immediately follows the scan-window
        // FractionCollector. On Q Exactive / Exploris / Astral (FC at offset 64)
        // that is offset 80; the legacy `body_size - 64` only coincides with it
        // when body_size == 144 (e.g. Q Exactive), so Exploris (body_size 136)
        // came back with no coefficients and its profile m/z was mis-converted.
        // Use the FC-relative offset for that family; other layouts keep the
        // legacy offset.
        // The parameter count follows the scan window directly in every layout seen (MS1 of the tribrid instruments: window at
        // 8, count at 24); when the count found there is not plausible the legacy offset is used.
        let plausible = |off: usize| {
            off + 4 <= body_size && crate::bytes::read_u32_le(&body, off).is_ok_and(|n| (1..=16).contains(&n))
        };
        let np_off = match fc_offset {
            Some(off) if plausible(off + 16) => off + 16,
            Some(64) => 80,
            _ => body_size.saturating_sub(64),
        };
        let mut coefficients = Vec::new();
        let mut voltages = Vec::new();
        if np_off + 4 <= body_size {
            let nparam_raw = crate::bytes::read_u32_le(&body, np_off)? as usize;
            // Cap nparam at the number of f64s that actually fit in the remaining body.
            // Without this cap, a garbage nparam (e.g. 0xFFFFFFFF from uninitialised
            // bytes) causes billions of loop iterations just to evaluate the guard.
            let max_nparam = (body_size.saturating_sub(np_off + 4)) / 8;
            let nparam = nparam_raw.min(max_nparam);
            for i in 0..nparam {
                let off = np_off + 4 + i * 8;
                coefficients.push(crate::bytes::read_f64_le(&body, off)?);
            }
            // the voltages follow the coefficients, as in an event that gives its own length
            voltages = fixed_voltages(&body, np_off + 4 + nparam * 8);
        }

        // Parse precursor reactions from the v66 body for dependent scans and for
        // non-dependent MS2+ scans (DIA mode). In DIA, MS2 scans are not flagged as
        // dependent but still carry one or more isolation window reactions in the body.
        //
        // Condition: parse reactions when ms_power >= 2 OR the scan is flagged dependent.
        // (MS1 primary scans with ms_power <= 1 and dependent=false are skipped.)
        let is_ms2_plus = preamble.bytes.get(6).copied().unwrap_or(0) >= 2;
        let mut reactions = if (!is_ms2_plus && !preamble.is_dependent()) || body_size < 8 {
            Vec::new()
        } else if is_tribrid_dep {
            // Tribrid dependent events (Eclipse, Fusion Lumos): n_reactions is stored at
            // body[0..4] and each 32-byte Reaction record begins at body[4].
            // The second reaction (if any) is typically a zero-mz supplemental step.
            let np = if body_size >= 4 {
                crate::bytes::read_u32_le(&body, 0)? as usize
            } else {
                0
            };
            let rxn_start = 4usize;
            let max_np = body_size.saturating_sub(rxn_start + 32) / stride;
            if np == 0 || np > max_np.max(1) {
                Vec::new()
            } else {
                let mut rxs = Vec::with_capacity(np);
                for i in 0..np {
                    let off = rxn_start + i * stride;
                    if off + 32 > body_size {
                        break;
                    }
                    let mz = crate::bytes::read_f64_le(&body, off)?;
                    let unk = crate::bytes::read_f64_le(&body, off + 8)?;
                    let energy = crate::bytes::read_f64_le(&body, off + 16)?;
                    let ul1 = crate::bytes::read_u32_le(&body, off + 24)?;
                    let ul2 = crate::bytes::read_u32_le(&body, off + 28)?;
                    if mz.is_finite() && mz >= 0.0 {
                        rxs.push(Reaction {
                            precursor_mz: mz,
                            unknown_double: unk,
                            energy,
                            unknown_long1: ul1,
                            unknown_long2: ul2,
                        });
                    }
                }
                rxs
            }
        } else if fc_offset == Some(64)
            && crate::bytes::read_u32_le(&body, 0)? == 1
            && crate::bytes::read_u32_le(&body, 60)? == 1
        {
            // One 56-byte reaction slot between the reaction count and the
            // scan-window count. The low word of the precursor at offset 4
            // can itself be 1, so trying the offset-8 layout first loses it.
            // Keep malformed values too, for the damage check in implausible.
            let mut slot = BinaryReader::new(std::io::Cursor::new(&body[4..36]));
            vec![Reaction::read(&mut slot)?]
        } else {
            let np = crate::bytes::read_u32_le(&body, 4)? as usize;
            // Sanity check: np must fit within the body minus minimum fixed overhead.
            // Each reaction is 32 bytes; require at least 32 bytes of post-reaction
            // data (FC=16, nparam=4, minimum tail) for the body to be plausible.
            let max_np = body_size.saturating_sub(8 + 32) / 32;
            if np == 0 || np > max_np.max(1) {
                Vec::new()
            } else {
                let mut rxs = Vec::with_capacity(np);
                for i in 0..np {
                    let off = 8 + i * 32;
                    if off + 32 > body_size {
                        break;
                    }
                    let mz = crate::bytes::read_f64_le(&body, off)?;
                    let unk = crate::bytes::read_f64_le(&body, off + 8)?;
                    let energy = crate::bytes::read_f64_le(&body, off + 16)?;
                    let ul1 = crate::bytes::read_u32_le(&body, off + 24)?;
                    let ul2 = crate::bytes::read_u32_le(&body, off + 28)?;
                    // Accept only reactions with plausible m/z values (0 is valid for
                    // MS1 triggers; accept non-negative finite values).
                    if mz.is_finite() && mz >= 0.0 {
                        rxs.push(Reaction {
                            precursor_mz: mz,
                            unknown_double: unk,
                            energy,
                            unknown_long1: ul1,
                            unknown_long2: ul2,
                        });
                    }
                }
                rxs
            }
        };

        // Fixed-size v66 events with several reactions (MSx, mixed HCD+CID) hold
        // the count at body[0] and 56-byte slots from body[4], like the counted
        // tables; the offset-8 parse above reads body[4] (an m/z word) as count.
        if reactions.is_empty() && (is_ms2_plus || preamble.is_dependent()) && !is_tribrid_dep {
            reactions = counted_reactions(&body);
        }

        // Exploris v66 dependent scans store the reaction record starting at
        // body offset 4 (precursor m/z as an f64 at body[4..12]), with no
        // leading count word, so the offset-8 parse above finds nothing. Fall
        // back to that layout when the counted read also yielded no reaction.
        if reactions.is_empty() && (is_ms2_plus || preamble.is_dependent()) && !is_tribrid_dep && body_size >= 36 {
            let mz = crate::bytes::read_f64_le(&body, 4)?;
            if mz.is_finite() && mz > 0.0 && mz < 50_000.0 {
                reactions.push(Reaction {
                    precursor_mz: mz,
                    unknown_double: crate::bytes::read_f64_le(&body, 12)?,
                    energy: crate::bytes::read_f64_le(&body, 20)?,
                    unknown_long1: crate::bytes::read_u32_le(&body, 28)?,
                    unknown_long2: crate::bytes::read_u32_le(&body, 32)?,
                });
            }
        }

        // A TSQ SRM event lists its product ranges after the reaction: 24 zero bytes, a u32 count and `(low, high)` f64 pairs.
        if let Some(ranges) = srm_ranges(&preamble, &reactions, &body) {
            fraction_collectors = ranges;
        }

        Ok(Self {
            preamble,
            reactions,
            fraction_collectors,
            coefficients,
            voltages,
        })
    }

    /// An event that gives its own length: counted reactions, scan windows, coefficients and, last, the voltages the scan was taken at
    /// (source fragmentation, FAIMS compensation), then a closing word. Every table before v66 is made of these; a v66 one (`wide`) pads each
    /// reaction to `COUNTED_STEP` bytes and ends with the counted name of the event. The voltages are skipped: read as two plain words, an event with one
    /// shifted every event after it.
    fn read_described<R: Read + Seek>(
        r: &mut BinaryReader<R>,
        preamble: ScanEventPreamble,
        wide: bool,
    ) -> Result<Self> {
        let np = r.read_u32()?;
        r.check_count(np as u64, 32)?;
        let mut reactions = Vec::new();
        for _ in 0..np {
            reactions.push(Reaction::read(r)?);
            if wide {
                r.skip(COUNTED_STEP - 32)?;
            }
        }
        // The scan windows: one, or several for a SIM event (the LTQ lists each range).
        let n_windows = r.read_u32()?;
        r.check_count(n_windows as u64, 16)?;
        let mut fraction_collectors = Vec::with_capacity(n_windows as usize);
        for _ in 0..n_windows {
            fraction_collectors.push(FractionCollector::read(r)?);
        }
        let nparam = r.read_u32()?;
        r.check_count(nparam as u64, 8)?;
        let mut coefficients = Vec::with_capacity(nparam as usize);
        for _ in 0..nparam {
            coefficients.push(r.read_f64()?);
        }
        let n_voltages = r.read_u32()?;
        r.check_count(n_voltages as u64, 8)?;
        let mut voltages = Vec::with_capacity(n_voltages as usize);
        for _ in 0..n_voltages {
            voltages.push(r.read_f64()?);
        }
        r.skip(4)?;
        if wide {
            // the name of the event (a targeted scan carries its compound's), UTF-16
            let name = r.read_u32()?;
            r.check_count(name as u64, 2)?;
            r.skip(name as usize * 2)?;
        }

        Ok(Self {
            preamble,
            reactions,
            fraction_collectors,
            coefficients,
            voltages,
        })
    }
}

impl Reaction {
    fn read<R: Read + Seek>(r: &mut BinaryReader<R>) -> Result<Self> {
        let precursor_mz = r.read_f64()?;
        let unknown_double = r.read_f64()?;
        let energy = r.read_f64()?;
        let unknown_long1 = r.read_u32()?;
        let unknown_long2 = r.read_u32()?;
        Ok(Self {
            precursor_mz,
            unknown_double,
            energy,
            unknown_long1,
            unknown_long2,
        })
    }
}

impl FractionCollector {
    fn read<R: Read + Seek>(r: &mut BinaryReader<R>) -> Result<Self> {
        let low_mz = r.read_f64()?;
        let high_mz = r.read_f64()?;
        Ok(Self { low_mz, high_mz })
    }
}

#[cfg(test)]
mod pre_v66_tests {
    use super::*;
    use crate::reader::BinaryReader;
    use std::io::Cursor;

    #[test]
    fn a_sim_event_keeps_every_window_and_the_next_event_stays_aligned() {
        let mut bytes = vec![0u8; ScanEventPreamble::size_for_version(64)];
        bytes.extend(0u32.to_le_bytes()); // reactions
        bytes.extend(3u32.to_le_bytes()); // windows
        for (lo, hi) in [(428.0f64, 438.0f64), (646.5, 651.5), (669.5, 684.5)] {
            bytes.extend(lo.to_le_bytes());
            bytes.extend(hi.to_le_bytes());
        }
        bytes.extend(0u32.to_le_bytes()); // coefficients
        bytes.extend([0u8; 8]); // two trailing words
        let end = bytes.len() as u64;
        let mut r = BinaryReader::new(Cursor::new(bytes));
        let e = ScanEvent::read(&mut r, 64, [0, 0, 0]).unwrap();
        let w: Vec<(f64, f64)> = e.fraction_collectors.iter().map(|f| (f.low_mz, f.high_mz)).collect();
        assert_eq!(w, vec![(428.0, 438.0), (646.5, 651.5), (669.5, 684.5)]);
        assert_eq!(r.position(), end);
    }
}

#[cfg(test)]
pub(crate) mod described_tests {
    use super::*;
    use crate::reader::BinaryReader;
    use std::io::Cursor;

    /// The bytes of an event that gives its own length: MS level `power`, one reaction per precursor, one window, `coefficients` zeros and
    /// the voltages; `version` 66 pads the reactions and closes with one more word.
    pub(crate) fn described_event(
        version: u32,
        power: u8,
        precursors: &[f64],
        coefficients: u32,
        voltages: &[f64],
        name: &str,
    ) -> Vec<u8> {
        let mut b = vec![0u8; ScanEventPreamble::size_for_version(version)];
        b[6] = power;
        b.extend((precursors.len() as u32).to_le_bytes());
        for mz in precursors {
            b.extend(mz.to_le_bytes());
            b.extend([0u8; 24]);
            if version >= 66 {
                b.extend([0u8; COUNTED_STEP - 32]);
            }
        }
        b.extend(1u32.to_le_bytes());
        b.extend(150.0f64.to_le_bytes());
        b.extend(900.0f64.to_le_bytes());
        b.extend(coefficients.to_le_bytes());
        b.extend(vec![0u8; coefficients as usize * 8]);
        b.extend((voltages.len() as u32).to_le_bytes());
        for v in voltages {
            b.extend(v.to_le_bytes());
        }
        b.extend([0u8; 4]);
        if version >= 66 {
            b.extend((name.len() as u32).to_le_bytes());
            b.extend(name.encode_utf16().flat_map(u16::to_le_bytes));
        }
        b
    }

    /// An event taken with source fragmentation lists the voltage after its coefficients: the event after it is read where it begins (read as
    /// two plain words, the voltage shifted every later event by 8 bytes).
    #[test]
    fn a_voltage_after_the_coefficients_keeps_the_next_event_aligned() {
        let mut bytes = described_event(64, 1, &[], 7, &[10.0], "");
        bytes.extend(described_event(64, 2, &[321.5], 0, &[10.0], ""));
        let end = bytes.len() as u64;
        let mut r = BinaryReader::new(Cursor::new(bytes));
        let first = ScanEvent::read(&mut r, 64, [0, 0, 0]).unwrap();
        let second = ScanEvent::read(&mut r, 64, [0, 0, 0]).unwrap();
        assert_eq!((first.reactions.len(), first.coefficients.len()), (0, 7));
        assert_eq!(second.preamble.bytes[6], 2);
        assert_eq!(second.reactions[0].precursor_mz, 321.5);
        assert_eq!(second.fraction_collectors[0].high_mz, 900.0);
        assert_eq!(r.position(), end);
    }
}

#[cfg(test)]
mod activation_tests {
    use super::*;
    use crate::{Activation, Analyzer};

    fn event(analyzer: u8, code: u8, flag: u32) -> ScanEvent {
        let mut bytes = vec![0u8; 136];
        bytes[6] = 2;
        bytes[24] = code;
        bytes[40] = analyzer;
        let reaction = Reaction {
            precursor_mz: 243.1,
            unknown_double: 0.0,
            energy: 5.0,
            unknown_long1: flag,
            unknown_long2: 0,
        };
        ScanEvent {
            preamble: ScanEventPreamble { bytes },
            reactions: vec![reaction],
            fraction_collectors: Vec::new(),
            coefficients: Vec::new(),
            voltages: Vec::new(),
        }
    }

    /// The compact table gives back every event as it was pushed: shared preambles, and the reactions, collectors and coefficients of each event in its
    /// own slice of the flat tables, including events with none of them (the memory work on the `.raw` reader changes no event).
    #[test]
    fn the_compact_table_gives_back_every_event_as_pushed() {
        let mut events = Vec::new();
        for i in 0..200u32 {
            let mut e = event((i % 3) as u8, (i % 5) as u8, i);
            e.reactions = (0..i % 4)
                .map(|k| Reaction {
                    precursor_mz: 100.0 + f64::from(i) + f64::from(k) / 7.0,
                    unknown_double: f64::from(k),
                    energy: f64::from(i % 9),
                    unknown_long1: i ^ k,
                    unknown_long2: k,
                })
                .collect();
            e.fraction_collectors = (0..i % 3)
                .map(|k| FractionCollector {
                    low_mz: 50.0 * f64::from(k + 1),
                    high_mz: 50.0 * f64::from(k + 2) + f64::from(i),
                })
                .collect();
            e.coefficients = (0..i % 6).map(|k| f64::from(i) * 1e-3 + f64::from(k)).collect();
            events.push(e);
        }
        let mut table = ScanEventTable::with_capacity(events.len());
        for e in &events {
            table.push(e.clone());
        }
        assert_eq!(table.len(), events.len());
        for (i, e) in events.iter().enumerate() {
            assert_eq!(format!("{:?}", table.get(i).unwrap()), format!("{e:?}"), "event {i}");
        }
        assert!(table.get(events.len()).is_none());
    }

    #[test]
    fn ftms_code_4_is_cid_or_hcd_by_the_reaction_flag() {
        assert_eq!(Analyzer::from_byte(4), Some(Analyzer::FTMS));
        assert_eq!(event(4, 4, 1).activation(), Some(Activation::CID));
        assert_eq!(event(4, 4, 11).activation(), Some(Activation::HCD));
        assert_eq!(event(4, 1, 11).activation(), Some(Activation::HCD));
    }

    #[test]
    fn the_reaction_code_wins_over_the_preamble() {
        // ion trap readout of an HCD reaction (tribrid): the reaction says HCD
        assert_eq!(event(0, 4, 11).activation(), Some(Activation::HCD));
        // a reaction coding PQD (3 << 1 | 1) on a preamble of the collisional family
        assert_eq!(event(0, 4, 7).activation(), Some(Activation::PQD));
        // a reaction coding a type the enumeration does not name: unknown, the preamble does not fill it
        assert_eq!(event(4, 4, 13 << 1 | 1).activation(), None);
    }

    #[test]
    fn without_a_reaction_code_only_confirmed_preamble_codes_count() {
        assert_eq!(event(0, 4, 0).activation(), Some(Activation::CID));
        assert_eq!(event(4, 4, 0).activation(), Some(Activation::HCD));
        assert_eq!(event(4, 1, 0).activation(), Some(Activation::HCD));
        for code in [2u8, 3, 5, 6, 7, 8, 9, 10, 12] {
            assert_eq!(event(4, code, 0).activation(), None, "code {code}");
        }
    }
}

#[cfg(test)]
pub(crate) mod counted_tests {
    use super::*;
    use crate::reader::BinaryReader;
    use std::io::Cursor;

    /// A counted v66 event of MS level `power`: preamble, then the count, one 56-byte slot per precursor, the scan window and one coefficient.
    pub(crate) fn counted_event(precursors: &[f64]) -> Vec<u8> {
        let mut pre = vec![0u8; 136];
        pre[6] = precursors.len() as u8 + 1;
        let mut body = vec![0u8; COUNTED_BASE + COUNTED_STEP * precursors.len()];
        body[0..4].copy_from_slice(&(precursors.len() as u32).to_le_bytes());
        for (i, mz) in precursors.iter().enumerate() {
            let at = 4 + i * COUNTED_STEP;
            body[at..at + 8].copy_from_slice(&mz.to_le_bytes());
            body[at + 16..at + 24].copy_from_slice(&25.0f64.to_le_bytes());
        }
        let fc = body.len() - 88;
        body[fc..fc + 8].copy_from_slice(&50.0f64.to_le_bytes());
        body[fc + 8..fc + 16].copy_from_slice(&340.0f64.to_le_bytes());
        body[fc + 16..fc + 20].copy_from_slice(&1u32.to_le_bytes());
        body[fc + 20..fc + 28].copy_from_slice(&1.5f64.to_le_bytes());
        [pre, body].concat()
    }

    /// A fixed-size MS`power` event: count at body[0], 56-byte slots from body[4].
    fn fixed_event(body_size: usize, power: u8, slots: &[(f64, u32)]) -> Vec<u8> {
        let mut pre = vec![0u8; 136];
        pre[6] = power;
        let mut body = vec![0u8; body_size];
        body[0..4].copy_from_slice(&(slots.len() as u32).to_le_bytes());
        for (i, (mz, flag)) in slots.iter().enumerate() {
            let at = 4 + i * COUNTED_STEP;
            body[at..at + 8].copy_from_slice(&mz.to_le_bytes());
            body[at + 16..at + 24].copy_from_slice(&30.0f64.to_le_bytes());
            body[at + 24..at + 28].copy_from_slice(&flag.to_le_bytes());
        }
        [pre, body].concat()
    }

    fn read_fixed(bytes: Vec<u8>, body_size: usize) -> ScanEvent {
        let mut r = BinaryReader::new(Cursor::new(bytes));
        ScanEvent::read(&mut r, 66, [body_size; 3]).unwrap()
    }

    fn single_window_event(mz: f64) -> ScanEvent {
        let mut bytes = fixed_event(144, 2, &[(mz, 11)]);
        let body = &mut bytes[136..];
        body[12..20].copy_from_slice(&1.4f64.to_le_bytes());
        body[60..64].copy_from_slice(&1u32.to_le_bytes());
        body[64..72].copy_from_slice(&40.0f64.to_le_bytes());
        body[72..80].copy_from_slice(&400.0f64.to_le_bytes());
        read_fixed(bytes, 144)
    }

    #[test]
    fn a_precursor_low_word_of_one_is_not_a_reaction_count() {
        let mz = f64::from_bits(321.0f64.to_bits() + 1);
        let event = single_window_event(mz);
        assert_eq!(event.reactions.len(), 1);
        assert_eq!(event.reactions[0].precursor_mz, mz);
        assert_eq!(event.reactions[0].energy, 30.0);
    }

    #[test]
    fn a_corrupt_single_slot_is_still_flagged() {
        let mut table = ScanEventTable::with_capacity(2);
        table.push(single_window_event(321.0));
        table.push(single_window_event(f64::NAN));
        assert_eq!(table.implausible(57, 66), vec![1]);
    }

    #[test]
    fn a_fixed_msx_event_keeps_its_four_reactions() {
        let slots = [(500.25, 11), (400.5, 11), (300.75, 11), (200.125, 11)];
        let ev = read_fixed(fixed_event(312, 2, &slots), 312);
        let got: Vec<f64> = ev.reactions.iter().map(|x| x.precursor_mz).collect();
        assert_eq!(got, [500.25, 400.5, 300.75, 200.125]);
        assert_eq!(ev.reactions[3].energy, 30.0);
    }

    /// The window, the coefficients and the voltages come after the last slot, wherever that is.
    #[test]
    fn a_fixed_event_of_two_reactions_keeps_what_follows_them() {
        let mut bytes = fixed_event(208, 2, &[(500.25, 9), (500.25, 11)]);
        let body = &mut bytes[136..];
        let mut put = |at: usize, b: &[u8]| body[at..at + b.len()].copy_from_slice(b);
        put(116, &1u32.to_le_bytes());
        put(120, &150.0f64.to_le_bytes());
        put(128, &900.0f64.to_le_bytes());
        put(136, &2u32.to_le_bytes());
        put(140, &7.5f64.to_le_bytes());
        put(148, &8.5f64.to_le_bytes());
        put(156, &1u32.to_le_bytes());
        put(160, &12.0f64.to_le_bytes());
        let ev = read_fixed(bytes, 208);
        let w = &ev.fraction_collectors[0];
        assert_eq!((w.low_mz, w.high_mz), (150.0, 900.0));
        assert_eq!(ev.coefficients, [7.5, 8.5]);
        assert_eq!(ev.voltages, [12.0]);
    }

    #[test]
    fn an_ms_order_the_enum_does_not_name_is_unknown() {
        let with = |b: u8| ScanEventPreamble {
            bytes: [vec![0; 6], vec![b]].concat(),
        };
        // MS1..MS8, «any» (0) and the precursor-ion and neutral-loss orders (negative numbers) are named; MS9 and MS10 are not
        assert!((0..=8).all(|b| !with(b).ms_power_unknown()));
        assert!([9u8, 10].iter().all(|&b| with(b).ms_power_unknown()));
        assert!([253u8, 254, 255]
            .iter()
            .all(|&b| !with(b).ms_power_unknown() && with(b).parent_scan().is_some()));
        assert!(!ScanEventPreamble { bytes: vec![0; 3] }.ms_power_unknown());
    }

    #[test]
    fn a_fixed_event_keeps_hcd_and_cid_reactions() {
        let ev = read_fixed(fixed_event(152, 3, &[(450.5, 11), (350.25, 1)]), 152);
        assert_eq!(ev.reactions.len(), 2);
        assert_eq!(ev.reactions[0].unknown_long1, 11);
        assert_eq!(ev.reactions[1].unknown_long1, CID_REACTION_FLAG);
        assert_eq!(ev.reactions[1].precursor_mz, 350.25);
    }

    #[test]
    fn a_counted_event_gives_every_precursor_of_its_chain() {
        let chain = [317.0, 261.0, 244.0, 200.0, 172.0, 145.0, 112.0];
        let bytes = [counted_event(&[]), counted_event(&chain)].concat();
        let mut r = BinaryReader::new(Cursor::new(bytes));
        let ms1 = ScanEvent::read(&mut r, 66, [COUNTED_BODY; 3]).unwrap();
        assert!(ms1.reactions.is_empty());
        let ms8 = ScanEvent::read(&mut r, 66, [COUNTED_BODY; 3]).unwrap();
        let got: Vec<f64> = ms8.reactions.iter().map(|x| x.precursor_mz).collect();
        assert_eq!(got, chain);
        assert_eq!(ms8.reactions[6].energy, 25.0);
        assert_eq!(
            (ms8.fraction_collectors[0].low_mz, ms8.fraction_collectors[0].high_mz),
            (50.0, 340.0)
        );
        assert_eq!(ms8.coefficients, vec![1.5]);
    }
}

#[cfg(test)]
mod implausible_tests {
    use super::*;

    fn event(bytes: Vec<u8>, precursors: &[f64]) -> ScanEvent {
        ScanEvent {
            preamble: ScanEventPreamble { bytes },
            reactions: precursors
                .iter()
                .map(|&p| Reaction {
                    precursor_mz: p,
                    unknown_double: 0.0,
                    energy: 30.0,
                    unknown_long1: 0,
                    unknown_long2: 0,
                })
                .collect(),
            fraction_collectors: Vec::new(),
            coefficients: Vec::new(),
            voltages: Vec::new(),
        }
    }

    /// A positive, centroid, MS2, full scan, ESI preamble.
    fn sound() -> Vec<u8> {
        let mut b = vec![0u8; 136];
        b[4] = 1;
        b[6] = 2;
        b[11] = 3;
        b
    }

    #[test]
    fn junk_events_are_found_and_the_odd_real_codes_are_not() {
        let mut t = ScanEventTable::with_capacity(5);
        t.push(event(sound(), &[445.12])); // 0 sound
        t.push(event(vec![0xAB; 136], &[])); // 1 junk preamble
        t.push(event(sound(), &[f64::from_bits(0xABAB_ABAB_ABAB_ABAB)])); // 2 junk precursor
        let mut one_code = sound();
        one_code[6] = 9; // MS9 and above: a real order this reader does not name
        t.push(event(one_code, &[])); // 3 one unknown code: not junk
        t.push(event(sound(), &[-3.0])); // 4 negative precursor
        assert_eq!(t.implausible(57, 66), vec![1, 2, 4]);
        // the layouts before 57 put the codes elsewhere: nothing is judged
        assert!(t.implausible(57, 50).is_empty());
    }

    /// 25 in every event of an SRM run is the instrument's default; an energy of its own, or a product scan at 25, stays.
    #[test]
    fn the_default_energy_of_srm_events_is_no_energy() {
        let table = |energies: &[f64], width: f64| {
            let mut t = ScanEventTable::default();
            for &energy in energies {
                t.reactions.push(Reaction {
                    precursor_mz: 300.0,
                    unknown_double: 0.0,
                    energy,
                    unknown_long1: 0,
                    unknown_long2: 0,
                });
                t.collectors.push(FractionCollector {
                    low_mz: 100.0,
                    high_mz: 100.0 + width,
                });
            }
            t
        };
        let after = |mut t: ScanEventTable, srm| -> Vec<f64> {
            t.drop_default_srm_energy(srm);
            t.reactions.iter().map(|r| r.energy).collect()
        };
        assert_eq!(after(table(&[25.0, 25.0], 0.002), false), [0.0, 0.0]);
        assert_eq!(after(table(&[25.0, 25.0], 400.0), true), [0.0, 0.0]);
        assert_eq!(after(table(&[25.0, 25.0], 400.0), false), [25.0, 25.0]);
        assert_eq!(after(table(&[25.0, 18.0], 0.002), true), [25.0, 18.0]);
    }
}

#[cfg(test)]
mod source_tests {
    use super::*;

    fn event(source: u8, dependent: u8) -> ScanEvent {
        let mut bytes = vec![0; 80];
        bytes[10] = dependent;
        bytes[11] = source;
        ScanEvent {
            preamble: ScanEventPreamble { bytes },
            reactions: Vec::new(),
            fraction_collectors: Vec::new(),
            coefficients: Vec::new(),
            voltages: Vec::new(),
        }
    }

    fn table(events: &[(u8, u8)]) -> ScanEventTable {
        let mut t = ScanEventTable::with_capacity(events.len());
        events.iter().for_each(|&(s, d)| t.push(event(s, d)));
        t
    }

    fn sources(t: &ScanEventTable) -> Vec<u8> {
        (0..t.len()).map(|k| t.get(k).unwrap().preamble.bytes[11]).collect()
    }

    /// The survey takes the one source of the method; a dependent scan and a method that names two keep "any".
    #[test]
    fn an_unstated_source_comes_from_the_method_of_one_source() {
        let mut t = table(&[(ANY_SOURCE, 0), (ANY_SOURCE, 1), (3, 0)]);
        assert!(t.source_unstated());
        t.state_source(&table(&[(5, 0), (5, 1)]));
        assert_eq!(sources(&t), [5, ANY_SOURCE, 3]);
        let mut t = table(&[(ANY_SOURCE, 0)]);
        t.state_source(&table(&[(5, 0), (3, 0)]));
        assert_eq!(sources(&t), [ANY_SOURCE]);
    }
}
