//! The PSI-MS terms of a spectrum that go from an mzML we read to the one we write as cvParams, with the name and the units of the vocabulary the writer declares
//! (a file may carry an older name, which the check of a conversion refuses); the renamed header terms are in `term_today`. The accessions and names are tested against
//! the table of the validator (`mzml_validate`). The tables are texts, one term per line (the digits of the accession, one character, the name): a table of
//! `&str` costs 24 bytes more per term in the `.wasm` module, which is at its size limit.

type Unit = (&'static str, &'static str);

const MINUTE: Unit = ("UO:0000031", "minute");
const SECOND: Unit = ("UO:0000010", "second");

/// The terms of `<scan>` and `<spectrum>` and the dissociation methods. The character is the unit the term takes (`units`), `-` for a number or a text with
/// no unit, `a` for a dissociation method, whose place is `<activation>`.
pub(super) const TERMS: &str = "\
1000927mion injection time
1000616-preset scan configuration
1000800-mass resolving power
1000011-mass resolution
1000803zanalyzer scan offset
1000826telution time
1001581vFAIMS compensation voltage
1002476mion mobility drift time
1002815kinverse reduced ion mobility
1003371vSelexION compensation voltage
1000875vdeclustering potential
1000502tdwell time
1000880sinterchannel delay
1000876vcone voltage
1000877vtube lens voltage
1000015rscan rate
1003057-scan number
1000092-decreasing m/z scan
1000093-increasing m/z scan
1000497-zoom scan
1000747-completion time
1000796-spectrum title
1000797-peak list scans
1000798-peak list raw scans
1000341-precursor ion spectrum
1000326-constant neutral loss spectrum
1000325-constant neutral gain spectrum
1000322-charge inversion mass spectrum
1000583-SRM spectrum
1000581-CRM spectrum
1000789-enhanced multiply charged spectrum
1000790-time-delayed fragmentation spectrum
1000133acollision-induced dissociation
1000422abeam-type collision-induced dissociation
1000598aelectron transfer dissociation
1000250aelectron capture dissociation
1000599apulsed q dissociation
1000262ainfrared multiphoton dissociation
1003246aultraviolet photodissociation
1000435aphotodissociation
1000136asurface-induced dissociation
1002631aelectron-transfer/higher-energy collision dissociation
1002678asupplemental beam-type collision-induced dissociation
1002679asupplemental collision-induced dissociation
1003294aelectron activated dissociation
1001880ain-source collision-induced dissociation
1002472atrap-type collision-induced dissociation
1002481ahigher energy beam-type collision-induced dissociation
1000242ablackbody infrared radiative dissociation
1000282asustained off-resonance irradiation
1000433alow-energy collision-induced dissociation
1003247anegative electron transfer dissociation
1000134aplasma desorption
1000135apost-source decay
1002000aLIFT
1000044adissociation method
1003181acombined dissociation method";

/// A term as the vocabulary has it.
pub(super) struct Known {
    pub(super) name: &'static str,
    kind: u8,
}

impl Known {
    /// A dissociation method: it belongs in `<activation>`.
    pub(super) fn activation(&self) -> bool {
        self.kind == b'a'
    }

    /// The unit `acc` with its name, when the term takes it.
    pub(super) fn unit(&self, acc: &str) -> Option<Unit> {
        let one: Unit = match self.kind {
            b't' if acc == MINUTE.0 => MINUTE,
            b't' | b's' => SECOND,
            b'm' => ("UO:0000028", "millisecond"),
            b'v' => ("UO:0000218", "volt"),
            b'z' => ("MS:1000040", "m/z"),
            b'r' => ("MS:1000807", "Th/s"),
            b'k' => ("MS:1002814", "volt-second per square centimeter"),
            _ => return None,
        };
        Some(one).filter(|u| u.0 == acc)
    }
}

fn find(table: &'static str, acc: &str) -> Option<Known> {
    let digits = acc.strip_prefix("MS:").filter(|d| d.len() == 7)?;
    let line = table.lines().find(|l| l.starts_with(digits))?;
    Some(Known {
        name: line.get(8..)?,
        kind: *line.as_bytes().get(7)?,
    })
}

/// The term `acc` of a spectrum, when it is one the writer passes on.
pub(super) fn known(acc: &str) -> Option<Known> {
    find(TERMS, acc)
}
