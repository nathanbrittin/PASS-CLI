//! The dissociation methods that have a PSI-MS term: (name as the file formats spell it, accession, term name). The mzML writer (`mzmlwrite::activation_from_name`) and
//! the scan table reader (`scantable::precursor_element`) share this one table, so that what the writer can write the reader names back.

/// In the order the reader looks them up: the first whose accession is in the activation wins.
pub const ACTIVATIONS: [(&str, &str, &str); 11] = [
    (
        "HCD",
        "MS:1000422",
        "beam-type collision-induced dissociation",
    ),
    ("CID", "MS:1000133", "collision-induced dissociation"),
    ("ETD", "MS:1000598", "electron transfer dissociation"),
    (
        "NETD",
        "MS:1003247",
        "negative electron transfer dissociation",
    ),
    ("ECD", "MS:1000250", "electron capture dissociation"),
    ("PQD", "MS:1000599", "pulsed q dissociation"),
    ("IRMPD", "MS:1000262", "infrared multiphoton dissociation"),
    ("UVPD", "MS:1003246", "ultraviolet photodissociation"),
    ("MPID", "MS:1000435", "photodissociation"),
    ("SID", "MS:1000136", "surface-induced dissociation"),
    ("LIFT", "MS:1002000", "LIFT"),
];

/// The (accession, term) of the method named `name` (any case, spaces around ignored).
pub fn from_name(name: &str) -> Option<(&'static str, &'static str)> {
    let n = name.trim();
    ACTIVATIONS
        .iter()
        .find(|a| a.0.eq_ignore_ascii_case(n))
        .map(|a| (a.1, a.2))
}
