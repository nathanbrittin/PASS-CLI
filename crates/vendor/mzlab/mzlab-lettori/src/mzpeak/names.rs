//! Names of the few controlled terms the reader writes from a CURIE alone (the file gives a CURIE for representation, type, activation and the like, never the name).
//! Any other CURIE is written with its own text as the name.

const TERMS: &[(&str, &str)] = &[
    ("MS:1000127", "centroid spectrum"),
    ("MS:1000128", "profile spectrum"),
    ("MS:1000579", "MS1 spectrum"),
    ("MS:1000580", "MSn spectrum"),
    ("MS:1000129", "negative scan"),
    ("MS:1000130", "positive scan"),
    ("MS:1000133", "collision-induced dissociation"),
    ("MS:1000422", "beam-type collision-induced dissociation"),
    ("MS:1000598", "electron transfer dissociation"),
    ("MS:1000250", "electron capture dissociation"),
    ("MS:1000262", "infrared multiphoton dissociation"),
    ("MS:1000435", "photodissociation"),
    (
        "MS:1002631",
        "electron-transfer/higher-energy collision dissociation",
    ),
    ("MS:1000599", "pulsed q dissociation"),
    ("MS:1003246", "ultraviolet photodissociation"),
    ("MS:1003294", "electron activated dissociation"),
    ("MS:1000582", "SIM spectrum"),
    ("MS:1000583", "SRM spectrum"),
    ("MS:1000804", "electromagnetic radiation spectrum"),
    ("MS:1000927", "ion injection time"),
    ("MS:1000616", "preset scan configuration"),
    ("MS:1000525", "spectrum representation"),
    ("MS:1000559", "spectrum type"),
    ("MS:1000511", "ms level"),
    ("MS:1000528", "lowest observed m/z"),
    ("MS:1000527", "highest observed m/z"),
    ("MS:1000504", "base peak m/z"),
    ("MS:1000505", "base peak intensity"),
    ("MS:1000285", "total ion current"),
    ("MS:1000016", "scan start time"),
    ("MS:1000512", "filter string"),
    ("MS:1000514", "m/z array"),
    ("MS:1000515", "intensity array"),
    ("MS:1000516", "charge array"),
    ("MS:1000517", "signal to noise array"),
    ("MS:1000595", "time array"),
    ("MS:1000617", "wavelength array"),
    ("MS:1002530", "baseline array"),
    ("MS:1002529", "resolution array"),
    ("MS:1002893", "ion mobility array"),
    ("MS:1003007", "raw ion mobility array"),
    ("MS:1002816", "mean ion mobility array"),
    ("MS:1003008", "raw inverse reduced ion mobility array"),
    ("MS:1003006", "mean inverse reduced ion mobility array"),
    ("MS:1003153", "raw ion mobility drift time array"),
    ("MS:1002477", "mean ion mobility drift time array"),
    ("MS:1003154", "deconvoluted ion mobility array"),
    (
        "MS:1003155",
        "deconvoluted inverse reduced ion mobility array",
    ),
    ("MS:1003156", "deconvoluted ion mobility drift time array"),
    ("MS:1002815", "inverse reduced ion mobility"),
    ("MS:1002476", "ion mobility drift time"),
    ("MS:1001581", "FAIMS compensation voltage"),
    ("MS:1000521", "32-bit float"),
    ("MS:1000523", "64-bit float"),
    ("MS:1000519", "32-bit integer"),
    ("MS:1000522", "64-bit integer"),
    ("MS:1000576", "no compression"),
    ("MS:1000235", "total ion current chromatogram"),
    ("MS:1000627", "selected ion current chromatogram"),
    ("MS:1001472", "selected ion monitoring chromatogram"),
    ("MS:1001473", "selected reaction monitoring chromatogram"),
    ("MS:1000628", "basepeak chromatogram"),
    ("MS:1000812", "absorption chromatogram"),
    ("MS:1000813", "emission chromatogram"),
    ("UO:0000031", "minute"),
    ("UO:0000010", "second"),
    ("UO:0000221", "dalton"),
    ("UO:0000266", "electronvolt"),
    ("UO:0000028", "millisecond"),
    ("UO:0000218", "volt"),
    ("MS:1000040", "m/z"),
    ("MS:1000131", "number of detector counts"),
    ("MS:1000132", "percent of base peak"),
    ("MS:1000814", "counts per second"),
    ("MS:1000138", "normalized collision energy"),
    ("MS:1000043", "intensity unit"),
    ("MS:1002814", "volt-second per square centimeter"),
];

/// The name of `curie`, or the CURIE itself.
pub fn name(curie: &str) -> &str {
    TERMS
        .iter()
        .find(|(a, _)| *a == curie)
        .map_or(curie, |(_, n)| n)
}

/// The cvRef (prefix) of a CURIE.
pub fn cv_ref(curie: &str) -> &str {
    curie.split(':').next().unwrap_or("MS")
}
