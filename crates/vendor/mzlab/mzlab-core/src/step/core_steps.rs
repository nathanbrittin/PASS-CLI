//! Descriptors of the steps whose code lives in this crate: `import.raw` (`readers::open`), `convert.mzml` (`readers_mzml::write`) and
//! `index.mzidx` (`upload::index_reader`, or `mzidx::build_mzml_spill` from an mzML). The defaults are literals; a test compares them with the code.

use super::{DataType, Param, Port, RunsIn, Step};

/// The steps owned by `mzlab-core`, in the order of the flagship chain.
pub fn core_steps() -> Vec<Step> {
    vec![import_raw(), convert_mzml(), index_mzidx()]
}

fn import_raw() -> Step {
    Step {
        ins: vec![Port::new("files", DataType::Raw, "Vendor files").many()],
        outs: vec![Port::new("raw", DataType::Raw, "Recognised files").many()],
        runs_in: RunsIn {
            wasm: Some("readers (one module per family)"),
            wasm_ceiling_bytes: None,
            native: true,
        },
        errors: vec!["err.file.notAccepted", "error.memoryBudget"],
        per_item: true,
        ..Step::core(
            "import.raw",
            "Import raw files",
            "Recognises each vendor file set with the reader that accepts it and checks it against the limits of the platform; it changes nothing.",
        )
    }
}

/// The choice of `lock_mass` for a step that reads the files of the makers. No default: a plan without it keeps its parameters.
pub fn lock_mass() -> Param {
    Param::text("lock_mass", "Lock mass correction")
        .doc("off or FILE:off, comma-separated: the m/z as measured, without the lock mass correction of a Waters UNIFI file; empty: corrected")
        .tip("Example: off leaves the correction out of every file.")
        .advanced()
}

fn convert_mzml() -> Step {
    let params = vec![
        Param::choice("peaks", "Peaks", &["file", "profile", "mzlab"])
            .default_str("file")
            .doc("file: the points the file holds (the centroids of the maker where it has them, else the profile, which the next step reduces to peaks and the run reports); profile: the profile points of the file, an error where it has none; mzlab: our own centroids, with parameters estimated on the sample and written in the mzML (MS:1000035)"),
        Param::choice("spectrum", "Spectrum type", &["auto", "centroid", "profile"])
            .default_str("auto")
            .doc("The spectrum-type term of the mzML (MS:1000127 centroid, MS:1000128 profile); the points are not changed. auto: what the reader says, except that sparse data (isolated ion counts, no continuous trace) are written as centroid; centroid / profile: every spectrum as asked. The decision is logged and written in the run of the mzML")
            .tip("Sets the centroid or profile term of the mzML; auto writes sparse ion counts as centroid.")
            .advanced(),
        Param::integer("zlib_level", "Compression level")
            .min(0.0)
            .max(9.0)
            .default_num(2.0)
            .doc("zlib level of the binary arrays, 0 (none) to 9 (smallest)")
            .advanced(),
        Param::boolean("numpress", "MS-Numpress")
            .default_bool(false)
            .doc("Lossy MS-Numpress linear prediction of m/z and short logged float of intensities, smaller files")
            .advanced(),
        Param::boolean("keep_origin", "Keep origin")
            .default_bool(false)
            .doc("Keep the folder, computer and user names the file holds; off: the mzML keeps the file name only")
            .advanced(),
        Param::boolean("dad", "Optical detector")
            .default_bool(false)
            .doc("Also write the UV / PDA matrix of the sample as MS:1000804 spectra (one per instant, wavelengths in nm) after the scans; off: the file is the one written without the option")
            .advanced(),
        // no default: a plan without it resolves to the same parameters (and the same files) as before the option existed
        Param::text("dad_delay", "Detector delay")
            .doc("Move the UV / PDA traces onto the MS clock: auto (the dad delay estimate, 0 with a warning when no UV peak matches the TIC) or signed minutes (MS time = UV time + delay); absent or off: the times as acquired. Written in the run of the mzML (mzLab dad delay)")
            .tip("Moves the UV traces onto the MS clock: auto or minutes; off keeps the times as acquired.")
            .advanced(),
        lock_mass(),
    ];
    Step {
        cv: Some("MS:1000544"),
        ins: vec![Port::new("raw", DataType::Raw, "Vendor file").many()],
        outs: vec![Port::new("mzml", DataType::Mzml, "mzML file").many()],
        params,
        runs_in: RunsIn {
            native: true,
            ..RunsIn::default()
        },
        errors: vec![
            "err.file.notAccepted",
            "error.memoryBudget",
            "err.conv.noProfile",
            "err.conv.mzlabNoProfile",
            "err.conv.dadDelay",
        ],
        per_item: true,
        converts: Some((DataType::Raw, DataType::Mzml)),
        cost: Some(2.0),
        ..Step::core(
            "convert.mzml",
            "Convert to mzML",
            "Writes the spectra of each sample as mzML; the version of this step names the writer.",
        )
    }
}

fn index_mzidx() -> Step {
    Step {
        ins: vec![Port::new("source", DataType::Raw, "Vendor file or mzML")
            .many()
            .accepts(&[DataType::Mzml])],
        outs: vec![Port::new("index", DataType::Mzidx, "Scan index").many()],
        params: vec![Param::integer("budget", "Working memory")
            .min(1.0)
            .default_num(67_108_864.0)
            .unit("bytes")
            .doc("Bytes of peaks held in memory while the index is built; the rest goes to a scratch file and the bytes of the index do not change")
            .noresult()
            .advanced(),
            Param::text("functions", "Waters functions")
            .doc("Your reading of a Waters function, [FILE:]N=lock or [FILE:]N=ms2, comma-separated; empty: the automatic reading")
            .tip("Example: 2=ms2 keeps function 2 as MS2 spectra; 2=lock leaves it out.")
            .advanced(),
            lock_mass()],
        runs_in: RunsIn {
            wasm: Some("engine"),
            wasm_ceiling_bytes: Some(1_708_032),
            native: true,
        },
        errors: vec!["err.file.index", "err.file.notAccepted", "error.memoryBudget"],
        per_item: true,
        converts: Some((DataType::Raw, DataType::Mzidx)),
        cost: Some(1.0),
        ..Step::core(
            "index.mzidx",
            "Build scan index",
            "Reads the scans of each sample once and writes the .mzidx the later steps read in slices.",
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mzidx::DEFAULT_BUDGET;
    use crate::mzmlwrite::{Options, ZLIB_LEVEL};

    #[test]
    fn defaults_are_the_ones_of_the_code() {
        let steps = core_steps();
        let find = |id: &str| steps.iter().find(|s| s.id == id).unwrap();
        let o = Options::default();
        let conv = find("convert.mzml");
        assert_eq!(
            conv.param("zlib_level").unwrap().default_f64(),
            Some(f64::from(o.livello))
        );
        assert_eq!(o.livello, ZLIB_LEVEL);
        assert_eq!(
            conv.param("numpress").unwrap().default,
            Some(crate::json::Value::Bool(o.numpress))
        );
        assert_eq!(
            conv.param("dad").unwrap().default,
            Some(crate::json::Value::Bool(o.dad))
        );
        let idx = find("index.mzidx");
        assert_eq!(
            idx.param("budget").unwrap().default_f64(),
            Some(DEFAULT_BUDGET as f64)
        );
    }

    #[test]
    fn json_is_valid_and_names_every_step() {
        let text = super::super::json::registry_json(&core_steps());
        let v = crate::json::parse(text.as_bytes()).unwrap();
        let ids: Vec<&str> = v
            .arr()
            .iter()
            .map(|s| s.get("id").unwrap().str().unwrap())
            .collect();
        assert_eq!(ids, ["import.raw", "convert.mzml", "index.mzidx"]);
    }
}
