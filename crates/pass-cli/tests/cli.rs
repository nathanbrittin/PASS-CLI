//! Runs the `pass-cli` binary with `--config`.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

/// A scratch directory with `out/` for results and an empty `cwd/` that runs
/// must leave untouched.
struct Workspace {
    dir: tempfile::TempDir,
}

impl Workspace {
    fn new() -> Self {
        let dir = tempfile::tempdir().unwrap();
        fs::create_dir(dir.path().join("out")).unwrap();
        fs::create_dir(dir.path().join("cwd")).unwrap();
        Self { dir }
    }

    fn path(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }

    /// Write `run.toml` for `input` with outputs based on `out/<output>`, and
    /// return the standard output of the successful run.
    fn run(&self, input: &Path, output: &str, settings: &str) -> String {
        let config = self.path("run.toml");
        let text = format!(
            "input = {}\noutput = {}\n{settings}",
            quoted(input),
            quoted(&self.path("out").join(output))
        );
        fs::write(&config, text).unwrap();
        self.replay(&config)
    }

    fn replay(&self, config: &Path) -> String {
        let cwd = self.path("cwd");
        let output = Command::new(env!("CARGO_BIN_EXE_pass-cli"))
            .arg("--config")
            .arg(config)
            .current_dir(&cwd)
            .output()
            .unwrap();
        assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
        assert_eq!(
            fs::read_dir(&cwd).unwrap().count(),
            0,
            "the run wrote into the current directory"
        );
        String::from_utf8(output.stdout).unwrap()
    }

    /// Name and content of every result file.
    fn results(&self) -> BTreeMap<String, Vec<u8>> {
        fs::read_dir(self.path("out"))
            .unwrap()
            .map(|entry| {
                let entry = entry.unwrap();
                (
                    entry.file_name().into_string().unwrap(),
                    fs::read(entry.path()).unwrap(),
                )
            })
            .collect()
    }

    fn text(&self, name: &str) -> String {
        fs::read_to_string(self.path("out").join(name)).unwrap()
    }

    fn matrix(&self, name: &str) -> Vec<Vec<f64>> {
        let json: serde_json::Value = serde_json::from_str(&self.text(name)).unwrap();
        serde_json::from_value(json["matrix"].clone()).unwrap()
    }
}

fn quoted(path: &Path) -> String {
    toml::Value::String(path.to_str().unwrap().to_string()).to_string()
}

fn base64(bytes: &[u8]) -> String {
    const ALPHABET: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::new();
    for chunk in bytes.chunks(3) {
        let word = chunk
            .iter()
            .enumerate()
            .fold(0u32, |w, (i, &b)| w | u32::from(b) << (16 - 8 * i));
        for k in 0..4 {
            out.push(if k <= chunk.len() {
                char::from(ALPHABET[(word >> (18 - 6 * k)) as usize & 63])
            } else {
                '='
            });
        }
    }
    out
}

fn binary_array(kind: &str, number_type: &str, bytes: &[u8]) -> String {
    let data = base64(bytes);
    format!(
        r#"<binaryDataArray encodedLength="{}">{number_type}<cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/>{kind}<binary>{data}</binary></binaryDataArray>"#,
        data.len()
    )
}

/// A centroided MS2-only run; each spectrum is a precursor m/z and its peaks.
fn ms2_mzml(spectra: &[(f64, &[(f64, f32)])]) -> String {
    let list: String = spectra
        .iter()
        .enumerate()
        .map(|(i, &(precursor, peaks))| {
            let mz: Vec<u8> = peaks.iter().flat_map(|p| p.0.to_le_bytes()).collect();
            let intensity: Vec<u8> = peaks.iter().flat_map(|p| p.1.to_le_bytes()).collect();
            let mz = binary_array(
                r#"<cvParam cvRef="MS" accession="MS:1000514" name="m/z array" value=""/>"#,
                r#"<cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/>"#,
                &mz,
            );
            let intensity = binary_array(
                r#"<cvParam cvRef="MS" accession="MS:1000515" name="intensity array" value=""/>"#,
                r#"<cvParam cvRef="MS" accession="MS:1000521" name="32-bit float" value=""/>"#,
                &intensity,
            );
            format!(
                r#"<spectrum index="{i}" id="scan={scan}" defaultArrayLength="{length}">
<cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
<cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
<scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{scan}" unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/></scan></scanList>
<precursorList count="1"><precursor><selectedIonList count="1"><selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{precursor}"/></selectedIon></selectedIonList><activation><cvParam cvRef="MS" accession="MS:1000133" name="collision-induced dissociation" value=""/></activation></precursor></precursorList>
<binaryDataArrayList count="2">{mz}{intensity}</binaryDataArrayList>
</spectrum>
"#,
                scan = i + 1,
                length = peaks.len(),
            )
        })
        .collect();
    format!(
        r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
<cvList count="1"><cv id="MS" fullName="PSI-MS" URI="https://purl.obolibrary.org/obo/ms.obo"/></cvList>
<fileDescription><fileContent><cvParam cvRef="MS" accession="MS:1000580" name="MSn spectrum" value=""/></fileContent></fileDescription>
<softwareList count="1"><software id="test" version="1"><cvParam cvRef="MS" accession="MS:1000799" name="custom unreleased software tool" value="test"/></software></softwareList>
<instrumentConfigurationList count="1"><instrumentConfiguration id="instrument"><cvParam cvRef="MS" accession="MS:1000031" name="instrument model" value=""/></instrumentConfiguration></instrumentConfigurationList>
<dataProcessingList count="1"><dataProcessing id="processing"><processingMethod order="0" softwareRef="test"><cvParam cvRef="MS" accession="MS:1000544" name="Conversion to mzML" value=""/></processingMethod></dataProcessing></dataProcessingList>
<run id="run" defaultInstrumentConfigurationRef="instrument">
<spectrumList count="{count}" defaultDataProcessingRef="processing">
{list}</spectrumList>
</run>
</mzML>
"#,
        count = spectra.len()
    )
}

const PEAKS: [(f64, f32); 7] = [
    (80.0, 20.0),
    (120.0, 100.0),
    (165.0, 45.0),
    (210.0, 60.0),
    (260.0, 15.0),
    (305.0, 80.0),
    (390.0, 30.0),
];

#[test]
fn real_run_writes_every_output_and_its_config_replays_it() {
    let work = Workspace::new();
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/small.mzML");
    work.run(
        &input,
        "small.json",
        "ms1_metrics = [\"cosine\"]\nms2_metrics = [\"modified-cosine\"]\nnetwork = true\n[heatmap]\n",
    );

    let first = work.results();
    let mut expected = vec!["small_config.toml".to_string()];
    for (level, metric) in [(1, "cosine"), (2, "modified-cosine")] {
        expected.push(format!("small_ms{level}_spectra.csv"));
        for suffix in [".json", ".png", ".graphml", "_edges.csv"] {
            expected.push(format!("small_ms{level}_{metric}{suffix}"));
        }

        let spectra = work.text(&format!("small_ms{level}_spectra.csv"));
        let kept: Vec<bool> = spectra.lines().skip(1).map(|line| !line.ends_with(",0")).collect();
        let matrix = work.matrix(&format!("small_ms{level}_{metric}.json"));
        assert!(kept.len() > 1);
        assert_eq!(matrix.len(), kept.len());
        for (i, row) in matrix.iter().enumerate() {
            assert_eq!(row.len(), kept.len());
            assert_eq!(row[i], if kept[i] { 1.0 } else { 0.0 }, "diagonal of MS{level} at {i}");
        }
    }
    expected.sort();
    assert_eq!(first.keys().cloned().collect::<Vec<_>>(), expected);

    let config = work.path("out").join("small_config.toml");
    for name in first.keys().filter(|name| *name != "small_config.toml") {
        fs::remove_file(work.path("out").join(name)).unwrap();
    }
    work.replay(&config);
    let second = work.results();
    assert_eq!(second.keys().collect::<Vec<_>>(), first.keys().collect::<Vec<_>>());
    for (name, content) in &first {
        if second[name] != *content {
            let detail = if name.ends_with(".png") {
                pixel_difference(content, &second[name])
            } else {
                String::new()
            };
            panic!("{name} differs after replaying the written config {detail}");
        }
    }
}

/// Where two renderings differ, so a failure on a remote runner is diagnosable.
fn pixel_difference(a: &[u8], b: &[u8]) -> String {
    let decode = |bytes| image::load_from_memory(bytes).unwrap().to_rgb8();
    let (a, b) = (decode(a), decode(b));
    let differing: Vec<_> = a
        .enumerate_pixels()
        .filter(|(x, y, p)| b.get_pixel(*x, *y) != *p)
        .map(|(x, y, p)| (x, y, p.0, b.get_pixel(x, y).0))
        .collect();
    let x = differing.iter().map(|d| d.0);
    let y = differing.iter().map(|d| d.1);
    format!(
        "({} pixels, x {:?}..{:?}, y {:?}..{:?}, first (x, y, before, after): {:?})",
        differing.len(),
        x.clone().min(),
        x.max(),
        y.clone().min(),
        y.max(),
        &differing[..differing.len().min(5)]
    )
}

#[test]
fn ms2_only_run_skips_ms1() {
    let work = Workspace::new();
    let input = work.path("ms2.mzML");
    let other: &[(f64, f32)] = &[(95.0, 100.0), (143.0, 50.0), (222.0, 70.0)];
    fs::write(&input, ms2_mzml(&[(500.0, &PEAKS), (450.0, other), (520.0, &PEAKS)])).unwrap();

    let stdout = work.run(
        &input,
        "only.tsv",
        "network = true\nmask_promiscuous = 1.0\n[heatmap]\nformat = 'svg'\ntrace = 'tic'\nsmoothing = true\n",
    );

    assert!(stdout.contains("No MS1 spectra"), "{stdout}");
    let results = work.results();
    assert!(
        results.keys().all(|name| !name.contains("_ms1_")),
        "{:?}",
        results.keys()
    );
    assert_eq!(work.text("only_ms2_cosine.tsv").lines().count(), 4);
    assert!(results.contains_key("only_ms2_cosine.graphml"));
    assert!(work.text("only_ms2_cosine.svg").contains("data:image/png;base64,"));
}

#[test]
fn identical_spectra_score_one() {
    let work = Workspace::new();
    let input = work.path("twins.mzML");
    fs::write(&input, ms2_mzml(&[(500.0, &PEAKS), (500.0, &PEAKS)])).unwrap();
    let metrics = [
        "cosine",
        "weighted-cosine",
        "entropy",
        "bray-curtis",
        "modified-cosine",
        "modified-weighted-cosine",
        "modified-entropy",
        "modified-bray-curtis",
    ];

    let list = metrics.map(|m| format!("'{m}'")).join(", ");
    work.run(
        &input,
        "twins.json",
        &format!("ms2_metrics = [{list}]\nnetwork = true\n"),
    );

    for metric in metrics {
        let matrix = work.matrix(&format!("twins_ms2_{metric}.json"));
        assert_eq!(matrix, [[1.0, 1.0], [1.0, 1.0]], "{metric}");
        // The pair shares all 7 peaks, so it is one network edge.
        assert_eq!(
            work.text(&format!("twins_ms2_{metric}_edges.csv")).lines().count(),
            2,
            "{metric}"
        );
    }
}
