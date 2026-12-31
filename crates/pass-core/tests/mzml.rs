use flate2::{write::GzEncoder, Compression};
use mzdata::spectrum::{bindata::BinaryCompressionType, ArrayType, BinaryDataArrayType, DataArray};
use pass_core::{
    features::find,
    input::{read_peaks, read_run, ReadStats},
    preprocess::load_with_raw,
    Error, Params, RawSpectrum,
};
use std::{
    fs,
    io::{Cursor, Write},
    path::PathBuf,
};

const ZLIB: &str = "MS:1000574";
const UNCOMPRESSED: &str = "MS:1000576";
const NUMPRESS_LINEAR_ZLIB: &str = "MS:1002746";
const NUMPRESS_SLOF_ZLIB: &str = "MS:1002748";
const MZ: &str = "MS:1000514";
const INTENSITY: &str = "MS:1000515";
const F64: &str = "MS:1000523";
const F32: &str = "MS:1000521";

fn data_file(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data")
        .join(name)
}

fn read(bytes: &[u8]) -> pass_core::Result<(ReadStats, Vec<RawSpectrum>)> {
    let mut spectra = Vec::new();
    let stats = read_peaks(Cursor::new(bytes), &mut |s| spectra.push(s))?;
    Ok((stats, spectra))
}

fn format_message(bytes: &[u8]) -> String {
    match read(bytes) {
        Err(Error::Format(message)) => message,
        other => panic!("expected a format error, got {:?}", other.map(|(stats, _)| stats)),
    }
}

/// Base64 text of `bytes` after `codec`, produced by mzdata's own encoder.
fn encode(bytes: Vec<u8>, dtype: BinaryDataArrayType, codec: BinaryCompressionType) -> String {
    let mut array = DataArray::wrap(&ArrayType::MZArray, dtype, bytes);
    array.store_compressed(codec).unwrap();
    String::from_utf8(array.data().to_vec()).unwrap()
}

fn f64_bytes(values: &[f64]) -> Vec<u8> {
    values.iter().flat_map(|v| v.to_le_bytes()).collect()
}

fn f32_bytes(values: &[f32]) -> Vec<u8> {
    values.iter().flat_map(|v| v.to_le_bytes()).collect()
}

fn cv(accession: &str, name: &str, value: &str) -> String {
    format!(r#"<cvParam cvRef="MS" accession="{accession}" name="{name}" value="{value}"/>"#)
}

fn array(kind: &str, dtype: &str, compression: &str, payload: &str) -> String {
    format!(
        r#"<binaryDataArray encodedLength="{}">{}{}{}<binary>{payload}</binary></binaryDataArray>"#,
        payload.len(),
        cv(dtype, "type", ""),
        cv(compression, "compression", ""),
        cv(kind, "array", ""),
    )
}

/// zlib-compressed 64-bit m/z and 32-bit intensity arrays.
fn peaks(mz: &[f64], intensity: &[f32]) -> String {
    let zlib = BinaryCompressionType::Zlib;
    let mz = encode(f64_bytes(mz), BinaryDataArrayType::Float64, zlib);
    let intensity = encode(f32_bytes(intensity), BinaryDataArrayType::Float32, zlib);
    array(MZ, F64, ZLIB, &mz) + &array(INTENSITY, F32, ZLIB, &intensity)
}

fn spectrum(id: &str, level: u8, extra: &str, arrays: &str) -> String {
    format!(
        r#"<spectrum index="0" id="{id}" defaultArrayLength="0">{}{extra}<binaryDataArrayList count="2">{arrays}</binaryDataArrayList></spectrum>"#,
        cv("MS:1000511", "ms level", &level.to_string())
    )
}

fn document_with(groups: &str, count: usize, spectra: &[String]) -> String {
    format!(
        r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
{groups}
<run id="run">
<spectrumList count="{count}">
{}
</spectrumList>
</run>
</mzML>
"#,
        spectra.join("\n")
    )
}

fn document(spectra: &[String]) -> String {
    document_with("", spectra.len(), spectra)
}

/// A one-spectrum document whose two binary arrays are given verbatim.
fn with_arrays(arrays: &str) -> String {
    document(&[spectrum("scan=1", 1, "", arrays)])
}

fn gzip(bytes: &[u8]) -> Vec<u8> {
    let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
    encoder.write_all(bytes).unwrap();
    encoder.finish().unwrap()
}

#[test]
fn reads_every_spectrum_of_the_reference_files() {
    for (name, count) in [
        ("190509_Ova_native_25ngul_R.mzML", 194),
        ("BSA1.mzML", 1684),
        ("FeatureFinderCentroided_1_input.mzML", 112),
        ("FeatureFinderMetaboIdent_1_input.mzML", 380),
        ("Metabolomics_1.mzML", 1052),
        ("Metabolomics_1_aligned.mzML", 1052),
        ("Metabolomics_2.mzML", 963),
        ("Metabolomics_2_aligned.mzML", 963),
        ("peakpicker_tutorial_1_baseline_filtered.mzML", 1),
        ("PeakPickerHiRes_input.mzML", 5),
        ("PrecursorPurity_input.mzML", 7),
        ("small.mzML", 236),
    ] {
        let file = fs::File::open(data_file(name)).unwrap();
        let mut seen = 0;
        let mut previous = None;
        let stats = read_peaks(file, &mut |s| {
            seen += 1;
            assert!(previous < Some(s.index), "{name}: out of file order");
            previous = Some(s.index);
            assert!(matches!(s.ms_level, 1 | 2), "{name}");
            assert!(!s.mz.is_empty(), "{name}");
            assert_eq!(s.mz.len(), s.intensity.len(), "{name}");
            assert!(s.mz.is_sorted(), "{name}");
        })
        .unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(stats.spectra + stats.empty + stats.other_level, count, "{name}");
        assert_eq!(stats.spectra, seen, "{name}");
    }
}

#[test]
fn reads_known_values_and_precursor_fields() {
    let groups = format!(
        r#"<referenceableParamGroupList count="2">
<referenceableParamGroup id="ms2">{}{}{}</referenceableParamGroup>
<referenceableParamGroup id="mzArray">{}{}{}</referenceableParamGroup>
</referenceableParamGroupList>"#,
        cv("MS:1000511", "ms level", "2"),
        cv("MS:1000127", "centroid spectrum", ""),
        cv("MS:1000285", "total ion current", "1234.5"),
        cv(F64, "64-bit float", ""),
        cv(ZLIB, "zlib compression", ""),
        cv(MZ, "m/z array", ""),
    );
    let minutes = r#"<scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="1.5" unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/></scan></scanList>"#;
    let seconds = r#"<scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="30" unitCvRef="UO" unitAccession="UO:0000010" unitName="second"/></scan></scanList>"#;
    let isolation = format!(
        "<isolationWindow>{}</isolationWindow>",
        cv("MS:1000827", "isolation window target m/z", "445.3")
    );
    let selected = format!(
        r#"<precursorList count="1"><precursor>{isolation}<selectedIonList count="1"><selectedIon>{}{}</selectedIon></selectedIonList></precursor></precursorList>"#,
        cv("MS:1000744", "selected ion m/z", "445.12"),
        cv("MS:1000041", "charge state", "2"),
    );
    let target_only = format!(r#"<precursorList count="1"><precursor>{isolation}</precursor></precursorList>"#);

    let mz = encode(
        f64_bytes(&[100.000_001, 200.5]),
        BinaryDataArrayType::Float64,
        BinaryCompressionType::Zlib,
    );
    let intensity = encode(
        f32_bytes(&[10.0, 30.0]),
        BinaryDataArrayType::Float32,
        BinaryCompressionType::Zlib,
    );
    let first = format!(
        r#"<spectrum index="0" id="controllerType=0 controllerNumber=1 scan=19" defaultArrayLength="2"><referenceableParamGroupRef ref="ms2"/>{minutes}{selected}<binaryDataArrayList count="2"><binaryDataArray encodedLength="{}"><referenceableParamGroupRef ref="mzArray"/><binary>{mz}</binary></binaryDataArray>{}</binaryDataArrayList></spectrum>"#,
        mz.len(),
        array(INTENSITY, F32, ZLIB, &intensity),
    );

    // Uncompressed 32-bit m/z with 64-bit intensity.
    let plain = BinaryCompressionType::NoCompression;
    let plain_arrays = array(
        MZ,
        F32,
        UNCOMPRESSED,
        &encode(f32_bytes(&[150.25, 250.5]), BinaryDataArrayType::Float32, plain),
    ) + &array(
        INTENSITY,
        F64,
        UNCOMPRESSED,
        &encode(f64_bytes(&[4.0, 6.0]), BinaryDataArrayType::Float64, plain),
    );
    let second = spectrum(
        "index=7",
        2,
        &format!("{}{seconds}{target_only}", cv("MS:1000128", "profile spectrum", "")),
        &plain_arrays,
    );

    let xml = document_with(&groups, 2, &[first, second]);
    let (stats, spectra) = read(xml.as_bytes()).unwrap();
    assert_eq!(stats.spectra, 2);

    let a = &spectra[0];
    assert_eq!((a.index, a.scan, a.ms_level, a.profile), (0, 19, 2, false));
    assert_eq!(a.rt_s, 90.0);
    assert_eq!((a.precursor_mz, a.charge), (445.12, 2));
    assert_eq!((a.tic, a.bpi), (1234.5, 30.0));
    assert_eq!(a.mz, [100.000_001, 200.5]);
    assert_eq!(a.intensity, [10.0, 30.0]);

    let b = &spectra[1];
    assert_eq!((b.index, b.scan, b.profile), (1, 2, true));
    assert_eq!(b.rt_s, 30.0);
    assert_eq!((b.precursor_mz, b.charge), (445.3, 0));
    assert_eq!((b.tic, b.bpi), (10.0, 6.0));
    assert_eq!(b.mz, [150.25, 250.5]);
    assert_eq!(b.intensity, [4.0, 6.0]);
}

#[test]
fn reads_gzip_input() {
    let xml = document(&[spectrum("scan=5", 1, "", &peaks(&[100.0, 200.0], &[1.0, 2.0]))]);
    let (stats, spectra) = read(&gzip(xml.as_bytes())).unwrap();
    assert_eq!(stats.spectra, 1);
    assert_eq!(spectra[0].scan, 5);
    assert_eq!(spectra[0].mz, [100.0, 200.0]);
}

#[test]
fn reads_numpress_arrays() {
    let mz = [100.0, 200.25, 300.5];
    let intensity = [10.0f32, 2000.0, 35.0];
    let arrays = array(
        MZ,
        F64,
        NUMPRESS_LINEAR_ZLIB,
        &encode(
            f64_bytes(&mz),
            BinaryDataArrayType::Float64,
            BinaryCompressionType::NumpressLinearZlib,
        ),
    ) + &array(
        INTENSITY,
        F32,
        NUMPRESS_SLOF_ZLIB,
        &encode(
            f32_bytes(&intensity),
            BinaryDataArrayType::Float32,
            BinaryCompressionType::NumpressSLOFZlib,
        ),
    );
    let (_, spectra) = read(with_arrays(&arrays).as_bytes()).unwrap();
    assert_eq!(spectra[0].mz.len(), 3);
    assert_eq!(spectra[0].intensity.len(), 3);
    for (got, want) in spectra[0].mz.iter().zip(mz) {
        assert!((got - want).abs() < 1e-4, "{got} {want}");
    }
    for (got, want) in spectra[0].intensity.iter().zip(intensity) {
        assert!((got / want - 1.0).abs() < 1e-3, "{got} {want}");
    }
}

#[test]
fn sorts_peaks_and_counts_skipped_spectra() {
    let xml = document(&[
        spectrum("scan=1", 1, "", &peaks(&[300.0, 100.0], &[3.0, 1.0])),
        spectrum("scan=2", 1, "", &peaks(&[], &[])),
        spectrum("scan=3", 3, "", &peaks(&[100.0], &[1.0])),
        spectrum("scan=4", 2, "", &peaks(&[100.0], &[1.0])),
    ]);
    let (stats, spectra) = read(xml.as_bytes()).unwrap();
    assert_eq!(
        stats,
        ReadStats {
            spectra: 2,
            empty: 1,
            other_level: 1
        }
    );
    assert_eq!(spectra[0].mz, [100.0, 300.0]);
    assert_eq!(spectra[0].intensity, [1.0, 3.0]);
    assert_eq!(spectra[1].index, 3);
}

#[test]
fn accepts_an_empty_spectrum_list() {
    let (stats, _) = read(document(&[]).as_bytes()).unwrap();
    assert_eq!(stats, ReadStats::default());
}

#[test]
fn rejects_truncated_input() {
    let bsa = fs::read(data_file("BSA1.mzML")).unwrap();
    format_message(&bsa[..3_000_000]);

    let xml = document(&[spectrum("scan=1", 1, "", &peaks(&[100.0], &[1.0]))]);
    for end in ["</mzML>", "</spectrumList>", "</spectrum>", "</binary>", "<run"] {
        let cut = xml.find(end).unwrap();
        format_message(&xml.as_bytes()[..cut]);
    }

    let compressed = gzip(xml.as_bytes());
    format_message(&compressed[..compressed.len() - 4]);
    format_message(&compressed[..compressed.len() / 2]);
}

#[test]
fn a_cut_mzml_gives_back_only_whole_spectra() {
    let spectra = [
        spectrum("scan=1", 1, "", &peaks(&[100.0, 200.0], &[1.0, 2.0])),
        spectrum("scan=2", 1, "", &peaks(&[110.0, 210.0], &[3.0, 4.0])),
        spectrum("scan=3", 1, "", &peaks(&[120.0, 220.0], &[5.0, 6.0])),
    ];
    let xml = document(&spectra);
    let partly = |bytes: &[u8]| {
        let mut read = Vec::new();
        let info = read_run(Cursor::new(bytes), true, &mut |s| {
            read.push(format!("{s:?}"));
            Ok(())
        });
        info.map(|info| (read, info.cut.is_some()))
    };
    let (whole, _) = partly(xml.as_bytes()).unwrap();
    for (file, step) in [(xml.clone().into_bytes(), 1), (gzip(xml.as_bytes()), 1)] {
        let mut recovered = 0;
        for end in (0..file.len()).step_by(step) {
            if let Ok((read, cut)) = partly(&file[..end]) {
                assert_eq!(read[..], whole[..read.len()], "cut at {end}");
                assert!(cut || read.len() == whole.len(), "cut at {end}");
                recovered = recovered.max(read.len());
            }
        }
        assert_eq!(recovered, 3);
    }
}

#[test]
fn rejects_a_wrong_spectrum_count() {
    let one = spectrum("scan=1", 1, "", &peaks(&[100.0], &[1.0]));
    for declared in [0, 2] {
        let xml = document_with("", declared, std::slice::from_ref(&one));
        assert!(format_message(xml.as_bytes()).contains("spectrum list declares"));
    }
}

#[test]
fn rejects_corrupt_binary_arrays() {
    let zlib = BinaryCompressionType::Zlib;
    let mz = encode(
        f64_bytes(&[100.0, 200.0, 300.0, 400.0]),
        BinaryDataArrayType::Float64,
        zlib,
    );
    let intensity = array(
        INTENSITY,
        F32,
        ZLIB,
        &encode(f32_bytes(&[1.0; 4]), BinaryDataArrayType::Float32, zlib),
    );
    let not_zlib = encode(
        f64_bytes(&[100.0, 200.0, 300.0, 400.0]),
        BinaryDataArrayType::Float64,
        BinaryCompressionType::NoCompression,
    );
    let broken = [
        // Truncated zlib stream.
        array(MZ, F64, ZLIB, &mz[..mz.len() - 8]),
        // Not zlib at all.
        array(MZ, F64, ZLIB, &not_zlib),
        // Not base64.
        array(MZ, F64, ZLIB, "!!!not base64!!!"),
        // Unknown compression term.
        array(MZ, F64, "MS:9999999", &mz),
        // Numpress payload shorter than its header.
        array(MZ, F64, "MS:1002312", "AAAA"),
        // Byte count that is not a whole number of values.
        array(MZ, F64, UNCOMPRESSED, "AAAA"),
    ];
    for bad in broken {
        format_message(with_arrays(&(bad + &intensity)).as_bytes());
    }
}

#[test]
fn rejects_inconsistent_or_non_finite_peaks() {
    let unequal = with_arrays(&peaks(&[100.0, 200.0], &[1.0]));
    assert!(format_message(unequal.as_bytes()).contains("2 m/z values but 1 intensities"));
    let nan = with_arrays(&peaks(&[100.0, f64::NAN], &[1.0, 2.0]));
    assert!(format_message(nan.as_bytes()).contains("finite"));
}

#[test]
fn rejects_input_that_is_not_mzml() {
    for input in [
        &b""[..],
        b"scan,mz,intensity\n1,100,5\n",
        b"<?xml version=\"1.0\"?><html><body></body></html>",
        b"\x00\x01\x02\x03",
        &gzip(b"plain text"),
    ] {
        format_message(input);
    }
    assert!(format_message(b"<?xml version=\"1.0\"?><html></html>").contains("not recognised"));
}

/// A spectrum with a scan start time in minutes and a polarity term.
fn timed(scan: u32, level: u8, minutes: f32, polarity: &str, extra: &str, arrays: &str) -> String {
    let time = format!(
        r#"<scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{minutes}" unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/></scan></scanList>"#
    );
    let polarity = match polarity {
        "+" => cv("MS:1000130", "positive scan", ""),
        "-" => cv("MS:1000129", "negative scan", ""),
        _ => String::new(),
    };
    spectrum(
        &format!("scan={scan}"),
        level,
        &format!("{polarity}{time}{extra}"),
        arrays,
    )
}

/// Positive MS1 and MS2, negative MS1, MS1 without peaks, MS3, MS2 without peaks.
fn mixed_run() -> String {
    let precursor = format!(
        r#"<precursorList count="1"><precursor><selectedIonList count="1"><selectedIon>{}</selectedIon></selectedIonList></precursor></precursorList>"#,
        cv("MS:1000744", "selected ion m/z", "200.0"),
    );
    let instrument = format!(
        r#"<instrumentConfigurationList count="1"><instrumentConfiguration id="IC1">{}{}</instrumentConfiguration></instrumentConfigurationList>"#,
        cv("MS:1001911", "Q Exactive", ""),
        cv("MS:1000529", "instrument serial number", "123"),
    );
    let none = peaks(&[], &[]);
    document_with(
        &instrument,
        6,
        &[
            timed(1, 1, 1.0, "+", "", &peaks(&[100.0, 100.004, 200.0], &[10.0, 5.0, 7.0])),
            timed(2, 2, 1.5, "+", &precursor, &peaks(&[50.0], &[1.0])),
            timed(3, 1, 2.0, "-", "", &peaks(&[100.0], &[3.0])),
            timed(4, 1, 3.0, "+", "", &none),
            timed(5, 3, 3.5, "+", "", &peaks(&[60.0], &[1.0])),
            timed(6, 2, 4.0, "+", &precursor, &none),
        ],
    )
}

#[test]
fn reads_polarity_and_keeps_every_spectrum_unprocessed() {
    let xml = mixed_run();
    let (_, spectra) = read(xml.as_bytes()).unwrap();
    let polarities: Vec<i8> = spectra.iter().map(|s| s.polarity).collect();
    assert_eq!(polarities, [1, 1, -1]);

    let params = Params::default();
    let (dataset, raw) = load_with_raw(Cursor::new(xml.as_bytes()), None::<Cursor<&[u8]>>, &params).unwrap();
    assert_eq!(dataset.ms1.meta.iter().map(|m| m.polarity).collect::<Vec<_>>(), [1, -1]);
    assert!(dataset.warnings.iter().any(|w| w.contains("positive and negative")));

    let scans = raw.scans();
    assert_eq!(scans.level, [1, 2, 1, 1, 2]);
    assert_eq!(scans.scan, [1, 2, 3, 4, 6]);
    assert_eq!(scans.rt, [1.0, 1.5, 2.0, 3.0, 4.0]);
    assert_eq!(scans.polarity, [1, 1, -1, 1, 1]);
    assert_eq!(scans.peaks, [3, 1, 1, 0, 0]);
    assert_eq!(scans.parent, [-1, 0, -1, -1, 3]);
    assert_eq!(scans.precursor_mz, [0.0, 200.0, 0.0, 0.0, 200.0]);
    assert_eq!(scans.tic, [22.0, 1.0, 3.0, 0.0, 0.0]);
    assert_eq!(scans.bpi, [10.0, 1.0, 3.0, 0.0, 0.0]);
    assert_eq!(scans.bpmz, [100.0, 50.0, 100.0, 0.0, 0.0]);
    // Peaks closer than the tolerance are not merged here.
    assert_eq!(raw.peaks(0).0, [100.0, 100.004, 200.0]);
    assert_eq!(raw.peaks(0).1, [10.0, 5.0, 7.0]);
    assert!(raw.peaks(3).0.is_empty());
    assert_eq!(raw.indices_with_peaks(2), [1]);

    let summary = raw.summary();
    assert_eq!((summary.spectra, summary.ms1, summary.ms2), (5, 3, 2));
    assert_eq!((summary.rt_min, summary.rt_max), (1.0, 4.0));
    assert_eq!((summary.mz_min, summary.mz_max), (50.0, 200.0));
    assert_eq!(summary.polarity, "mixed");
    assert_eq!(summary.instrument.as_deref(), Some("Q Exactive"));
    assert!(!summary.profile && !summary.compressed);

    let (_, zipped) = load_with_raw(Cursor::new(gzip(xml.as_bytes())), None::<Cursor<&[u8]>>, &params).unwrap();
    assert!(zipped.summary().compressed);
}

#[test]
fn extracts_ion_chromatograms_from_raw_ms1_peaks() {
    let xml = mixed_run();
    let (_, raw) = load_with_raw(Cursor::new(xml.as_bytes()), None::<Cursor<&[u8]>>, &Params::default()).unwrap();

    let all = raw.xic(100.0, 0.01, 0.0, 0).unwrap();
    assert_eq!(all.index, [0, 2, 3]);
    assert_eq!(all.rt, [1.0, 2.0, 3.0]);
    assert_eq!(all.intensity, [15.0, 3.0, 0.0]);

    let positive = raw.xic(100.0, 0.001, 0.0, 1).unwrap();
    assert_eq!(positive.index, [0, 3]);
    assert_eq!(positive.intensity, [10.0, 0.0]);

    // 50 ppm of 100 is 0.005, wider than the 0.001 Da given.
    let negative = raw.xic(100.0, 0.001, 50.0, -1).unwrap();
    assert_eq!(negative.index, [2]);
    assert_eq!(negative.intensity, [3.0]);
    assert_eq!(raw.xic(100.0, 0.001, 50.0, 1).unwrap().intensity, [15.0, 0.0]);

    assert!(raw.xic(0.0, 0.01, 0.0, 0).is_err());
}

#[test]
fn reads_isolation_windows_and_detects_ion_traps() {
    let instrument = format!(
        r#"<instrumentConfigurationList count="1"><instrumentConfiguration id="IC1"><componentList count="1"><analyzer order="1">{}</analyzer></componentList></instrumentConfiguration></instrumentConfigurationList>"#,
        cv("MS:1000291", "linear ion trap", ""),
    );
    let precursor = format!(
        r#"<precursorList count="1"><precursor><isolationWindow>{}{}{}</isolationWindow><selectedIonList count="1"><selectedIon>{}</selectedIon></selectedIonList></precursor></precursorList>"#,
        cv("MS:1000827", "isolation window target m/z", "200"),
        cv("MS:1000828", "isolation window lower offset", "1"),
        cv("MS:1000829", "isolation window upper offset", "1"),
        cv("MS:1000744", "selected ion m/z", "200"),
    );
    // Without a filter string the analyzer of the configuration decides.
    for (filter, low_resolution) in [("", true), ("ITMS + c Full ms2", true), ("FTMS + p Full ms2", false)] {
        let filter = match filter {
            "" => String::new(),
            value => format!(r#"<userParam name="filter string" type="xsd:string" value="{value}"/>"#),
        };
        let xml = document_with(
            &instrument,
            2,
            &[
                timed(
                    1,
                    1,
                    1.0,
                    "+",
                    "",
                    &peaks(&[199.5, 200.0, 200.8, 205.0], &[10.0, 60.0, 30.0, 100.0]),
                ),
                timed(2, 2, 1.5, "+", &format!("{filter}{precursor}"), &peaks(&[50.0], &[1.0])),
            ],
        );
        let (_, raw) = load_with_raw(Cursor::new(xml.as_bytes()), None::<Cursor<&[u8]>>, &Params::default()).unwrap();
        assert_eq!(raw.summary().low_resolution_ms2, low_resolution, "{filter}");
        assert_eq!(raw.purity(1, pass_core::Tolerance::default()), 0.6);
    }
}

#[test]
fn features_are_compared_with_the_raw_ms1_of_the_blank() {
    let ms2 = |scan, minutes, mz: &str| {
        let precursor = format!(
            r#"<precursorList count="1"><precursor><selectedIonList count="1"><selectedIon>{}</selectedIon></selectedIonList></precursor></precursorList>"#,
            cv("MS:1000744", "selected ion m/z", mz),
        );
        timed(scan, 2, minutes, "+", &precursor, &peaks(&[50.0], &[1.0]))
    };
    let sample = document(&[
        timed(1, 1, 1.0, "+", "", &peaks(&[200.0, 300.0], &[500.0, 50.0])),
        ms2(2, 1.1, "200.0"),
        ms2(3, 1.2, "300.0"),
    ]);
    let blank = document(&[timed(1, 1, 1.0, "+", "", &peaks(&[200.0, 250.0], &[50.0, 999.0]))]);
    let params = Params::default();
    let compare = |blank: &str| {
        let blank = Some(Cursor::new(blank.as_bytes()));
        let (_, raw) = load_with_raw(Cursor::new(sample.as_bytes()), blank, &params).unwrap();
        find(&raw, params.ms1.tolerance, 1.0)
            .unwrap()
            .iter()
            .map(|f| (f.apex_intensity, f.blank_intensity, f.fold_change()))
            .collect::<Vec<_>>()
    };
    assert_eq!(
        compare(&blank),
        [(500.0, Some(50.0), Some(10.0)), (50.0, Some(0.0), Some(f32::INFINITY))]
    );
    // A blank without MS1 spectra measured nothing to compare with.
    let without_ms1 = document(&[ms2(1, 1.0, "200.0")]);
    assert_eq!(compare(&without_ms1), [(500.0, None, None), (50.0, None, None)]);
}
