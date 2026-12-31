//! The formats other than mzML: what each one gives, and that damage is an
//! error. `tests/mzml.rs` covers the checks all formats share.

use flate2::{write::GzEncoder, Compression};
use pass_core::{input::read_run, Error, RawSpectrum};
use std::io::Write;

fn read(bytes: &[u8]) -> pass_core::Result<Vec<RawSpectrum>> {
    let mut spectra = Vec::new();
    read_run(std::io::Cursor::new(bytes), false, &mut |s| {
        spectra.push(s);
        Ok(())
    })?;
    Ok(spectra)
}

/// The spectra and why only part of the run was read, when a cut is accepted.
fn read_partial(bytes: &[u8]) -> pass_core::Result<(Vec<RawSpectrum>, Option<String>)> {
    let mut spectra = Vec::new();
    let info = read_run(std::io::Cursor::new(bytes), true, &mut |s| {
        spectra.push(s);
        Ok(())
    })?;
    Ok((spectra, info.cut))
}

/// Cuts `file` at every byte. A cut file is refused, or reading it partly gives
/// the first spectra of the whole file, each one unchanged. With `counted`, the
/// format says how long it is, so no shorter run is ever taken for a whole one.
fn cut_everywhere(file: &[u8], counted: bool) {
    let shown = |spectra: &[RawSpectrum]| spectra.iter().map(|s| format!("{s:?}")).collect::<Vec<_>>();
    let whole = shown(&read(file).unwrap());
    let mut recovered = 0;
    for end in 0..file.len() {
        let strict = read(&file[..end]);
        let Ok((spectra, cut)) = read_partial(&file[..end]) else {
            assert!(strict.is_err(), "cut at {end}");
            continue;
        };
        let spectra = shown(&spectra);
        assert_eq!(spectra[..], whole[..spectra.len()], "cut at {end}");
        assert_eq!(strict.is_err(), cut.is_some(), "cut at {end}");
        if counted && cut.is_none() {
            assert_eq!(spectra.len(), whole.len(), "cut at {end}");
        }
        recovered = recovered.max(cut.map_or(0, |_| spectra.len()));
    }
    assert!(recovered > 0, "no cut of this file gave anything back");
}

#[test]
fn a_cut_file_gives_back_only_whole_spectra() {
    cut_everywhere(MZXML.as_bytes(), true);
    cut_everywhere(MGF.as_bytes(), false);
    cut_everywhere(&netcdf([1, 2]), true);
    let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
    encoder.write_all(MZXML.as_bytes()).unwrap();
    cut_everywhere(&encoder.finish().unwrap(), true);
    assert!(
        rejected(MGF.trim_end().strip_suffix("END IONS").unwrap().as_bytes()).ends_with("1 spectra can still be read")
    );
}

/// Counts left unchanged by a program that removed points run into the next
/// scan; where that scan starts is what counts.
#[test]
fn netcdf_stale_point_counts_do_not_borrow_from_the_next_scan() {
    let spectra = read(&netcdf([3, 2])).unwrap();
    assert_eq!(spectra[0].mz, [50.0]);
    assert_eq!(spectra[1].mz, [60.0, 70.0]);
}

fn rejected(bytes: &[u8]) -> String {
    match read(bytes) {
        Err(Error::Format(message)) => message,
        other => panic!("expected a format error, got {:?}", other.map(|s| s.len())),
    }
}

/// An MS1 scan with two peaks and, nested in it, an MS2 scan of a precursor
/// with a 2 m/z window. Peaks: big-endian 32-bit pairs (100, 10), (200, 20).
const MZXML: &str = r#"<?xml version="1.0" encoding="ISO-8859-1"?>
<mzXML><msRun scanCount="2">
 <msInstrument><msModel category="msModel" value="LTQ Orbitrap"/><msMassAnalyzer category="msMassAnalyzer" value="FTMS"/></msInstrument>
 <dataProcessing centroided="1"/>
 <scan num="7" msLevel="1" peaksCount="2" polarity="+" retentionTime="PT1M30.5S">
  <peaks precision="32" byteOrder="network" contentType="m/z-int">QsgAAEEgAABDSAAAQaAAAA==</peaks>
  <scan num="8" msLevel="2" peaksCount="2" polarity="+" retentionTime="PT91S" centroided="0" filterLine="ITMS + c ESI d Full ms2">
   <precursorMz precursorCharge="2" windowWideness="2.0">445.5</precursorMz>
   <peaks precision="32" byteOrder="network" pairOrder="m/z-int">QsgAAEEgAABDSAAAQaAAAA==</peaks>
  </scan>
 </scan>
</msRun></mzXML>
"#;

#[test]
fn mzxml_gives_scans_in_order_with_their_precursors() {
    let spectra = read(MZXML.as_bytes()).unwrap();
    assert_eq!(spectra.len(), 2);
    let [first, second] = &spectra[..] else { unreachable!() };
    assert_eq!(
        (first.scan, first.ms_level, first.rt_s, first.polarity),
        (7, 1, 90.5, 1)
    );
    assert_eq!(first.mz, [100.0, 200.0]);
    assert_eq!(first.intensity, [10.0, 20.0]);
    assert_eq!(
        (first.tic, first.bpi, first.profile, first.ion_trap),
        (30.0, 20.0, false, false)
    );
    assert_eq!(
        (second.scan, second.ms_level, second.precursor_mz, second.charge),
        (8, 2, 445.5, 2)
    );
    assert_eq!(second.isolation, Some([444.5, 446.5]));
    assert!(second.profile && second.ion_trap);
}

#[test]
fn mzxml_damage_is_an_error() {
    rejected(MZXML.split("</msRun>").next().unwrap().as_bytes());
    let short = MZXML.replacen("peaksCount=\"2\"", "peaksCount=\"3\"", 1);
    assert!(rejected(short.as_bytes()).contains("declared number of peaks"));
}

/// Little-endian 32-bit m/z (100, 200) and intensities (10, 20).
const MZDATA: &str = r#"<?xml version="1.0"?>
<mzData version="1.05"><description><instrument><instrumentName>QTOF</instrumentName></instrument></description>
<spectrumList count="1"><spectrum id="3"><spectrumDesc><spectrumSettings>
 <spectrumInstrument msLevel="2">
  <cvParam name="Polarity" value="Negative"/><cvParam name="TimeInMinutes" value="2"/>
 </spectrumInstrument></spectrumSettings>
 <precursorList count="1"><precursor><ionSelection>
  <cvParam name="MassToChargeRatio" value="445.5"/><cvParam name="ChargeState" value="2"/>
 </ionSelection></precursor></precursorList></spectrumDesc>
 <mzArrayBinary><data precision="32" endian="little" length="2">AADIQgAASEM=</data></mzArrayBinary>
 <intenArrayBinary><data precision="32" endian="little" length="2">AAAgQQAAoEE=</data></intenArrayBinary>
</spectrum></spectrumList></mzData>
"#;

#[test]
fn mzdata_gives_values_and_rejects_damage() {
    let spectra = read(MZDATA.as_bytes()).unwrap();
    let s = &spectra[0];
    assert_eq!((s.scan, s.ms_level, s.rt_s, s.polarity), (3, 2, 120.0, -1));
    assert_eq!((s.precursor_mz, s.charge), (445.5, 2));
    assert_eq!(s.mz, [100.0, 200.0]);
    assert_eq!(s.intensity, [10.0, 20.0]);
    rejected(&MZDATA.as_bytes()[..MZDATA.len() - 12]);
    assert!(rejected(
        MZDATA
            .replace("count=\"1\"><spectrum ", "count=\"2\"><spectrum ")
            .as_bytes()
    )
    .contains("declares 2"));
}

const MGF: &str = "COM=search settings\nCHARGE=2+ and 3+\n\nBEGIN IONS\nTITLE=a\nPEPMASS=983.6 1000\nCHARGE=2+\nRTINSECONDS=25\nSCANS=9\n846.6 73\n200 5 1\nEND IONS\nBEGIN IONS\nPEPMASS=1084.9\nIONMODE=negative\nEND IONS\n";

#[test]
fn mgf_blocks_are_ms2_spectra() {
    let spectra = read(MGF.as_bytes()).unwrap();
    let [first, second] = &spectra[..] else {
        panic!("{}", spectra.len())
    };
    assert_eq!((first.scan, first.ms_level, first.charge, first.polarity), (9, 2, 2, 1));
    assert_eq!((first.precursor_mz, first.rt_s), (983.6, 25.0));
    assert_eq!(first.mz, [200.0, 846.6]);
    assert_eq!(first.intensity, [5.0, 73.0]);
    assert_eq!((second.scan, second.charge, second.polarity), (2, 0, -1));
    assert!(second.mz.is_empty());
    assert!(rejected(MGF.trim_end().strip_suffix("END IONS").unwrap().as_bytes()).contains("truncated"));
    assert!(rejected(MGF.replace("846.6 73", "846.6").as_bytes()).contains("line 10"));
}

#[test]
fn ms1_and_ms2_text_is_recognised_and_gzip_is_undone() {
    let text = "H\tExtractor\tx\nS\t2\t2\t445.12\nI\tRTime\t1.5\nI\tInstrumentType\tITMS\nZ\t2\t889.2\n121.97 572 0\nS\t3\t3\t500.0\nZ\t2\t999\nZ\t3\t1498\n130 4\n";
    let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
    encoder.write_all(text.as_bytes()).unwrap();
    let spectra = read(&encoder.finish().unwrap()).unwrap();
    let [first, second] = &spectra[..] else {
        panic!("{}", spectra.len())
    };
    assert_eq!(
        (first.scan, first.ms_level, first.precursor_mz, first.charge),
        (2, 2, 445.12, 2)
    );
    assert_eq!((first.rt_s, first.ion_trap), (90.0, true));
    // Two charge lines that disagree leave the charge unknown.
    assert_eq!(second.charge, 0);
    let ms1 = read(b"S\t1\t1\nI\tRTime\t0.5\n100 1\n").unwrap();
    assert_eq!((ms1[0].ms_level, ms1[0].precursor_mz), (1, 0.0));
}

/// A minimal ANDI-MS file: two scans of one and two points, with the points
/// along the unlimited dimension, so that m/z and intensity are interleaved.
fn netcdf(counts: [i32; 2]) -> Vec<u8> {
    fn name(out: &mut Vec<u8>, text: &str) {
        out.extend((text.len() as u32).to_be_bytes());
        out.extend(text.as_bytes());
        out.resize(out.len().next_multiple_of(4), 0);
    }
    let word = |out: &mut Vec<u8>, value: u32| out.extend(value.to_be_bytes());
    // name, dimension, type (4 int, 5 float), bytes of the fixed data
    let fixed: [(&str, Vec<u8>); 3] = [
        ("point_count", counts.iter().flat_map(|v| v.to_be_bytes()).collect()),
        ("scan_index", [0i32, 1].iter().flat_map(|v| v.to_be_bytes()).collect()),
        (
            "scan_acquisition_time",
            [3.0f32, 4.0].iter().flat_map(|v| v.to_be_bytes()).collect(),
        ),
    ];
    let header = |starts: &[u32]| {
        let mut out = b"CDF\x01".to_vec();
        word(&mut out, 3); // records
        word(&mut out, 0x0a);
        word(&mut out, 2);
        name(&mut out, "scan_number");
        word(&mut out, 2);
        name(&mut out, "point_number");
        word(&mut out, 0); // unlimited
        word(&mut out, 0x0c);
        word(&mut out, 1);
        name(&mut out, "test_ionization_polarity");
        word(&mut out, 2);
        name(&mut out, "Negative Polarity");
        word(&mut out, 0x0b);
        word(&mut out, 5);
        let variables = [
            ("point_count", 0u32, 4u32),
            ("scan_index", 0, 4),
            ("scan_acquisition_time", 0, 5),
            ("mass_values", 1, 5),
            ("intensity_values", 1, 5),
        ];
        for ((variable, dimension, kind), &start) in variables.into_iter().zip(starts) {
            name(&mut out, variable);
            word(&mut out, 1);
            word(&mut out, dimension);
            word(&mut out, 0);
            word(&mut out, 0);
            word(&mut out, kind);
            word(&mut out, if dimension == 0 { 8 } else { 4 });
            word(&mut out, start);
        }
        out
    };
    let size = header(&[0; 5]).len() as u32;
    let mut out = header(&[size, size + 8, size + 16, size + 24, size + 28]);
    for (_, data) in fixed {
        out.extend(data);
    }
    for (mz, intensity) in [(50.0f32, 5.0f32), (60.0, 6.0), (70.0, 7.0)] {
        out.extend(mz.to_be_bytes());
        out.extend(intensity.to_be_bytes());
    }
    out
}

#[test]
fn netcdf_scans_are_ms1_spectra() {
    let spectra = read(&netcdf([1, 2])).unwrap();
    let [first, second] = &spectra[..] else {
        panic!("{}", spectra.len())
    };
    assert_eq!(
        (first.scan, first.ms_level, first.rt_s, first.polarity),
        (1, 1, 3.0, -1)
    );
    assert_eq!((&first.mz[..], &first.intensity[..]), (&[50.0][..], &[5.0][..]));
    assert_eq!(second.mz, [60.0, 70.0]);
    assert_eq!((second.tic, second.bpi), (13.0, 7.0));
}

/// `small.raw` is the LTQ FT test file of ThermoRawFileParser (Apache-2.0).
#[test]
fn reads_thermo_raw_and_refuses_a_cut_one() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/small.raw");
    let file = std::fs::read(path).unwrap();
    let spectra = read(&file).unwrap();
    assert_eq!(spectra.iter().filter(|s| s.ms_level == 1).count(), 14);
    assert_eq!(spectra.iter().filter(|s| s.ms_level == 2).count(), 34);
    assert!(spectra.iter().filter(|s| s.ms_level == 2).all(|s| s.precursor_mz > 0.0));
    for cut in [100, file.len() / 2] {
        assert!(rejected(&file[..cut]).contains(".raw"), "cut at {cut}");
        assert!(read_partial(&file[..cut]).is_err(), "cut at {cut}");
    }
    // Cut inside its last table, the scan parameters: every peak is still there.
    let short = &file[..file.len() - 2000];
    assert!(rejected(short).ends_with("48 spectra can still be read"));
    let (partial, cut) = read_partial(short).unwrap();
    assert!(cut.unwrap().contains("charge and monoisotopic m/z"));
    assert_eq!(partial.len(), spectra.len());
    for (a, b) in partial.iter().zip(&spectra) {
        assert_eq!(
            (&a.mz, &a.intensity, a.rt_s, a.ms_level),
            (&b.mz, &b.intensity, b.rt_s, b.ms_level)
        );
    }
}

#[test]
fn netcdf_damage_is_an_error() {
    let file = netcdf([1, 2]);
    for cut in [8, 100, file.len() / 2, file.len() - 2] {
        assert!(rejected(&file[..cut]).contains("netCDF"), "cut at {cut}");
    }
}
