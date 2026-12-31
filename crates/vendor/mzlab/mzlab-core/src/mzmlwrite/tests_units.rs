//! The unit of a trace that is not of ions: on the array where PSI-MS has the term, as the instrument spells it in the userParam, the same when read back.
use super::*;
use crate::mzml;

fn written(id: &str, kind: ChromKind, unit: &str) -> Vec<u8> {
    let mut w = MzmlWriter::new(Vec::new(), &Header::default()).unwrap();
    w.open_chromatograms(1).unwrap();
    w.chromatogram(&Chromatogram {
        index: 0,
        id: id.into(),
        kind,
        q1: None,
        q3: None,
        unit: unit.into(),
        time: vec![0.5, 1.5],
        intensity: vec![30.0, 31.5],
    })
    .unwrap();
    w.close_chromatograms().unwrap();
    w.finish().unwrap()
}

#[test]
fn the_array_of_a_device_trace_has_the_unit_of_the_vocabulary() {
    use ChromKind::{Analog, Pda, Pressure};
    let counts = ("MS:1000515", "MS:1000131");
    for (id, kind, unit, want) in [
        (
            "Pump A Flowrate",
            Analog,
            "µL/min",
            ("MS:1000820", "UO:0000271"),
        ),
        ("Oven", Analog, "°C", ("MS:1000822", "UO:0000027")),
        ("Oven", Analog, "kelvin", ("MS:1000822", "UO:0000012")),
        ("% B", Analog, "%", ("MS:1000515", "UO:0000187")),
        ("UV 254", Pda, "AU", ("MS:1000515", "UO:0000269")),
        ("Pump", Pressure, "pascal", ("MS:1000821", "UO:0000110")),
        // no term for a thousandth of the unit: the counts, and the unit in the userParam
        ("BinPump1 B: Flow", Analog, "mL/min", counts),
        ("UV 254", Pda, "mAU", counts),
        ("Lamp", Analog, "V", counts),
    ] {
        let bytes = written(id, kind, unit);
        let text = String::from_utf8(bytes.clone()).unwrap();
        let array = text
            .split("<cvParam ")
            .find(|t| t.contains(want.0))
            .unwrap_or_else(|| panic!("{unit}: no {}", want.0));
        let of = format!("unitAccession=\"{}\"", want.1);
        assert!(array.contains(&of), "{unit}: {array}");
        crate::mzml_validate::check_written(&bytes[..]).unwrap();
        let c = &mzml::read(&bytes[..]).unwrap().chromatograms[0];
        assert_eq!((c.unit.as_str(), c.kind), (unit, kind), "{id}");
        assert_eq!(c.intensity, [30.0, 31.5], "{unit}");
    }
}

#[test]
fn an_older_file_with_the_unit_in_the_user_param_reads_the_same() {
    let new = String::from_utf8(written("Flowrate", ChromKind::Analog, "µL/min")).unwrap();
    let old = new
        .replace("MS:1000820", "MS:1000515")
        .replace("flow rate array", "intensity array")
        .replace(
            "unitCvRef=\"UO\" unitAccession=\"UO:0000271\" unitName=\"microliters per minute\"",
            "unitCvRef=\"MS\" unitAccession=\"MS:1000131\" unitName=\"number of detector counts\"",
        );
    assert_ne!(new, old);
    let read = |t: &str| {
        let c = mzml::read(t.as_bytes()).unwrap().chromatograms.remove(0);
        (c.unit, c.kind, c.time, c.intensity)
    };
    assert_eq!(read(&old), read(&new));
    assert_eq!(read(&old).0, "µL/min");
    // another program writes no userParam: the name of the term
    let other = new.replace("<userParam name=\"unit\" value=\"µL/min\"/>", "");
    assert_eq!(read(&other).0, "microliters per minute");
}
