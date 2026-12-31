use super::*;

/// A `Log` stream with invented records.
fn stream(recs: &[(u32, &str)]) -> Vec<u8> {
    let mut b = vec![0u8; 36];
    b.extend((recs.len() as u32).to_le_bytes());
    for (i, (ms, t)) in recs.iter().enumerate() {
        let u: Vec<u8> = t.encode_utf16().flat_map(u16::to_le_bytes).collect();
        for x in [i as u32 + 1, *ms, 8] {
            b.extend(x.to_le_bytes());
        }
        b.extend((u.len() as u16).to_le_bytes());
        b.extend(u);
    }
    b
}

fn json(v: &[V]) -> Vec<String> {
    v.iter().map(V::json).collect()
}

#[test]
fn what_happened_is_listed_with_the_clock_of_the_log() {
    let b = stream(&[
        (0, "Mass Spectrometer:MODEL 1:0:,Config Table Version: 01, Firmware Version: 2\r\n\n"),
        (30_000, "Mass Spectrometer:MODEL 1:0:,Start of Run - Detailed Status,Vacuum Status:\t At Pressure\r\n\n"),
        (31_000, "Pump:Maker 12 X1:0:right,Start of Run - Pressure,Pressure (bar): 101.5\r\n"),
        (90_000, "Aborting acquisition.\r\n\n"),
        (120_000, "Oven A - End of Acquisition: ,Oven Temperature: 40,\r\n"),
        (0, "Mass Spectrometer:MODEL 1:0:,End of Run - Detailed Status,Vacuum Status:\t At Pressure\r\n"),
        (120_000, "\n\n"),
    ]);
    assert_eq!(
        json(&entries(&b, &[])),
        [
            r#"{"when":"start","source":"Mass Spectrometer:MODEL 1:0","clock_min":0.5,"text":"Start of Run - Detailed Status,Vacuum Status:\t At Pressure"}"#,
            r#"{"when":"start","source":"Pump:Maker 12 X1:0:right","clock_min":0.516667,"text":"Start of Run - Pressure,Pressure (bar): 101.5"}"#,
            r#"{"clock_min":1.5,"text":"Aborting acquisition."}"#,
            r#"{"when":"end","clock_min":2,"text":"Oven A - End of Acquisition: ,Oven Temperature: 40,"}"#,
            r#"{"when":"end","source":"Mass Spectrometer:MODEL 1:0","text":"End of Run - Detailed Status,Vacuum Status:\t At Pressure"}"#,
        ]
    );
}

#[test]
fn a_text_of_2048_bytes_goes_on_in_the_next_record() {
    let long = "x".repeat(1024);
    let b = stream(&[(0, &long), (0, "tail of it."), (60_000, "Stopped.")]);
    let v = entries(&b, &[]);
    assert_eq!(v.len(), 2);
    assert_eq!(v[0].get("text"), Some(&V::s(format!("{long}tail of it."))));
    assert_eq!(v[1].get("clock_min"), Some(&V::Num(1.0)));
}

#[test]
fn another_layout_keeps_the_texts_without_times() {
    let texts = ["Mass Spectrometer:M:0:,End of Run - Status".to_string()];
    let want = [r#"{"when":"end","source":"Mass Spectrometer:M:0","text":"End of Run - Status"}"#];
    let mut b = stream(&[(5, "Mass Spectrometer:M:0:,End of Run - Status")]);
    b.pop();
    assert_eq!(json(&entries(&b, &texts)), want);
    b[40] = 9;
    assert_eq!(json(&entries(&b, &texts)), want);
    for n in 0..b.len() {
        assert_eq!(json(&entries(&b[..n], &texts)), want, "cut at {n}");
    }
}
