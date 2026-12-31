//! The two texts of the Shimadzu driver inside an Analyst method (all values are invented).

use super::{from_text, from_xml};

fn points(lc: &super::Lc) -> Vec<(f64, Option<f64>, Option<f64>)> {
    lc.gradient.iter().map(|g| (g.t, g.b, g.flow)).collect()
}

const OVEN: &str = " Oven\r\n====\r\nTemperature Control: Enabled\r\nTemperature: 42 deg. C\r\nMax. Temperature: 85 deg. C\r\n";

#[test]
fn text_with_a_time_program() {
    let lc = from_text(&format!(
        "Shimadzu LC Method Parameters\r\n Pumps\r\n=====\r\nPumping Mode: Binary Flow\r\nTotal Flow: 0.2500 mL/min\r\nPump B Conc: 7.0 %\r\n{OVEN} Time Program\r\n============\r\n Time      Module                           Events   Parameter\r\n 2.00               Pumps             Pump B Conc.   7\r\n 9.00               Pumps             Pump B Conc.   93\r\n11.00               Pumps               Total Flow   0.5\r\n12.50   System Controller                     Stop   \r\n Pretreatment\r\n============\r\nMode: Standard\r\n"
    ))
    .unwrap();
    assert_eq!(
        points(&lc),
        [
            (0.0, Some(7.0), Some(0.25)),
            (2.0, Some(7.0), Some(0.25)),
            (9.0, Some(93.0), Some(0.25)),
            (11.0, Some(93.0), Some(0.5)),
        ]
    );
    assert_eq!((lc.run_time, lc.oven), (Some(12.5), Some(42.0)));
    let names: Vec<_> = lc.src.iter().map(|s| s.0).collect();
    assert_eq!(names, ["gradient", "flow", "run_time", "oven"]);
}

#[test]
fn text_with_one_flow_for_each_pump() {
    let lc = from_text(&format!(
        " Pumps\r\n=====\r\nPumping Mode: Isocratic Flow\r\nPump A Flow: 0.0600 mL/min\r\nPump B Flow: 0.1400 mL/min\r\n{} Time Program\r\n============\r\n 6.00   System Controller                     Stop   \r\n",
        OVEN.replace("Enabled", "Disabled")
    ))
    .unwrap();
    assert_eq!(points(&lc), [(0.0, Some(70.0), Some(0.2))]);
    assert_eq!((lc.run_time, lc.oven), (Some(6.0), None));
}

#[test]
fn text_without_pumps_is_no_method() {
    assert!(from_text(OVEN).is_none());
    assert!(from_text("").is_none());
}

#[test]
fn xml_of_the_newer_driver() {
    let escape = |x: &str| x.replace('<', "&lt;").replace('>', "&gt;");
    let row = |t: &str, b: &str| {
        format!("<FlowProgramData><Time>{t}</Time><Flow>0.35</Flow><PercentB>{b}</PercentB></FlowProgramData>")
    };
    let pump = format!(
        "<PumpMethod><Type>BGE</Type><StopTime>14</StopTime><FlowProgram>{}{}</FlowProgram><Flow>0.35</Flow><PercentB>4</PercentB></PumpMethod>",
        row("1.5", "4"),
        row("8", "88")
    );
    let oven = "<OvenMethod><UseTemperatureControl>true</UseTemperatureControl><Temperature>38</Temperature></OvenMethod>";
    let module = |x: &str| {
        format!(
            "<ModuleMethod><UCMethodXml>{}</UCMethodXml></ModuleMethod>",
            escape(x)
        )
    };
    let text = format!(
        "<?xml version=\"1.0\" encoding=\"utf-16\"?><InstrumentMethod>{}{}</InstrumentMethod>",
        module(&pump),
        module(oven)
    );
    let lc = from_xml(&text).unwrap();
    assert_eq!(
        points(&lc),
        [
            (0.0, Some(4.0), Some(0.35)),
            (1.5, Some(4.0), Some(0.35)),
            (8.0, Some(88.0), Some(0.35)),
        ]
    );
    assert_eq!((lc.run_time, lc.oven), (Some(14.0), Some(38.0)));
    // An oven that is off has a temperature in its method, but not in the run.
    let off = from_xml(&text.replace("true", "false")).unwrap();
    assert_eq!(off.oven, None);
    assert!(from_xml("<InstrumentMethod></InstrumentMethod>").is_none());
}
