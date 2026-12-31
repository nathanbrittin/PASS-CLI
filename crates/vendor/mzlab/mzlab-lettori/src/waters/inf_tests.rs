//! The rows of the gradient table of a Waters `_INLET.INF`.
use super::*;

fn row(t: f64, flow: f64, pct: [Option<f64>; 4]) -> Option<GradientRow> {
    let flow = Some(flow);
    Some(GradientRow { t, flow, pct })
}

#[test]
fn a_gradient_row_gives_time_flow_and_the_share_of_each_solvent() {
    assert_eq!(
        gradient_row("1. Initial 0.250 65.0 35.0 Initial"),
        row(0.0, 0.25, [Some(65.0), Some(35.0), None, None])
    );
    assert_eq!(
        gradient_row("2. 1.00 0.300 60.0 40.0 6"),
        row(1.0, 0.3, [Some(60.0), Some(40.0), None, None])
    );
    assert_eq!(
        gradient_row("3. 2.50 0.300 0.0 5.0 25.0 70.0 6"),
        row(2.5, 0.3, [Some(0.0), Some(5.0), Some(25.0), Some(70.0)])
    );
    assert_eq!(gradient_row("Time Flow %A %B Curve"), None);
    assert_eq!(gradient_row("2. 1.00 0.300"), None);
}

#[test]
fn a_ramp_left_empty_or_with_its_masses_is_no_energy() {
    let lines = |end: &str| {
        format!(
            "Function Parameters - Function 1 - TOF SURVEY FUNCTION\r\nMSMS Collision Energy Ramp Start (eV)\t\t0.0\r\n\
             MSMS Collision Energy Ramp End (eV)\t\t{end}\r\nMSMS Collision Energy Ramp Low Mass (Da)\t120.0\r\n\
             MSMS Collision Energy Ramp LM Start (eV)\t15.0\r\n"
        )
    };
    let of = |end: &str| {
        let e = extern_inf(&lines(end));
        (e.funzioni[&1].rampa, e.funzioni[&1].ce)
    };
    assert_eq!(of("55000000000000000000000000.0"), (None, None));
    assert_eq!(of("35.0"), (Some((0.0, 35.0)), None));
}

#[test]
fn the_high_energy_function_of_a_sonar_pair_is_sonar_too() {
    let head = |n: u32, t: &str| format!("Function Parameters - Function {n} - {t}\r\n");
    let text = [
        head(1, "TOF PARENT FUNCTION"),
        "UseSONARMode\t\t\tTRUE\r\n".into(),
        head(2, "TOF PARENT FUNCTION"),
        head(3, "REFERENCE"),
    ]
    .concat();
    let of = |t: &str| {
        let e = extern_inf(t);
        [1, 2, 3].map(|n| e.funzioni[&n].sonar)
    };
    assert_eq!(of(&text), [true, true, false]);
    assert_eq!(of(&text.replace("TRUE", "FALSE")), [false; 3]);
}

#[test]
fn the_solvents_are_those_of_the_first_pump_that_names_them() {
    let text = "-- PUMP --\n Solvent A Name: Water 0.1% FA \n Solvent B Name:  \n Solvent D Name: Methanol: 5 mM \n Solvent Selection A: A1 \n Solvent A Name: Wash \n";
    let named = super::inlet(text).solvents;
    let want = [("A", "Water 0.1% FA"), ("D", "Methanol: 5 mM")];
    assert_eq!(named, want.map(|(c, n)| (c.to_string(), n.to_string())));
}

#[test]
fn the_energies_of_a_negative_run_lose_their_sign() {
    let e = extern_inf(
        "Function Parameters - Function 2 - TOF MSMS FUNCTION\r\nUsing Auto Trap MS Collision Energy (eV)\t\t-7.0000\r\n\
         Using Auto Transfer MS Collision Energy (eV)\t\t-20.0000 (Ramping to -40.0000)\r\n",
    );
    let f = &e.funzioni[&2];
    assert_eq!((f.ce, f.rampa), (Some(7.0), Some((20.0, 40.0))));
}

#[test]
fn a_text_that_stops_inside_a_line_is_cut() {
    let whole = "Function Parameters - Function 1 - TOF MS FUNCTION\r\nPolarity\t\tES+\r\n";
    assert!(!extern_inf(whole).cut && !extern_inf("").cut);
    assert!(extern_inf(&whole[..whole.len() - 4]).cut);
    assert!(extern_inf(&whole.replace("ES+\r\n", "\0\0\0\0")).cut);
}
