//! The LC program of a LabSolutions method (all values are invented).

use super::{parse, section};

fn hex(v: f32) -> String {
    v.to_le_bytes().iter().map(|b| format!("{b:02X}")).collect()
}

fn unit(name: &str, settings: &[(&str, String)]) -> String {
    let rows: String = settings
        .iter()
        .map(|(k, v)| format!("<UPD ID=\"{k}\"><Val>{v}</Val><Type>4</Type></UPD>"))
        .collect();
    format!("<UP Name=\"{name}\" UI=\"1\" LI=\"1\">{rows}</UP>")
}

fn program(name: &str, events: &[(f32, u32, f32)]) -> String {
    let rows: String = events
        .iter()
        .map(|(t, code, v)| {
            format!(
                "<TPLD Time=\"{0}\" Cmt=\"\"><TPD ID=\"TMPGtime\"><Val>{0}</Val><Type>4</Type></TPD><TPD ID=\"TMPGcode\"><Val>{code}</Val><Type>18</Type></TPD><TPD ID=\"TMPGdata\"><Val>{1}</Val><Type>4</Type></TPD></TPLD>",
                hex(*t),
                hex(*v)
            )
        })
        .collect();
    format!("<TP Name=\"LC\" UI=\"1\" LI=\"1\" UN=\"SCL\" PgN=\"{name}\">{rows}</TP>")
}

fn pump(mode: &str, flow: f32, b: f32) -> String {
    unit(
        "PUMP",
        &[
            ("PUMPpumpMode", mode.into()),
            ("ISO$tflow", hex(9.0)),
            ("BGE$tflow", hex(flow)),
            ("BGE$bconc", hex(b)),
        ],
    )
}

fn oven(on: f32) -> String {
    unit("OVEN", &[("OVEN$ovent", hex(37.5)), ("OVEN$use", hex(on))])
}

#[test]
fn a_gradient_with_a_step_of_flow() {
    let xml = format!(
        "<GUD Type=\"SystemParameter\">{}{}{}{}{}</GUD>",
        pump("0", 0.0, 0.0),
        pump("1", 0.35, 3.0),
        oven(1.0),
        program(
            "SCL$TIMEPROG",
            &[
                (1.25, 5, 3.0),
                (6.0, 87, 2.0),
                (8.0, 5, 91.0),
                (8.0, 4, 0.6),
                (12.5, 97, 0.0)
            ]
        ),
        program("SCL$TIMEPROG#2", &[(0.01, 97, 0.0)]),
    );
    let p = parse(&xml).unwrap();
    assert_eq!(
        p.gradient,
        [
            (0.0, Some(3.0), Some(0.35)),
            (1.25, Some(3.0), Some(0.35)),
            (8.0, Some(91.0), Some(0.6)),
        ]
    );
    assert_eq!((p.oven, p.stop), (Some(37.5), Some(12.5)));
    // A valve or another event keeps its number: what the code means is not guessed.
    assert_eq!(p.others, [(6.0, 87, 2.0)]);
    let doc = section(&p).unwrap().json();
    assert!(doc.contains("\"B_start_pct\":3"), "{doc}");
    assert!(doc.contains("SCL$TIMEPROG (Stop)"), "{doc}");
}

#[test]
fn an_oven_that_is_off_and_pumps_that_are_idle_give_nothing() {
    assert_eq!(parse(&(pump("0", 0.2, 5.0) + &oven(0.0))), None);
    assert_eq!(parse(""), None);
}

#[test]
fn a_damaged_text_gives_what_is_left() {
    let xml = pump("1", 0.2, 5.0) + &oven(1.0) + &program("SCL$TIMEPROG", &[(2.0, 5, 50.0)]);
    for end in 0..xml.len() {
        parse(&xml[..end]);
    }
    let odd = xml.replace(&hex(50.0), "ZZ");
    // An event whose value cannot be read is no point at 0 %.
    assert_eq!(parse(&odd).unwrap().gradient.len(), 1);
}
