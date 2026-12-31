//! `ionratio` for SIM ions: paired by the name the user gives the windows, never by m/z and time. Names and numbers invented.

use super::compound;
use crate::manint::table_text;
use crate::manint::tests::trace;

/// A SIM window: m/z of the ion, its name, apex (min) and height.
type Win<'a> = (f64, &'a str, f64, f64);

/// `ion_ratio`, `ion_ratio_ref`, `ion_ratio_eu` by sample and m/z, for samples whose files hold one SIM channel per window.
fn judged(samples: &[(&str, &[Win])]) -> Vec<(String, String, [String; 3])> {
    let (mut files, mut windows) = (Vec::new(), Vec::new());
    for (f, (name, wins)) in samples.iter().enumerate() {
        let tr: Vec<String> = (wins.iter())
            .map(|w| trace(Some(w.0), None, "", &[(w.2, w.3)]))
            .collect();
        files.push(format!(
            "{{\"name\":\"{name}\",\"transitions\":[{}]}}",
            tr.join(",")
        ));
        for (i, w) in wins.iter().enumerate() {
            let (a, b) = (w.2 - 0.3, w.2 + 0.3);
            windows.push(format!(
                "{{\"file\":{f},\"tr\":{i},\"a\":{a},\"b\":{b},\"baseline\":\"edges\",\"label\":\"{}\"}}",
                w.1
            ));
        }
    }
    let doc = format!(
        "{{\"windows\":[{}],\"columns\":[\"ionratio\"]}}",
        windows.join(",")
    );
    let t = table_text(&format!("[{}]", files.join(",")), &doc, true).unwrap();
    let head: Vec<&str> = t.lines().next().unwrap().split(',').collect();
    let at = |n: &str| head.iter().position(|h| *h == n).unwrap();
    let rows = t.lines().skip(1).map(|l| l.split(',').collect::<Vec<_>>());
    rows.inspect(|c| assert_eq!(c.len(), head.len(), "{c:?}"))
        .filter(|c| c[1] != "sum")
        .map(|c| {
            let v = ["ion_ratio", "ion_ratio_ref", "ion_ratio_eu"].map(|n| c[at(n)].to_string());
            (c[1].to_string(), c[0].to_string(), v)
        })
        .collect()
}

fn of<'a>(r: &'a [(String, String, [String; 3])], s: &str, mz: &str) -> &'a [String; 3] {
    &r.iter().find(|x| x.0 == s && x.1 == mz).unwrap().2
}

#[test]
fn named_sim_ions_are_judged_against_the_standards() {
    let r = judged(&[
        (
            "std1.mzML",
            &[(117.0, "Inventol", 3.0, 8e4), (119.0, "Inventol", 3.0, 4e4)],
        ),
        (
            "std2.mzML",
            &[(117.0, "Inventol", 3.0, 6e4), (119.0, "Inventol", 3.0, 3e4)],
        ),
        (
            "sample_a.mzML",
            &[
                (117.0, "Inventol", 3.0, 5e4),
                (119.0, "Inventol", 3.0, 2.6e4),
            ],
        ),
        (
            "sample_b.mzML",
            &[(117.0, "Inventol", 3.0, 2e4), (119.0, "Inventol", 3.0, 3e4)],
        ),
    ]);
    // the most intense ion of the standards is the quantifier, also in the sample where it is not
    for s in ["std1", "sample_a", "sample_b"] {
        assert_eq!(of(&r, s, "117"), &["", "", ""].map(String::from), "{s}");
    }
    let a = of(&r, "sample_a", "119");
    let (ratio, reference): (f64, f64) = (a[0].parse().unwrap(), a[1].parse().unwrap());
    assert!(
        (ratio - 0.52).abs() < 0.01 && (reference - 0.5).abs() < 0.01,
        "{a:?}"
    );
    assert_eq!(a[2], "pass");
    assert_eq!(of(&r, "sample_b", "119")[2], "fail");
}

#[test]
fn a_name_that_says_quant_wins_over_the_intensity() {
    let r = judged(&[(
        "std1.mzML",
        &[
            (117.0, "Inventol 117", 3.0, 8e4),
            (119.0, "Inventol quant", 3.0, 4e4),
        ],
    )]);
    assert_eq!(of(&r, "std1", "119")[0], "");
    let v: f64 = of(&r, "std1", "117")[0].parse().unwrap();
    assert!((v - 2.0).abs() < 0.01, "{v}");
}

#[test]
fn windows_without_a_common_name_have_no_ratio() {
    let none = |w: &[Win]| {
        judged(&[("std1.mzML", w)])
            .iter()
            .all(|r| r.2[0].is_empty())
    };
    assert!(none(&[(117.0, "", 3.0, 8e4), (119.0, "", 3.0, 4e4)]));
    assert!(none(&[
        (117.0, "quant", 3.0, 8e4),
        (119.0, "qual", 3.0, 4e4)
    ]));
    assert!(none(&[
        (117.0, "Congener 28", 3.0, 8e4),
        (119.0, "Congener 52", 3.0, 4e4)
    ]));
    // one name, two peaks: not one compound at one time
    assert!(none(&[
        (117.0, "Inventol", 3.0, 8e4),
        (119.0, "Inventol", 4.0, 4e4)
    ]));
    // two windows of one ion
    assert!(none(&[
        (117.0, "Inventol", 3.0, 8e4),
        (117.0, "Inventol", 3.1, 4e4)
    ]));
}

#[test]
fn the_words_that_say_the_ion_leave_the_name_of_the_compound() {
    for (name, quant) in [
        ("Inventol", false),
        ("inventol quant", true),
        ("Inventol (quantifier)", true),
        ("Inventol_q1", false),
        ("Inventol m/z 117", false),
        ("Inventol 117.0 qual", false),
    ] {
        assert_eq!(
            compound(name, 117.0),
            Some(("inventol".into(), quant)),
            "{name}"
        );
    }
    assert_eq!(compound("Congener 28", 117.0).unwrap().0, "congener28");
    assert_eq!(compound("Quant", 117.0), None);
    assert_eq!(compound("117", 117.0), None);
}
