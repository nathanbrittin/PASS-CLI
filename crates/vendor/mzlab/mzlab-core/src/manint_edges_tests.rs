//! The `edges` area of `table_text` against `edges_measure`, the measure the Data view asks the engine for, on a trace above and one below the zero line.

use super::tests::rows;
use super::*;

fn win(a: f64, b: f64) -> String {
    format!("{{\"file\":0,\"tr\":0,\"a\":{a},\"b\":{b},\"baseline\":\"edges\"}}")
}

/// One SIM channel of 10 min at 0.8 s: a Gaussian (apex 3 min, height 1000, sigma 3.2 s) on `offset`, as the two vectors and the file text.
fn offset_file(offset: f64) -> (Vec<f64>, Vec<f64>, String) {
    let t: Vec<f64> = (0..750).map(|i| f64::from(i) * 0.8 / 60.0).collect();
    let y: Vec<f64> = t
        .iter()
        .map(|&x| offset + 1000.0 * (-0.5 * ((x - 3.0) * 60.0 / 3.2).powi(2)).exp())
        .collect();
    let list = |v: &[f64]| v.iter().map(f64::to_string).collect::<Vec<_>>().join(",");
    let f = format!(
        "[{{\"name\":\"s1.mzML\",\"transitions\":[{{\"q1\":237.1,\"q3\":null,\"name\":\"A\",\"rt\":[{}],\"y\":[{}]}}]}}]",
        list(&t),
        list(&y)
    );
    (t, y, f)
}

#[test]
fn the_edges_area_of_the_table_is_the_one_the_page_asks_the_engine_for_below_zero_too() {
    for offset in [50.0, -50.0] {
        let (t, y, f) = offset_file(offset);
        let r = rows(&table_text(&f, &format!("[{}]", win(2.8, 3.2)), false).unwrap());
        let m = edges_measure(&t, &y, 2.8, 3.2).unwrap();
        let (area, height): (f64, f64) = (r[0][4].parse().unwrap(), r[0][7].parse().unwrap());
        assert!(
            (area - m.area).abs() <= 1e-6 * m.area.max(1.0),
            "{offset}: {area} {}",
            m.area
        );
        assert!(
            (height - m.height).abs() <= 1e-6 * m.height.max(1.0),
            "{offset}: {height} {}",
            m.height
        );
        if offset < 0.0 {
            // the line follows the trace below zero, so the peak keeps the height and the area it has on a background above zero
            assert!((m.line[1] + 50.0).abs() < 2.0 && (m.line[3] + 50.0).abs() < 2.0);
            assert!((m.height - 1000.0).abs() < 2.0, "{}", m.height);
        }
    }
}
