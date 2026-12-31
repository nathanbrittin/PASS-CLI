use super::*;

fn row(first: &str, second: &str) -> Value {
    let text = format!("[{first},{second},1,1.5,1,10.0,null,null,null,null,null,null,null,null,null,null,null,null,null,null,null,null]");
    crate::json::parse(text.as_bytes()).unwrap()
}

#[test]
fn a_negative_offset_or_scan_number_is_no_scan() {
    assert!(scan_of_row(&row("5", "9"), false).is_some());
    assert!(scan_of_row(&row("-5", "9"), false).is_none());
    assert!(scan_of_row(&row("5", "-9"), false).is_none());
    assert!(scan_of_row(&row("null", "3"), true).is_some());
    assert!(scan_of_row(&row("null", "-3"), true).is_none());
}

#[test]
fn the_fill_time_is_column_23_and_a_row_without_it_has_none() {
    let with = |fill: &str| {
        let text = format!("[5,9,1,1.5,1,10.0,null,null,null,null,null,null,null,null,null,null,null,null,null,\"scan=1\",null,null,{fill}]");
        scan_of_row(&crate::json::parse(text.as_bytes()).unwrap(), false).unwrap()
    };
    // the shortest text of the `f32` reads back to the same `f32`
    assert_eq!(with("7.3").fill_ms(), Some(f64::from(7.3f32)));
    // a missing, null, zero or negative time states nothing
    assert_eq!(scan_of_row(&row("5", "9"), false).unwrap().fill_ms(), None);
    for bad in ["null", "0.0", "-2.0"] {
        assert_eq!(with(bad).fill_ms(), None, "{bad}");
    }
}

#[test]
fn the_end_time_is_column_24_and_a_row_without_it_has_no_range() {
    let with = |end: &str| {
        let text = format!("[5,9,1,1.5,1,10.0,null,null,null,null,null,null,null,null,null,null,null,null,null,\"scan=1\",null,null,null,{end}]");
        scan_of_row(&crate::json::parse(text.as_bytes()).unwrap(), false).unwrap()
    };
    assert_eq!(with("2.0").rt_end(), Some(2.0));
    assert_eq!(scan_of_row(&row("5", "9"), false).unwrap().rt_end(), None);
    // an end that is not after the start, or is not a number, states no range
    for bad in ["null", "1.5", "1.0"] {
        assert_eq!(with(bad).rt_end(), None, "{bad}");
    }
}

#[test]
fn an_incomplete_window_never_supplies_a_precursor() {
    let ion = f64::from(u8::MAX);
    for native in [true, false] {
        let read = |selected: Value, window: Value| {
            let Value::Arr(mut cells) = row(if native { "null" } else { "5" }, "9") else {
                unreachable!()
            };
            cells[2] = Value::Num(2.);
            cells[6] = selected;
            cells[11] = window;
            scan_of_row(&Value::Arr(cells), native).unwrap()
        };
        assert!(!read(Value::Null, Value::Null).invalid_isolation);
        for missing in 0..2 {
            let mut bounds = vec![Value::Num(ion - 1.), Value::Num(ion + 1.)];
            bounds[missing] = Value::Null;
            let window = Value::Arr(bounds);
            let s = read(Value::Null, window.clone());
            assert!(s.invalid_isolation && s.iso.is_none() && s.prec(f64::NAN).is_nan());
            assert_eq!(read(Value::Num(ion), window).prec(f64::NAN), ion);
        }
    }
}
