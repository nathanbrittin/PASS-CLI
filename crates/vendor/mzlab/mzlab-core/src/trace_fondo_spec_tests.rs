use super::*;

#[test]
fn specs_parse_and_name_errors() {
    assert_eq!(parse_spec("auto"), Ok(Fondo::Auto { w: 1.0, zd: None }));
    assert_eq!(
        parse_spec("auto:w=2,zd=0.8"),
        Ok(Fondo::Auto {
            w: 2.0,
            zd: Some(0.8)
        })
    );
    assert_eq!(
        parse_spec("line:0.2-1,5-6"),
        Ok(Fondo::Tract {
            stat: Stat::Line,
            a: (0.2, 1.0),
            b: Some((5.0, 6.0))
        })
    );
    assert!(parse_spec("median:3-1")
        .unwrap_err()
        .contains("ends before"));
    assert!(parse_spec("snip").unwrap_err().contains("auto["));
    assert_eq!(
        parse_spec("poly"),
        Ok(Fondo::Poly {
            order: 3,
            below: 10.0,
            tol: 0.001
        })
    );
    assert!(parse_spec("poly:order=9").is_err() && parse_spec("poly:below=101").is_err());
    assert_eq!(
        parse_spec("arpls"),
        Ok(Fondo::Arpls {
            lam: 1e5,
            ratio: 1e-6
        })
    );
    for bad in [
        "arpls:lam=0",
        "arpls:ratio=-1",
        "arpls:lam=inf",
        "arpls:p=1",
    ] {
        assert!(
            parse_spec(bad).unwrap_err().contains("arpls takes"),
            "{bad}"
        );
    }
    assert_eq!(
        params_json(&parse_spec("arpls:lam=2000").unwrap()),
        "{\"mode\":\"arpls\",\"lam\":2000,\"ratio\":0.000001}"
    );
    assert!(parse_spec("auto:x=1").is_err() && parse_spec("line:1-2").is_err());
    assert_eq!(
        params_json(&parse_spec("auto").unwrap()),
        "{\"mode\":\"auto\",\"w_min\":1,\"zone_min\":0.5}"
    );
}

#[test]
fn the_wasm_form_equals_the_text_form() {
    let n = f64::NAN;
    assert_eq!(
        from_slice(&[1.0, 2.0, n, 0.0, 0.0, 0.0, 0.0]),
        parse_spec("auto:w=2").ok()
    );
    assert_eq!(
        from_slice(&[4.0, 1.0, n, 0.2, 1.0, 5.0, 6.0]),
        parse_spec("line:0.2-1,5-6").ok()
    );
    assert_eq!(
        from_slice(&[5.0, 4.0, 20.0, 0.01]),
        parse_spec("poly:order=4,below=20,tol=0.01").ok()
    );
    assert_eq!(
        from_slice(&[6.0, 2e4, 1e-3]),
        parse_spec("arpls:lam=2e4,ratio=0.001").ok()
    );
    assert_eq!(from_slice(&[6.0]), parse_spec("arpls").ok());
    assert_eq!(from_slice(&[0.0]), None);
}

#[test]
fn samples_are_corrected_and_logged() {
    let t = "[{\"name\":\"a\",\"transitions\":[{\"rt\":[0,1,2,3,4,5,6,7,8,9],\"y\":[5,5,5,5,5,5,5,5,5,5],\"q1\":1},{\"rt\":[0,1],\"y\":[1,1]}]}]";
    let (out, log) = correct_samples(t, &parse_spec("mean:0-9").unwrap()).unwrap();
    assert!(
        out.contains("\"y\":[0,0,0,0,0,0,0,0,0,0]") && out.contains("\"q1\":1"),
        "{out}"
    );
    assert_eq!(log.len(), 2);
    let (_, log) = correct_samples(t, &parse_spec("auto").unwrap()).unwrap();
    assert!(log[1].contains("left raw"), "{log:?}");
}
