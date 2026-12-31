use super::*;
use base64::Engine;

fn b64(b: &[u8]) -> String {
    base64::engine::general_purpose::STANDARD.encode(b)
}

fn answer() -> String {
    let t: Vec<u8> = [0.0f32, 2.0, 8.0, 1.0]
        .iter()
        .flat_map(|v| v.to_le_bytes())
        .collect();
    format!(
        "{{\"rt0\":0,\"rt1\":4,\"hr\":false,\"sampled\":\"{}\",\"channels\":[{{\"mz\":150.5,\"height\":8,\"data\":\"{}\"}}]}}",
        b64(&[1, 1, 1, 1]),
        b64(&t)
    )
}

#[test]
fn the_answer_draws_its_channels() {
    let s = from_answer(&answer()).unwrap();
    assert!(s.starts_with("<svg") && s.contains("150.5") && s.contains("8.00e+0"));
}

#[test]
fn a_bad_answer_is_a_value_error() {
    assert!(from_answer("{}").is_err());
    assert!(from_answer("[").is_err());
}

#[test]
fn an_answer_without_channels_has_nothing_to_draw() {
    let s = "{\"rt0\":0,\"rt1\":4,\"channels\":[]}";
    assert!(from_answer(s).is_err());
}
