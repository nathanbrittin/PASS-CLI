use super::{read, Narrow, WIDE};

#[test]
#[allow(clippy::cast_possible_truncation)] // every value is one of 32 bits
fn widened_bytes_are_those_of_the_64_bit_array() {
    let values: Vec<f32> = (0..1500).map(|i| i as f32 * 0.37 + 100.0).collect();
    let mut file = vec![7u8; 12];
    file.extend(values.iter().flat_map(|v| v.to_le_bytes()));
    let wide: Vec<u8> = values
        .iter()
        .flat_map(|&v| f64::from(v).to_le_bytes())
        .collect();
    let all = [Narrow {
        at: WIDE,
        real: 12,
        n: 1500,
    }];
    // whole, and requests that cut a value
    for (from, len) in [(0, wide.len()), (3, 5), (4093, 7000), (11_992, 8), (8, 0)] {
        let mut got = vec![0; len];
        read(&mut file, &all, WIDE + from as u64, &mut got).unwrap();
        assert_eq!(got, &wide[from..from + len], "{from}+{len}");
    }
    let mut past = [0; 16];
    let e = read(&mut file, &all, WIDE + 11_992, &mut past).unwrap_err();
    assert_eq!(e.key, "error.badIndex");
}
