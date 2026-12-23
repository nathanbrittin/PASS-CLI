//! Colormaps and matrix rasterisation, shared by the CLI and web renderers.

/// Canonical names; the first is the default.
pub const COLORMAPS: [&str; 14] = [
    "viridis",
    "inferno",
    "magma",
    "plasma",
    "cividis",
    "turbo",
    "greys",
    "blues",
    "reds",
    "greens",
    "purples",
    "oranges",
    "darkblue",
    "blackyellow",
];

/// Evenly spaced stops of the two ramps colorous does not provide.
const DARKBLUE: [[u8; 3]; 5] = [[3, 7, 30], [13, 42, 94], [30, 90, 168], [86, 170, 222], [226, 247, 255]];
const BLACKYELLOW: [[u8; 3]; 3] = [[0, 0, 0], [128, 107, 0], [255, 235, 59]];

fn ramp(stops: &[[u8; 3]]) -> Vec<[u8; 3]> {
    (0..256)
        .map(|i| {
            let at = i as f32 / 255.0 * (stops.len() - 1) as f32;
            let low = (at as usize).min(stops.len() - 2);
            let t = at - low as f32;
            std::array::from_fn(|c| {
                let (a, b) = (f32::from(stops[low][c]), f32::from(stops[low + 1][c]));
                (a + (b - a) * t).round() as u8
            })
        })
        .collect()
}

fn sample(gradient: colorous::Gradient) -> Vec<[u8; 3]> {
    (0..256)
        .map(|i| {
            let c = gradient.eval_continuous(f64::from(i) / 255.0);
            [c.r, c.g, c.b]
        })
        .collect()
}

/// 256 RGB entries, low to high. Also accepts the v1 theme names
/// (classic, grayscale, jet, whitered, whiteblue, whitegreen, whiteorange, whitepurple).
pub fn lut(name: &str) -> Option<Vec<[u8; 3]>> {
    let gradient = match name.trim().to_ascii_lowercase().as_str() {
        "viridis" => colorous::VIRIDIS,
        "inferno" => colorous::INFERNO,
        "magma" => colorous::MAGMA,
        "plasma" => colorous::PLASMA,
        "cividis" => colorous::CIVIDIS,
        "turbo" | "jet" => colorous::TURBO,
        "greys" | "grayscale" => colorous::GREYS,
        "blues" | "classic" | "whiteblue" => colorous::BLUES,
        "reds" | "whitered" => colorous::REDS,
        "greens" | "whitegreen" => colorous::GREENS,
        "purples" | "whitepurple" => colorous::PURPLES,
        "oranges" | "whiteorange" => colorous::ORANGES,
        "darkblue" => return Some(ramp(&DARKBLUE)),
        "blackyellow" => return Some(ramp(&BLACKYELLOW)),
        _ => return None,
    };
    Some(sample(gradient))
}

/// RGBA bytes, one pixel per value. Scores map linearly over [0, 1]; NaN maps to 0.
pub fn rasterize(values: &[f32], lut: &[[u8; 3]]) -> Vec<u8> {
    let top = lut.len().saturating_sub(1) as f32;
    let mut out = Vec::with_capacity(values.len() * 4);
    for &v in values {
        // A NaN survives `clamp` and becomes index 0 in the cast.
        let index = (v.clamp(0.0, 1.0) * top + 0.5) as usize;
        let [r, g, b] = lut.get(index).copied().unwrap_or_default();
        out.extend_from_slice(&[r, g, b, 255]);
    }
    out
}
