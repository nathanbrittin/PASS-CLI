//! The ridgeline of the map cascade as SVG text, so the figure is the same bytes on the site, in the app and in the CLI (`api/mapcascade&fig=svg`,
//! `trace cascade --figure`). Same layout as the page's canvas: lowest m/z at the bottom, one height scale, the m/z on the left of each line, its
//! height on the right, RT ticks below. Written directly (no scene encoder): the engine .wasm carries only these few lines.

pub const WIDTH: u32 = 1100;
pub const HEIGHT: u32 = 760;
const INK: &str = "#222";
const LINE: &str = "#888";
const ACCENT: &str = "#1f6fb2";
const SIZE: &str = "12";
const SIDE: f64 = 78.0;
const TOP: f64 = 10.0;
const BOTTOM: f64 = 44.0;
const TICKS: usize = 6;

/// One channel of the cascade: its m/z, the height of its highest cell and its trace over the RT cells.
pub struct Ridge<'a> {
    pub mz: f64,
    pub height: f64,
    pub trace: &'a [f32],
}

/// What the figure needs of the route's answer.
pub struct Cascade<'a> {
    pub rt0: f64,
    pub rt1: f64,
    pub hr: bool,
    /// One byte per RT cell, non-zero where a scan fell; `None` draws every cell.
    pub sampled: Option<&'a [u8]>,
    pub ridges: &'a [Ridge<'a>],
}

/// `v` with `dec` decimals by integer arithmetic: the float formatter would grow the engine .wasm (a size limit).
fn fixed(v: f64, dec: u32) -> String {
    let k = 10u64.pow(dec);
    let s = libm::round(libm::fabs(v) * k as f64) as u64;
    let sign = if v < 0.0 && s > 0 { "-" } else { "" };
    if dec == 0 {
        return format!("{sign}{s}");
    }
    format!("{sign}{}.{:0w$}", s / k, s % k, w = dec as usize)
}

/// Decimals of the RT ticks `step` min apart: a narrow window never repeats a number (the page's `rtDecimals`).
fn rt_decimals(step: f64) -> u32 {
    match step {
        s if s >= 0.5 => 1,
        s if s >= 0.05 => 2,
        s if s >= 0.005 => 3,
        _ => 4,
    }
}

/// The text `v` with three significant digits, like the page's `toExponential(2)` (by integer arithmetic: the float exponent formatter would grow the engine .wasm).
fn exp2(v: f64) -> String {
    if v.is_nan() || v <= 0.0 || v.is_infinite() {
        return "0.00e+0".to_string();
    }
    let mut e = libm::floor(libm::log10(v)) as i32;
    let mut m = libm::round(v / libm::pow(10.0, f64::from(e)) * 100.0) as u32;
    if m >= 1000 {
        m /= 10;
        e += 1;
    } else if m < 100 {
        m *= 10;
        e -= 1;
    }
    format!(
        "{}.{:02}e{}{}",
        m / 100,
        m % 100,
        if e < 0 { '-' } else { '+' },
        e.abs()
    )
}

/// The cascade has no channel to draw.
#[derive(Debug)]
pub struct Empty;

/// One `<polyline>` of the points `pts`, in the colour and width given.
fn polyline(out: &mut String, pts: &[(f64, f64)], width: &str, colour: &str) {
    out.push_str("<polyline fill=\"none\" stroke=\"");
    out.push_str(colour);
    out.push_str("\" stroke-width=\"");
    out.push_str(width);
    out.push_str("\" points=\"");
    for (x, y) in pts {
        out.push_str(&format!("{},{} ", fixed(*x, 1), fixed(*y, 1)));
    }
    out.push_str("\"/>\n");
}

/// One `<text>` at (x, y); `anchor` is `start`, `middle` or `end`. The texts are numbers and one fixed title: nothing to escape.
fn label(out: &mut String, at: (f64, f64), anchor: &str, text: &str) {
    out.push_str(&format!(
        "<text x=\"{}\" y=\"{}\" font-size=\"{SIZE}\" font-family=\"sans-serif\" fill=\"{INK}\" text-anchor=\"{anchor}\">{text}</text>\n",
        fixed(at.0, 1),
        fixed(at.1, 1)
    ));
}

/// The SVG of the cascade: plain text, the same bytes on the site, in the app and in the CLI.
pub fn svg(c: &Cascade<'_>) -> Result<String, Empty> {
    let (w, h) = (f64::from(WIDTH), f64::from(HEIGHT));
    let n = c.ridges.len();
    if n == 0 {
        return Err(Empty);
    }
    let nrt = c.ridges[0].trace.len().max(1);
    let step = (h - TOP - BOTTOM) / (n as f64 + 0.6);
    let amp = step * 1.6;
    let top1 = c.ridges.iter().map(|r| r.height).fold(0.0, f64::max);
    let top1 = if top1 > 0.0 { top1 } else { 1.0 };
    let x = |i: usize| SIDE + (w - 2.0 * SIDE) * (i as f64 + 0.5) / nrt as f64;
    let dec = if c.hr { 4 } else { 1 };
    let axis = h - BOTTOM;
    let mut o = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{WIDTH}\" height=\"{HEIGHT}\" viewBox=\"0 0 {WIDTH} {HEIGHT}\">\n<rect width=\"{WIDTH}\" height=\"{HEIGHT}\" fill=\"#fff\"/>\n"
    );
    polyline(&mut o, &[(SIDE, axis), (w - SIDE, axis)], "1", LINE);
    let places = rt_decimals((c.rt1 - c.rt0) / TICKS as f64);
    for t in 0..=TICKS {
        let rt = c.rt0 + (c.rt1 - c.rt0) * t as f64 / TICKS as f64;
        let px = SIDE + (w - 2.0 * SIDE) * t as f64 / TICKS as f64;
        label(&mut o, (px, axis + 16.0), "middle", &fixed(rt, places));
    }
    label(&mut o, (w / 2.0, h - 6.0), "middle", "Retention time (min)");
    for (k, r) in c.ridges.iter().enumerate() {
        let base = axis - k as f64 * step;
        let pts: Vec<(f64, f64)> = r
            .trace
            .iter()
            .enumerate()
            .filter(|(i, _)| {
                c.sampled
                    .is_none_or(|s| s.get(*i).copied().unwrap_or(0) != 0)
            })
            .map(|(i, &v)| (x(i), base - f64::from(v) / top1 * amp))
            .collect();
        match pts.len() {
            0 => {}
            1 => polyline(
                &mut o,
                &[(pts[0].0 - 1.5, pts[0].1), (pts[0].0 + 1.5, pts[0].1)],
                "3",
                ACCENT,
            ),
            _ => polyline(&mut o, &pts, "1.2", ACCENT),
        }
        polyline(&mut o, &[(SIDE, base), (w - SIDE, base)], "0.5", LINE);
        label(&mut o, (SIDE - 6.0, base - 2.0), "end", &fixed(r.mz, dec));
        label(
            &mut o,
            (w - SIDE + 6.0, base - 2.0),
            "start",
            &exp2(r.height),
        );
    }
    o.push_str("</svg>\n");
    Ok(o)
}

/// The figure of the picked columns of a row-major `nrt x nmz` grid: `centre(col)` is the m/z of a column, `rt` the span of the rows.
pub fn from_grid(
    m: &[f32],
    dims: (usize, usize),
    picks: &[super::Pick],
    centre: &dyn Fn(usize) -> f64,
    rt: (f64, f64),
    hr: bool,
    sampled: &[u8],
) -> Result<String, Empty> {
    let (nrt, nmz) = dims;
    let traces: Vec<Vec<f32>> = picks
        .iter()
        .map(|p| (0..nrt).map(|i| m[i * nmz + p.col]).collect())
        .collect();
    let ridges: Vec<Ridge<'_>> = picks
        .iter()
        .zip(&traces)
        .map(|(p, t)| Ridge {
            mz: centre(p.col),
            height: f64::from(p.height),
            trace: t,
        })
        .collect();
    svg(&Cascade {
        rt0: rt.0,
        rt1: rt.1,
        hr,
        sampled: Some(sampled),
        ridges: &ridges,
    })
}

#[cfg(test)]
#[path = "figure_tests.rs"]
mod tests;
