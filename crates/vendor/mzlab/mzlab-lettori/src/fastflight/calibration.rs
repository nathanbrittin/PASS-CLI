//! From the channel to m/z. The run does not hold the calibration: it is a text of the user, `NAME.mzcal`, beside the data (docs/agenti/fastflight.md).

#[derive(Debug, Clone, PartialEq)]
pub(super) enum Calibration {
    /// √(m/z) = a + b · channel, the law of a flight tube.
    Flight(f64, f64),
    /// Coefficients from the highest power down.
    Polynomial(Vec<f64>),
}

const POLYNOMIAL: &str = "polynomial";

impl Calibration {
    /// Lines `channel m/z`, or one line `polynomial c4 c3 c2 c1 c0`. `#` starts a comment. `None` when a line is neither, or the points do not make a curve.
    pub(super) fn read(text: &str) -> Option<Calibration> {
        let text = text.trim_start_matches('\u{feff}');
        let lines = text.lines().map(|l| l.split('#').next().unwrap_or(""));
        let mut points = Vec::new();
        for l in lines.filter(|l| !l.trim().is_empty()) {
            let mut words = l
                .split(|c: char| c.is_whitespace() || c == ';')
                .filter(|w| !w.is_empty())
                .peekable();
            let named = words.next_if(|w| w.eq_ignore_ascii_case(POLYNOMIAL));
            let numbers: Option<Vec<f64>> = words
                .map(|w| w.parse().ok().filter(|v: &f64| v.is_finite()))
                .collect();
            let numbers = numbers?;
            if named.is_some() {
                return (points.is_empty() && numbers.len() > 1)
                    .then_some(Calibration::Polynomial(numbers));
            }
            match numbers[..] {
                [channel, mz] if mz > 0.0 && channel >= 0.0 => points.push((channel, mz.sqrt())),
                _ => return None,
            }
        }
        line(&points)
    }

    /// `None` where the curve gives no mass.
    pub(super) fn mz(&self, channel: u32) -> Option<f64> {
        let x = f64::from(channel);
        let m = match self {
            Calibration::Flight(a, b) => {
                let root = a + b * x;
                if root <= 0.0 {
                    return None;
                }
                root * root
            }
            Calibration::Polynomial(c) => c.iter().fold(0.0, |sum, c| sum * x + c),
        };
        (m > 0.0 && m.is_finite()).then_some(m)
    }
}

/// Whether the masses of these channels grow, from the first that has one.
pub(super) fn grows(calibration: &Calibration, channels: impl Iterator<Item = u32>) -> bool {
    let masses: Vec<Option<f64>> = channels.map(|c| calibration.mz(c)).collect();
    let from = masses.iter().take_while(|m| m.is_none()).count();
    let rest = &masses[from..];
    !rest.is_empty() && rest.iter().all(Option::is_some) && rest.windows(2).all(|w| w[0] < w[1])
}

/// The least squares line of the roots.
fn line(points: &[(f64, f64)]) -> Option<Calibration> {
    let n = points.len() as f64;
    let mean = |f: fn(&(f64, f64)) -> f64| points.iter().map(f).sum::<f64>() / n;
    let (x, y) = (mean(|p| p.0), mean(|p| p.1));
    let (mut over, mut under) = (0.0, 0.0);
    for p in points {
        over += (p.0 - x) * (p.1 - y);
        under += (p.0 - x) * (p.0 - x);
    }
    let slope = over / under;
    (points.len() > 1 && slope.is_finite() && slope > 0.0)
        .then_some(Calibration::Flight(y - slope * x, slope))
}
