//! An integer power with the same bits on every platform. `f64::powi` with an exponent known only at run time goes through a routine of the platform:
//! repeated squaring on Linux, macOS and in the `.wasm`, `pow` on Windows, one unit in the last place apart (#9743).

/// `x` to the `n`, by repeated squaring.
pub fn pow_int(mut x: f64, mut n: u32) -> f64 {
    let mut r = 1.0;
    loop {
        if n & 1 == 1 {
            r *= x;
        }
        n >>= 1;
        if n == 0 {
            return r;
        }
        x *= x;
    }
}

#[cfg(test)]
mod tests {
    use super::pow_int;

    #[test]
    fn the_power_is_the_product_of_the_squares() {
        assert_eq!(pow_int(0.3, 0), 1.0);
        assert_eq!(pow_int(-3.0, 5), -243.0);
        let (x, x2) = (0.9893_f64, 0.9893_f64 * 0.9893);
        let x4 = x2 * x2;
        assert_eq!(pow_int(x, 7).to_bits(), (x * x2 * x4).to_bits());
        assert_eq!(pow_int(x, 40).to_bits(), {
            let x8 = x4 * x4;
            let x16 = x8 * x8;
            (x8 * (x16 * x16)).to_bits()
        });
    }
}
