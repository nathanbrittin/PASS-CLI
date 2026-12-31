//! The optical matrix (DAD / PDA) of a sample as one block of bytes, little-endian: the `sciex` module sends it (`encode_dad`), the engine reads it (`decode_dad`) when a route
//! needs the whole matrix (`/api/pdasub`). `u32 time points, u32 channels, f64 start nm, f64 stop nm, f64 step nm, f64 duration`; `f64 time[n]`, `f64 twc[n]`,
//! `f64 nm[channels]`, `f32 matrix[n * channels]` (row-major, mAU).
use super::guasto;
use crate::error::Result;
use crate::wiff::dad::DadData;

const HEAD: usize = 40;

/// The matrix as bytes.
pub fn encode_dad(d: &DadData) -> Vec<u8> {
    let (n, k) = (d.time_min.len(), d.wavelengths_nm.len());
    let mut o = Vec::with_capacity(HEAD + 8 * (2 * n + k) + 4 * d.matrix_mau.len());
    o.extend_from_slice(&super::u32_di(n).to_le_bytes());
    o.extend_from_slice(&super::u32_di(k).to_le_bytes());
    for v in [d.wl_start_nm, d.wl_stop_nm, d.wl_step_nm, d.duration_min] {
        o.extend_from_slice(&v.to_le_bytes());
    }
    super::column(
        &mut o,
        d.time_min
            .iter()
            .chain(&d.twc_mau)
            .chain(&d.wavelengths_nm)
            .copied(),
    );
    for v in &d.matrix_mau {
        o.extend_from_slice(&v.to_le_bytes());
    }
    o
}

fn f64s(b: &[u8]) -> Vec<f64> {
    b.chunks_exact(8).map(super::f64_di).collect()
}

/// The matrix of a block written by `encode_dad`; a block of another size is `err.module.reply`.
pub fn decode_dad(b: &[u8]) -> Result<DadData> {
    let bad = || guasto("dad");
    let word = |at: usize| {
        b.get(at..at + 4)
            .map(|w| u32::from_le_bytes([w[0], w[1], w[2], w[3]]) as usize)
    };
    let (n, k) = (word(0).ok_or_else(bad)?, word(4).ok_or_else(bad)?);
    let len = n
        .checked_mul(k)
        .and_then(|m| m.checked_mul(4))
        .and_then(|m| m.checked_add(8usize.checked_mul(n.checked_mul(2)?.checked_add(k)?)?))
        .and_then(|m| m.checked_add(HEAD));
    if len != Some(b.len()) {
        return Err(bad());
    }
    let head = f64s(&b[8..HEAD]);
    let nums = f64s(&b[HEAD..HEAD + 8 * (2 * n + k)]);
    let matrix = b[HEAD + 8 * (2 * n + k)..]
        .chunks_exact(4)
        .map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]]))
        .collect();
    Ok(DadData {
        time_min: nums[..n].to_vec(),
        twc_mau: nums[n..2 * n].to_vec(),
        wavelengths_nm: nums[2 * n..].to_vec(),
        wl_start_nm: head[0],
        wl_stop_nm: head[1],
        wl_step_nm: head[2],
        duration_min: head[3],
        matrix_mau: matrix,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_matrix_survives_the_transport() {
        let d = DadData {
            time_min: vec![0.0, 0.5, 1.0],
            twc_mau: vec![1.0, 2.5, 3.0],
            wavelengths_nm: vec![200.0, 202.0],
            wl_start_nm: 200.0,
            wl_stop_nm: 202.0,
            wl_step_nm: 2.0,
            duration_min: 1.0,
            matrix_mau: vec![0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
        };
        let b = encode_dad(&d);
        assert_eq!(decode_dad(&b).unwrap(), d);
        assert!(decode_dad(&b[..b.len() - 1]).is_err());
        assert!(decode_dad(&[]).is_err());
    }
}
