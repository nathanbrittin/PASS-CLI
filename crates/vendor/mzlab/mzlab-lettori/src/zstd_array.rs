//! The values of an mzML array compressed with zstd: plain (MS:1003780), byte-shuffled (MS:1003781) or with a dictionary (MS:1003782).
//! The reader of these mzML (`open::np_rewrite`) and the mzPeak writer (`mzpeak_write::decode`) call `values`.
use mzlab_core::error::{Error, Result};

/// The term `acc` when `values` decodes it; Numpress followed by zstd is an error.
pub fn term(acc: &str) -> Result<&'static str> {
    ["MS:1003780", "MS:1003781", "MS:1003782"]
        .into_iter()
        .find(|t| *t == acc)
        .ok_or_else(|| Error::new("err.file.mzmlCompression").with("term", acc))
}

/// The bytes of the `expected` values of `width` bytes in the zstd frame `packed`, coded as the term `acc` says; never more than `most` bytes.
pub fn values(
    packed: &[u8],
    acc: &str,
    width: usize,
    expected: usize,
    most: u64,
) -> Result<Vec<u8>> {
    term(acc)?;
    // an array holds what the spectrum declares; when it declares nothing, no more than the limit of the run
    let cap = match expected.saturating_mul(width) {
        0 => most,
        n => (n as u64).min(most),
    };
    let dictionary_coded = acc == "MS:1003782";
    // A dictionary can contain one value per point plus its indices.
    let bound = if dictionary_coded {
        cap.saturating_mul(2).saturating_add(16).min(most)
    } else {
        cap
    };
    let raw = crate::zstd_hook::unpack(packed, bound)?;
    if dictionary_coded {
        dictionary(&raw, width, expected, cap)
    } else if acc == "MS:1003781" {
        expand_planes(&raw, width, None, expected, cap)
    } else {
        Some(raw)
    }
    .ok_or_else(|| Error::new("err.file.xml").with("detail", "invalid shuffled array"))
}

/// mzML stores each byte position as a plane, including dictionary indices.
/// Read directly from the planes to avoid a second copy of the dictionary.
#[inline(never)]
fn expand_planes(
    values: &[u8],
    width: usize,
    indices: Option<(&[u8], usize)>,
    expected: usize,
    cap: u64,
) -> Option<Vec<u8>> {
    let entries = values.len() / width;
    let count = match indices {
        Some((bytes, w)) if bytes.len().is_multiple_of(w) => bytes.len() / w,
        Some(_) => return None,
        None => entries,
    };
    let len = count.checked_mul(width)?;
    if entries * width != values.len() || len as u64 > cap || (expected != 0 && count != expected) {
        return None;
    }
    let mut result = Vec::new();
    result.try_reserve_exact(len).ok()?;
    for i in 0..count {
        let j = if let Some((bytes, w)) = indices {
            let mut index = [0; 8];
            for k in 0..w {
                index[k] = bytes[k * count + i];
            }
            usize::try_from(u64::from_le_bytes(index)).ok()?
        } else {
            i
        };
        if j >= entries {
            return None;
        }
        for k in 0..width {
            result.push(values[k * entries + j]);
        }
    }
    Some(result)
}

#[inline(never)]
fn index_width(n: u64) -> usize {
    match n {
        0..=255 => 1,
        256..=65535 => 2,
        65536..=4294967295 => 4,
        _ => 8,
    }
}

/// MS:1003782 has two little-endian u64 fields before the two shuffled arrays.
fn dictionary(raw: &[u8], width: usize, expected: usize, cap: u64) -> Option<Vec<u8>> {
    if raw.is_empty() && expected == 0 {
        return Some(Vec::new());
    }
    let header = raw.get(..16)?;
    let offset = usize::try_from(u64::from_le_bytes(header[..8].try_into().ok()?)).ok()?;
    let n = u64::from_le_bytes(header[8..].try_into().ok()?);
    let values = raw.get(16..offset)?;
    let bytes = &raw[offset..];
    if n.checked_mul(width as u64) != Some(values.len() as u64) || (n == 0) != bytes.is_empty() {
        return None;
    }
    // Writers differ at 255/256 and 65535/65536. Only accept alternate
    // widths when the actual length and the declared count agree exactly.
    let mut w = index_width(n);
    if expected > 0 && bytes.len().is_multiple_of(expected) {
        let actual = bytes.len() / expected;
        if actual == index_width(n.saturating_sub(1)) || actual == index_width(n + 1) {
            w = actual;
        }
    }
    expand_planes(values, width, Some((bytes, w)), expected, cap)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dictionary_indices_have_their_own_planes() {
        let mut raw = (16u64 + 256 * 4).to_le_bytes().to_vec();
        raw.extend(256u64.to_le_bytes());
        raw.extend(0..=255u8);
        raw.resize(16 + 256 * 4, 0);
        raw.extend([255, 0, 3, 0, 0, 0]);
        let expected = [255u8, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 0];
        assert_eq!(dictionary(&raw, 4, 3, 12).unwrap(), expected);
        assert!(dictionary(&raw, 4, 3, 11).is_none());
        raw.pop();
        raw.pop();
        raw.pop();
        assert_eq!(dictionary(&raw, 4, 3, 12).unwrap(), expected);
        assert!(expand_planes(&[0; 7], 4, None, 2, 8).is_none());
        assert!(dictionary(&[0; 16], 4, 0, 8).is_none());
        assert_eq!(
            dictionary(&16u128.to_le_bytes(), 4, 0, 8).unwrap(),
            Vec::<u8>::new()
        );
    }
}
