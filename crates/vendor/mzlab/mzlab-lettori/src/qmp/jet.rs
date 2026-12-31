//! Read the measurement history of a Jet 4 QMP file. Only the 29-column
//! history schema is supported. Ignore pages belonging to other tables.
use std::collections::HashSet;

const PAGE: usize = 4096;

fn u16_at(data: &[u8], at: usize) -> Option<usize> {
    Some(u16::from_le_bytes(data.get(at..at + 2)?.try_into().ok()?) as usize)
}

fn word(data: &[u8], at: usize) -> Option<u32> {
    Some(u32::from_le_bytes(data.get(at..at + 4)?.try_into().ok()?))
}

fn history(page: &[u8]) -> bool {
    if page[0] != 2 || u16_at(page, 45) != Some(29) {
        return false;
    }
    // Column names in a Jet 4 table definition are length-prefixed UTF-16LE.
    // Skip the table header, real index descriptors and column descriptors.
    let Some(indexes) = word(page, 51).filter(|&n| n <= 256) else {
        return false;
    };
    let indexes = indexes as usize;
    let mut pos = 63 + 12 * indexes + 25 * 29;
    for index in 0..29 {
        let Some(len) = u16_at(page, pos) else {
            return false;
        };
        pos += 2;
        let Some(name) = page.get(pos..pos + len) else {
            return false;
        };
        pos += len;
        let expected = match index {
            0 => "MeasureDataHistoryID",
            1 => "DeviceComponentDataID",
            26 => "MeasureDataHistoryZDataBlob",
            27 => "MeasureDataHistoryYDataBlob",
            28 => "MeasureDataHistoryXDataBlob",
            _ => continue,
        };
        if !name
            .iter()
            .copied()
            .eq(expected.encode_utf16().flat_map(u16::to_le_bytes))
        {
            return false;
        }
    }
    true
}

fn row(page: &[u8], i: usize) -> Option<&[u8]> {
    let count = u16_at(page, 12)?;
    if i >= count || count > (PAGE - 14) / 2 {
        return None;
    }
    let offset = 14 + i * 2;
    let start = u16_at(page, offset)?;
    let end = if i == 0 {
        PAGE
    } else {
        u16_at(page, offset - 2)? & 0x1fff
    };
    if start < 14 + count * 2 {
        return None;
    }
    page.get(start..end)
}

/// The last four bytes are the null bitmap, preceded by the variable
/// column count and the offsets in reverse order, including the end.
fn field(record: &[u8], index: usize) -> Option<&[u8]> {
    let count = record.len().checked_sub(6)?;
    if u16_at(record, 0)? != 29 || u16_at(record, count)? != 10 || index >= 10 {
        return None;
    }
    let table = count.checked_sub(22)?;
    let off = count - (index + 1) * 2;
    let start = u16_at(record, off)?;
    let end = u16_at(record, off - 2)?;
    if start < 80 || end > table {
        return None;
    }
    record.get(start..end)
}

fn blob(file: &[u8], value: &[u8], size: usize) -> Option<Vec<u8>> {
    let header = word(value, 0)?;
    if (header & 0x3fff_ffff) as usize != size || size > file.len() {
        return None;
    }
    if header >> 30 == 2 {
        return (value.len() == 12 + size).then(|| value[12..].to_vec());
    }
    if header >> 30 > 1 || value.len() != 12 {
        return None;
    }
    let mut id = word(value, 4)?;
    let mut seen = HashSet::new();
    let mut bytes = Vec::new();
    while id != 0 {
        let at = ((id >> 8) as usize).checked_mul(PAGE)?;
        let page = file.get(at..)?.get(..(file.len() - at).min(PAGE))?;
        if page.first()? != &1 || page.get(4..8)? != b"LVAL" || !seen.insert(id) {
            return None;
        }
        let chunk = row(page, (id & 255) as usize)?;
        let data = if header >> 30 == 1 {
            id = 0;
            chunk
        } else {
            id = word(chunk, 0)?;
            &chunk[4..]
        };
        if data.is_empty() || data.len() > size - bytes.len() {
            return None;
        }
        bytes.extend_from_slice(data);
    }
    (bytes.len() == size).then_some(bytes)
}

pub(super) struct Block {
    pub component: u32,
    pub mass: Option<f64>,
    pub unit: usize,
    pub points: Vec<(i64, f64)>,
}

fn block(file: &[u8], record: &[u8]) -> Option<Block> {
    let n = word(record, 56)? as usize;
    if n == 0 || word(record, 68)? as usize != n {
        return None;
    }
    let mass = match word(record, 44)? {
        0 => None,
        1 => Some(f64::from_le_bytes(
            blob(file, field(record, 7)?, 8)?.try_into().ok()?,
        )),
        _ => return None,
    };
    if mass.is_some_and(|m| !m.is_finite() || m < 0.0)
        || u16_at(record, 66)? != 11
        || u16_at(record, 78)? != 3
    {
        return None;
    }
    let bytes = n.checked_mul(8)?;
    let time = blob(file, field(record, 9)?, bytes)?;
    let signal = blob(file, field(record, 8)?, bytes)?;
    let mut points = Vec::with_capacity(n);
    for (x, y) in time.chunks_exact(8).zip(signal.chunks_exact(8)) {
        let ticks = i64::from_le_bytes(x.try_into().ok()?);
        let value = f64::from_le_bytes(y.try_into().ok()?);
        if !value.is_finite() || ticks < 0 {
            return None;
        }
        points.push((ticks, value));
    }
    Some(Block {
        component: word(record, 6)?,
        unit: u16_at(record, 62)?,
        mass,
        points,
    })
}

// Jet 4 stores a row pointer to the table's owned-page map at byte 55.
// An allocated page beyond EOF is evidence even if the row count is stale.
// Allocation alone cannot identify a component or the number of lost rows.
fn beyond(bits: &[u8], start: u64, pages: u64) -> bool {
    bits.iter()
        .rposition(|&b| b != 0)
        .is_some_and(|i| start + i as u64 * 8 + u64::from(7 - bits[i].leading_zeros()) >= pages)
}

fn missing_page(file: &[u8], table: &[u8]) -> Option<bool> {
    let pointer = word(table, 55)?;
    if pointer == 0 {
        return Some(false);
    }
    let pages = (file.len() / PAGE) as u64;
    let mut data = file.chunks_exact(PAGE);
    let map = row(data.nth((pointer >> 8) as usize)?, (pointer & 255) as usize)?;
    match *map.first()? {
        0 => Some(beyond(map.get(5..)?, word(map, 1)?.into(), pages)),
        1 => {
            for (i, entry) in map[1..].chunks_exact(4).enumerate() {
                let number = word(entry, 0)? as usize;
                if number == 0 {
                    continue;
                }
                let bitmap = file.chunks_exact(PAGE).nth(number)?;
                let start = (i * (PAGE - 4) * 8) as u64;
                if bitmap[0] != 5 || beyond(&bitmap[4..], start, pages) {
                    return Some(true);
                }
            }
            Some(false)
        }
        _ => None,
    }
}

#[derive(Default)]
pub(super) struct History {
    pub blocks: Vec<Block>,
    pub lost: usize,
    pub damaged: HashSet<u32>,
}

pub(super) fn read(file: &[u8], limit: usize) -> Option<History> {
    if file.get(..20)? != b"\x00\x01\x00\x00Standard Jet DB\x00" || word(file, 20)? != 1 {
        return None;
    }
    let table = file.chunks_exact(PAGE).position(history)?;
    let definition = &file[table * PAGE..][..PAGE];
    let declared = word(definition, 16)? as usize;
    let cut = !file.len().is_multiple_of(PAGE) || missing_page(file, definition) != Some(false);
    let mut result = History::default();
    let mut left = limit;

    for page in file.chunks(PAGE) {
        if page[0] != 1 || word(page, 4) != Some(table as u32) {
            continue;
        }
        let count = u16_at(page, 12).unwrap_or_default();
        if count > (PAGE - 14) / 2 {
            result.lost += 1;
            continue;
        }
        for i in 0..count {
            let Some(offset) = u16_at(page, 14 + i * 2) else {
                break;
            };
            if offset & 0x8000 != 0 {
                continue;
            }
            let record = row(page, i);
            if record
                .and_then(|r| word(r, 56))
                .is_some_and(|n| n as usize > left)
            {
                return None;
            }
            if let Some(b) = record.and_then(|r| block(file, r)) {
                left -= b.points.len();
                result.blocks.push(b);
            } else {
                result.lost += 1;
                // Rows grow backwards. Even a cut first row can retain its
                // fixed header, and later slots may still be complete.
                let end = if i == 0 {
                    PAGE
                } else {
                    u16_at(page, 12 + i * 2)? & 0x1fff
                };
                if offset >= 14 + count * 2
                    && end <= PAGE
                    && let Some(prefix) = page.get(offset..end.min(page.len()))
                    && u16_at(prefix, 0) == Some(29)
                    && word(prefix, 44) == Some(0)
                    && let Some(id) = word(prefix, 6)
                {
                    result.damaged.insert(id);
                }
            }
        }
    }
    result.lost = result
        .lost
        .max(declared.saturating_sub(result.blocks.len()))
        .max(usize::from(cut));
    Some(result)
}

#[cfg(test)]
mod tests;
