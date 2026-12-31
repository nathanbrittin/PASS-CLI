//! ZIP writer with method "stored" (no compression, no dependencies, no ZIP64): the one-file export of the user's data
//! (docs/agenti/export-data.md). The page packs the files, the engine returns the archive; any unzip tool opens it.

/// Largest archive and entry count the plain (non-ZIP64) format can describe.
const MAX_ENTRIES: usize = u16::MAX as usize;
const MAX_BYTES: u64 = u32::MAX as u64;
/// 1980-01-01 00:00: the archive is deterministic (the date of the export is in the manifest).
const DOS_DATE: u16 = 0x0021;
/// General-purpose flag bit 11: names are UTF-8.
const FLAG_UTF8: u16 = 1 << 11;

const fn crc_table() -> [u32; 256] {
    let mut t = [0u32; 256];
    let mut i = 0;
    while i < 256 {
        let mut c = i as u32;
        let mut k = 0;
        while k < 8 {
            c = if c & 1 != 0 {
                0xEDB8_8320 ^ (c >> 1)
            } else {
                c >> 1
            };
            k += 1;
        }
        t[i] = c;
        i += 1;
    }
    t
}
static CRC_TABLE: [u32; 256] = crc_table();

/// CRC-32 (IEEE, the one of ZIP and PNG) taken piece by piece, for a stream that is never held whole (`zipstream`).
pub struct Crc32(u32);

impl Crc32 {
    pub const fn new() -> Self {
        Crc32(!0)
    }
    pub fn update(&mut self, data: &[u8]) {
        self.0 = data.iter().fold(self.0, |c, &b| {
            CRC_TABLE[((c ^ b as u32) & 0xFF) as usize] ^ (c >> 8)
        });
    }
    pub const fn value(&self) -> u32 {
        !self.0
    }
}

impl Default for Crc32 {
    fn default() -> Self {
        Self::new()
    }
}

/// CRC-32 (IEEE, the one of ZIP and PNG).
pub fn crc32(data: &[u8]) -> u32 {
    let mut c = Crc32::new();
    c.update(data);
    c.value()
}

// out of line: inlined at its 25 calls it takes 2 kB of every module that writes a zip
#[inline(never)]
fn u16le(o: &mut Vec<u8>, v: u16) {
    o.extend_from_slice(&v.to_le_bytes());
}
#[inline(never)]
fn u32le(o: &mut Vec<u8>, v: u32) {
    o.extend_from_slice(&v.to_le_bytes());
}

/// The archive holding `files` (name, bytes) in order, every entry stored. Errors (a message, not a key: the caller is the
/// export, which only builds names and sizes it controls): more than 65535 entries, a name over 65535 bytes, a total over 4 GiB.
pub fn zip_stored(files: &[(&str, &[u8])]) -> Result<Vec<u8>, String> {
    zip_with(files, None)
}

/// The deflate stream of an entry.
type Deflate = fn(&[u8]) -> Vec<u8>;

fn push_local_header(
    out: &mut Vec<u8>,
    name: &str,
    nl: u16,
    method: u16,
    crc: u32,
    packed: u32,
    size: u32,
) {
    u32le(out, 0x0403_4B50);
    u16le(out, 20);
    u16le(out, FLAG_UTF8);
    u16le(out, method);
    u16le(out, 0);
    u16le(out, DOS_DATE);
    u32le(out, crc);
    u32le(out, packed);
    u32le(out, size);
    u16le(out, nl);
    u16le(out, 0);
    out.extend_from_slice(name.as_bytes());
}

#[allow(clippy::too_many_arguments)]
fn push_central(
    central: &mut Vec<u8>,
    name: &str,
    nl: u16,
    method: u16,
    crc: u32,
    packed: u32,
    size: u32,
    offset: u32,
) {
    u32le(central, 0x0201_4B50);
    u16le(central, 20);
    u16le(central, 20);
    u16le(central, FLAG_UTF8);
    u16le(central, method);
    u16le(central, 0);
    u16le(central, DOS_DATE);
    u32le(central, crc);
    u32le(central, packed);
    u32le(central, size);
    u16le(central, nl);
    u16le(central, 0);
    u16le(central, 0);
    u16le(central, 0);
    u16le(central, 0);
    u32le(central, 0);
    u32le(central, offset);
    central.extend_from_slice(name.as_bytes());
}

fn finish_zip(out: &mut Vec<u8>, central: &[u8], count: usize) {
    let cd_offset = out.len() as u32;
    out.extend_from_slice(central);
    u32le(out, 0x0605_4B50);
    u16le(out, 0);
    u16le(out, 0);
    u16le(out, count as u16);
    u16le(out, count as u16);
    u32le(out, central.len() as u32);
    u32le(out, cd_offset);
    u16le(out, 0);
}

/// Writes a stored ZIP directly into one buffer, patching each local header after its writer runs so large entries need no second copy.
pub(crate) fn zip_stored_write(
    count: usize,
    reserve: usize,
    mut name_of: impl FnMut(usize) -> String,
    mut write_body: impl FnMut(usize, &mut Vec<u8>),
) -> Result<Vec<u8>, String> {
    if count > MAX_ENTRIES {
        return Err("zip: too many entries".into());
    }
    let mut out = Vec::with_capacity(reserve);
    let mut central = Vec::with_capacity(count.saturating_mul(64));
    for i in 0..count {
        let name = name_of(i);
        let nl = u16::try_from(name.len()).map_err(|_| "zip: name too long".to_string())?;
        let offset = out.len();
        if offset as u64 > MAX_BYTES {
            return Err("zip: archive over 4 GiB".into());
        }
        push_local_header(&mut out, &name, nl, 0, 0, 0, 0);
        let data_start = out.len();
        write_body(i, &mut out);
        if out.len() as u64 > MAX_BYTES {
            return Err("zip: archive over 4 GiB".into());
        }
        let size = (out.len() - data_start) as u32;
        let crc = crc32(&out[data_start..]);
        out[offset + 14..offset + 18].copy_from_slice(&crc.to_le_bytes());
        out[offset + 18..offset + 22].copy_from_slice(&size.to_le_bytes());
        out[offset + 22..offset + 26].copy_from_slice(&size.to_le_bytes());
        push_central(&mut central, &name, nl, 0, crc, size, size, offset as u32);
    }
    if out.len() as u64 + central.len() as u64 + 22 > MAX_BYTES {
        return Err("zip: archive over 4 GiB".into());
    }
    finish_zip(&mut out, &central, count);
    Ok(out)
}

/// `zip_stored`, with `deflate` for the entries it makes smaller. A function, not a flag: a module that writes only stored archives does not carry the deflate.
fn zip_with(files: &[(&str, &[u8])], deflate: Option<Deflate>) -> Result<Vec<u8>, String> {
    if files.len() > MAX_ENTRIES {
        return Err("zip: too many entries".into());
    }
    let total: u64 = files
        .iter()
        .map(|(n, d)| (n.len() + d.len()) as u64 * 2 + 100)
        .sum();
    if total > MAX_BYTES {
        return Err("zip: archive over 4 GiB".into());
    }
    // a deflated archive is a fraction of its data: room for all of it would only hold memory
    let mut out = Vec::with_capacity(if deflate.is_some() {
        0
    } else {
        total as usize / 2
    });
    let mut central = Vec::new();
    for (name, data) in files {
        let nl = u16::try_from(name.len()).map_err(|_| "zip: name too long".to_string())?;
        let crc = crc32(data);
        let offset = out.len() as u32;
        let size = data.len() as u32;
        let small = deflate.map(|f| f(data)).filter(|p| p.len() < data.len());
        let method = if small.is_some() { 8 } else { 0 };
        let held = small.as_deref().unwrap_or(data);
        let packed = held.len() as u32;
        push_local_header(&mut out, name, nl, method, crc, packed, size);
        out.extend_from_slice(held);
        push_central(&mut central, name, nl, method, crc, packed, size, offset);
    }
    finish_zip(&mut out, &central, files.len());
    Ok(out)
}

/// The files of a packed buffer (what the page hands over): per entry `u16 name length`, `u32 data length` (little endian), the name (UTF-8), the data.
pub fn unpack(packed: &[u8]) -> Result<Vec<(&str, &[u8])>, String> {
    let mut v = Vec::new();
    let mut p = 0usize;
    while p < packed.len() {
        let head = packed.get(p..p + 6).ok_or("zip: truncated entry")?;
        let nl = u16::from_le_bytes([head[0], head[1]]) as usize;
        let dl = u32::from_le_bytes([head[2], head[3], head[4], head[5]]) as usize;
        p += 6;
        let name = packed.get(p..p + nl).ok_or("zip: truncated name")?;
        let data = packed
            .get(p + nl..p + nl + dl)
            .ok_or("zip: truncated data")?;
        v.push((
            std::str::from_utf8(name).map_err(|_| "zip: name is not UTF-8")?,
            data,
        ));
        p += nl + dl;
    }
    Ok(v)
}

/// `unpack` + `zip_stored`: the whole archive from a packed buffer.
pub fn zip_packed(packed: &[u8]) -> Result<Vec<u8>, String> {
    zip_stored(&unpack(packed)?)
}

/// Packs entries into the buffer format of `unpack` (the inverse; the page reads the result of `unzip_packed`).
pub fn pack(files: &[(&str, &[u8])]) -> Vec<u8> {
    let mut out = Vec::new();
    for (n, d) in files {
        out.extend_from_slice(&(n.len() as u16).to_le_bytes());
        out.extend_from_slice(&(d.len() as u32).to_le_bytes());
        out.extend_from_slice(n.as_bytes());
        out.extend_from_slice(d);
    }
    out
}

fn le16(b: &[u8], p: usize) -> Result<usize, String> {
    b.get(p..p + 2)
        .map(|x| u16::from_le_bytes([x[0], x[1]]) as usize)
        .ok_or_else(|| "zip: truncated".to_string())
}
fn le32(b: &[u8], p: usize) -> Result<usize, String> {
    b.get(p..p + 4)
        .map(|x| u32::from_le_bytes([x[0], x[1], x[2], x[3]]) as usize)
        .ok_or_else(|| "zip: truncated".to_string())
}

/// A name that stays inside the archive: relative, no `..`, no backslash, no NUL, not empty.
fn safe_name(n: &str) -> bool {
    !n.is_empty()
        && !n.starts_with('/')
        && !n.contains('\\')
        && !n.contains('\0')
        && n.split('/').all(|c| c != "..")
}

/// The entries of an archive made of "stored" entries (what `zip_stored` writes, and any other tool's uncompressed ZIP without ZIP64): name and bytes, the CRC-32 of
/// every entry checked. Errors (a message): not a ZIP, compressed or encrypted entry, ZIP64, bad CRC, a name that leaves the archive, entries that share bytes.
pub fn unzip_stored(z: &[u8]) -> Result<Vec<(String, Vec<u8>)>, String> {
    unzip_with(z, None)
}

/// Unpacks a deflated entry (its bytes, its declared size, what the whole archive may still take).
type Inflate = fn(&[u8], usize, usize) -> Result<Vec<u8>, String>;

/// `unzip_stored`, with `inflate` for the compressed entries. A function, not a flag: a module that reads only stored archives does not carry the inflate.
fn unzip_with(z: &[u8], inflate: Option<Inflate>) -> Result<Vec<(String, Vec<u8>)>, String> {
    let lo = z.len().saturating_sub(22 + u16::MAX as usize);
    let end = (lo..=z.len().saturating_sub(22))
        .rev()
        .find(|&i| z.get(i..i + 4) == Some(&[0x50, 0x4B, 5, 6][..]))
        .ok_or("zip: no end record")?;
    let n = le16(z, end + 10)?;
    let mut p = le32(z, end + 16)?;
    let mut out = Vec::with_capacity(n);
    // the bytes of every entry, which a "stored" archive holds once: entries that share bytes would copy the archive many times over
    let mut spans = Vec::with_capacity(n);
    let mut total = 0usize;
    for _ in 0..n {
        if le32(z, p)? != 0x0201_4B50 {
            return Err("zip: bad central directory".into());
        }
        let (flags, method, crc, packed, size, nl, el, cl, off) = (
            le16(z, p + 8)?,
            le16(z, p + 10)?,
            le32(z, p + 16)?,
            le32(z, p + 20)?,
            le32(z, p + 24)?,
            le16(z, p + 28)?,
            le16(z, p + 30)?,
            le16(z, p + 32)?,
            le32(z, p + 42)?,
        );
        let inflate = inflate.filter(|_| method == 8);
        if (method != 0 && inflate.is_none()) || flags & 1 != 0 {
            return Err("zip: entry is compressed or encrypted".into());
        }
        // a stored entry has one size: the declared one, whatever the other field says
        let packed = if method == 0 { size } else { packed };
        if size == 0xFFFF_FFFF || packed == 0xFFFF_FFFF || off == 0xFFFF_FFFF {
            return Err("zip: ZIP64 is not supported".into());
        }
        let name = std::str::from_utf8(z.get(p + 46..p + 46 + nl).ok_or("zip: truncated")?)
            .map_err(|_| "zip: name is not UTF-8")?;
        if !safe_name(name) {
            return Err("zip: unsafe name".into());
        }
        if le32(z, off)? != 0x0403_4B50 {
            return Err("zip: bad local header".into());
        }
        let start = off + 30 + le16(z, off + 26)? + le16(z, off + 28)?;
        let data = start
            .checked_add(packed)
            .and_then(|e| z.get(start..e))
            .ok_or("zip: truncated data")?;
        spans.push((off, start + packed));
        let data = match inflate {
            Some(f) => f(data, size, deflated::MOST - total.min(deflated::MOST))?,
            None => data.to_vec(),
        };
        total += data.len();
        if crc32(&data) as usize != crc {
            return Err("zip: CRC mismatch".into());
        }
        out.push((name.to_string(), data));
        p += 46 + nl + el + cl;
    }
    crate::sortc::slice_ord(&mut spans);
    if spans.windows(2).any(|w| w[1].0 < w[0].1) {
        return Err("zip: entries overlap".into());
    }
    Ok(out)
}

/// `unzip_stored` into the packed buffer of `unpack`.
pub fn unzip_packed(z: &[u8]) -> Result<Vec<u8>, String> {
    let files = unzip_stored(z)?;
    Ok(pack(
        &files
            .iter()
            .map(|(n, d)| (n.as_str(), d.as_slice()))
            .collect::<Vec<_>>(),
    ))
}

mod deflated;
pub use deflated::{unzip, zip_deflated};

#[cfg(test)]
mod tests;
