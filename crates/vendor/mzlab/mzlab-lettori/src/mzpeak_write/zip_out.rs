//! The archive as a stream: stored members, each with its CRC-32 and its SHA-512 taken while the bytes pass. Nothing is written twice and nothing seeks.
use std::io::{Result, Write};

use mzlab_core::zip::Crc32;
use mzlab_core::zipstream::{central_directory, descriptor, local_header, Member, ZIP64_AT};
use sha2::{Digest, Sha512};

pub struct Archive<'a> {
    out: &'a mut dyn Write,
    pos: u64,
    members: Vec<Member>,
    open: Option<(Crc32, Sha512)>,
    wide: bool,
}

impl<'a> Archive<'a> {
    pub fn new(out: &'a mut dyn Write) -> Archive<'a> {
        Archive {
            out,
            pos: 0,
            members: Vec::new(),
            open: None,
            wide: false,
        }
    }

    fn put(&mut self, b: &[u8]) -> Result<()> {
        self.out.write_all(b)?;
        self.pos += b.len() as u64;
        Ok(())
    }

    /// Opens a member; without its `size` it gets the 64-bit fields, whatever it will hold.
    pub fn begin(&mut self, name: &str, size: Option<u64>) -> Result<()> {
        let size = size.unwrap_or(u64::MAX);
        self.wide = size >= ZIP64_AT;
        let at = self.pos;
        self.put(&local_header(name, size, ZIP64_AT))?;
        self.members.push(Member {
            name: name.into(),
            size: 0,
            crc: 0,
            at,
        });
        self.open = Some((Crc32::new(), Sha512::new()));
        Ok(())
    }

    /// Closes the member and gives its SHA-512 in hex.
    pub fn end(&mut self) -> Result<String> {
        let (Some((crc, sha)), Some(m)) = (self.open.take(), self.members.last_mut()) else {
            return Ok(String::new());
        };
        m.crc = crc.value();
        // the 64-bit form of the descriptor goes with the 64-bit header
        let d = descriptor(m.crc, m.size, if self.wide { 0 } else { ZIP64_AT });
        self.put(&d)?;
        Ok(sha.finalize().iter().map(|b| format!("{b:02x}")).collect())
    }

    /// A member whose bytes are all here.
    pub fn member(&mut self, name: &str, bytes: &[u8]) -> Result<String> {
        self.begin(name, Some(bytes.len() as u64))?;
        self.write_all(bytes)?;
        self.end()
    }

    /// The bytes of the whole archive, now complete.
    pub fn finish(mut self) -> Result<u64> {
        let dir = central_directory(&self.members, self.pos, ZIP64_AT);
        self.put(&dir)?;
        self.out.flush()?;
        Ok(self.pos)
    }
}

impl Write for Archive<'_> {
    fn write(&mut self, b: &[u8]) -> Result<usize> {
        if let (Some((crc, sha)), Some(m)) = (&mut self.open, self.members.last_mut()) {
            crc.update(b);
            sha.update(b);
            m.size += b.len() as u64;
        }
        self.put(b)?;
        Ok(b.len())
    }
    fn flush(&mut self) -> Result<()> {
        self.out.flush()
    }
}
