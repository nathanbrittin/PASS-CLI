//! The attributes of a group or dataset, messages (versions 1 to 3) of its object header or, when they are many, of a heap.
use super::object;
use super::value::{parse_type, Val};
use super::{bad, Cur, File};
use mzlab_core::error::Result;

/// A name and its value, or why the value does not read.
pub(crate) type Attribute = (String, Result<Val>);

/// Collections of the global heap kept while the strings of a group are read: an object after another, a run has thousands.
const HEAPS_MAX: usize = 64;

impl File {
    /// The attributes of the object whose header is at `addr`, those that `keep` names; one of a type this reader does not know is left out,
    /// and one whose text is on a lost part of the file has the error in place of the value (without a name when the attribute itself is lost).
    pub(crate) fn attributes(
        &mut self,
        addr: u64,
        keep: &dyn Fn(&str) -> bool,
    ) -> Result<Vec<Attribute>> {
        if self.heaps.len() > HEAPS_MAX {
            self.heaps.clear();
        }
        let mut lost = None;
        let msgs = self.messages_held(addr, &mut lost)?;
        let mut out = Vec::new();
        for m in &msgs {
            match m.kind {
                object::ATTRIBUTE => out.extend(self.attribute(&m.data, keep)?),
                object::ATTRIBUTE_INFO => {
                    for a in self.dense_attributes(&m.data)? {
                        out.extend(self.attribute(&a, keep)?);
                    }
                }
                _ => {}
            }
        }
        out.extend(lost.map(|e| (String::new(), Err(e))));
        Ok(out)
    }

    /// The messages of the attributes kept in a heap, when there are many.
    fn dense_attributes(&mut self, m: &[u8]) -> Result<Vec<Vec<u8>>> {
        let mut c = Cur::new(m);
        c.skip(1)?;
        if c.u8()? & 1 != 0 {
            c.skip(2)?;
        }
        let (heap, tree) = (c.uint(self.osz)?, c.uint(self.osz)?);
        match heap == self.undefined() {
            true => Ok(Vec::new()),
            false => self.dense(heap, tree),
        }
    }

    fn attribute(&mut self, m: &[u8], keep: &dyn Fn(&str) -> bool) -> Result<Option<Attribute>> {
        let mut c = Cur::new(m);
        let version = c.u8()?;
        let flags = c.u8()?;
        let sizes = [c.u16()?, c.u16()?, c.u16()?].map(usize::from);
        if !(1..=3).contains(&version) {
            return Err(bad(format!("attribute version {version}")));
        }
        if version == 3 {
            c.skip(1)?; // the encoding of the name
        }
        // version 1 fills its parts to 8 bytes
        let mut part = |n: usize| -> Result<&[u8]> {
            let b = c.take(n)?;
            if version == 1 {
                c.skip(n.next_multiple_of(8) - n)?;
            }
            Ok(b)
        };
        let name = part(sizes[0])?;
        let name = String::from_utf8_lossy(name.split(|&b| b == 0).next().unwrap_or(name));
        if !keep(&name) {
            return Ok(None);
        }
        let (ty, space) = (part(sizes[1])?, part(sizes[2])?);
        // a type or a space kept elsewhere in the file
        if version > 1 && flags & 3 != 0 {
            return Ok(None);
        }
        let Ok((ty, _)) = parse_type(ty, self.osz, 0) else {
            return Ok(None);
        };
        let one = object::dataspace(space, self.lsz)?.iter().all(|&d| d == 1);
        let data = m.get(c.p..).unwrap_or_default();
        Ok(match one {
            true => Some((name.into_owned(), self.value(&ty, data, 0))),
            false => None,
        })
    }
}
