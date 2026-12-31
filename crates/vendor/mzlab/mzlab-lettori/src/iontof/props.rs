//! The settings of the run: a folder of values, each with its name, a whole number, a real number and the text the maker's program shows.

use super::tree::Tree;
use super::{f64_at, u32_at};
use mzlab_core::error::Result;

#[derive(Debug, Clone, PartialEq)]
pub struct Prop {
    pub name: String,
    pub number: f64,
    pub text: String,
}

#[derive(Debug, Default, Clone)]
pub struct Props(pub Vec<Prop>);

/// Where the name starts in a value.
const NAME: usize = 16;

fn utf16(b: &[u8]) -> String {
    let words: Vec<u16> = b
        .chunks_exact(2)
        .map(|c| u16::from_le_bytes([c[0], c[1]]))
        .collect();
    let s = String::from_utf16_lossy(&words);
    s.trim_end_matches('\0').trim().to_string()
}

/// One value: length and letters of the name, two bytes, the whole number, the real one, length and letters of the text.
fn one(b: &[u8]) -> Option<Prop> {
    let len = u32_at(b, NAME)? as usize;
    let name = b.get(NAME + 4..)?.get(..len)?;
    let rest = b.get(NAME + 4 + len..)?;
    let text = u32_at(rest, 18)? as usize;
    Some(Prop {
        name: utf16(name),
        number: f64_at(rest, 10)?,
        text: utf16(rest.get(22..)?.get(..text)?),
    })
}

impl Props {
    /// The settings of the folder at `at`, without the damaged ones.
    pub fn read(tree: &mut Tree, at: u64) -> Result<Props> {
        let list = tree.children(at)?;
        let mut out = Vec::new();
        for n in list {
            out.extend(tree.value(n.at).ok().and_then(|v| one(&v)));
        }
        Ok(Props(out))
    }

    fn find(&self, name: &str) -> Option<&Prop> {
        self.0.iter().find(|p| p.name == name)
    }

    pub fn number(&self, name: &str) -> Option<f64> {
        self.find(name).map(|p| p.number).filter(|v| v.is_finite())
    }

    pub fn text(&self, name: &str) -> Option<&str> {
        self.find(name)
            .map(|p| p.text.as_str())
            .filter(|t| !t.is_empty())
    }
}
