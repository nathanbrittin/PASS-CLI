//! An XML document held whole, as a flat list of elements that point into its bytes: the arrays of an exchange file are decoded only when they are asked for.
//! A document cut or damaged somewhere keeps the elements before and after.

use std::borrow::Cow;

type Span = (u32, u32);

#[derive(Debug, Clone, Copy)]
struct Element {
    /// Without its namespace prefix.
    name: Span,
    attributes: Span,
    /// The characters before its first child.
    text: Span,
    /// One past its last descendant.
    end: u32,
}

#[derive(Debug, Default)]
pub(crate) struct Document {
    bytes: Vec<u8>,
    all: Vec<Element>,
    /// The document ends inside an element.
    pub(crate) cut: bool,
}

/// The first `t` at or after `from`.
fn find(b: &[u8], from: usize, t: &[u8]) -> Option<usize> {
    let rest = b.get(from..)?;
    rest.windows(t.len()).position(|w| w == t).map(|i| from + i)
}

/// UTF-16 with its mark becomes UTF-8; the rest is left as it is.
fn plain(bytes: Vec<u8>) -> Vec<u8> {
    let little = match bytes.get(..2) {
        Some([0xff, 0xfe]) => true,
        Some([0xfe, 0xff]) => false,
        _ => return bytes,
    };
    let pair = |c: &[u8]| match little {
        true => u16::from_le_bytes([c[0], c[1]]),
        false => u16::from_be_bytes([c[0], c[1]]),
    };
    let units: Vec<u16> = bytes[2..].chunks_exact(2).map(pair).collect();
    String::from_utf16_lossy(&units).into_bytes()
}

/// Where the tag that starts at `at` ends: a `>` inside a quoted value does not count.
fn tag_end(b: &[u8], at: usize) -> Option<usize> {
    let mut quote = 0;
    for (i, &c) in b.iter().enumerate().skip(at) {
        match c {
            _ if quote != 0 => quote = if c == quote { 0 } else { quote },
            b'"' | b'\'' => quote = c,
            b'>' => return Some(i),
            _ => {}
        }
    }
    None
}

fn local(b: &[u8], (from, to): (usize, usize)) -> Span {
    let colon = b[from..to].iter().position(|&c| c == b':');
    (colon.map_or(from, |i| from + i + 1) as u32, to as u32)
}

impl Document {
    /// At most `most` elements, none nested more than `deep` times.
    pub(crate) fn read(bytes: Vec<u8>, most: usize, deep: usize) -> Document {
        let bytes = plain(bytes);
        let b = &bytes[..bytes.len().min(u32::MAX as usize)];
        let (mut all, mut open): (Vec<Element>, Vec<usize>) = (Vec::new(), Vec::new());
        let (mut at, mut cut) = (0, false);
        let mut fresh = false;
        while let Some(lt) = find(b, at, b"<") {
            if let (true, Some(&i)) = (fresh, open.last()) {
                let e = &mut all[i];
                e.text = (at as u32, lt as u32);
            }
            let skip = |end: &[u8]| find(b, lt, end).map(|i| i + end.len());
            let rest = &b[lt..];
            let next = if rest.starts_with(b"<!--") {
                skip(b"-->")
            } else if rest.starts_with(b"<![CDATA[") {
                let end = skip(b"]]>");
                if let (true, Some(&i), Some(end)) = (fresh, open.last(), end) {
                    all[i].text = (lt as u32 + 9, end as u32 - 3);
                }
                fresh = false;
                end
            } else if rest.starts_with(b"<?") || rest.starts_with(b"<!") {
                skip(b">")
            } else {
                tag_end(b, lt).map(|i| i + 1)
            };
            let Some(next) = next else {
                at = b.len();
                fresh = false;
                break;
            };
            at = next;
            match rest.get(1) {
                Some(b'!' | b'?') => continue,
                Some(b'/') => {
                    fresh = false;
                    let n = local(b, (lt + 2, next - 1));
                    let name = b[n.0 as usize..n.1 as usize].trim_ascii_end();
                    let same = |&i: &usize| {
                        let o = all[i].name;
                        &b[o.0 as usize..o.1 as usize] == name
                    };
                    // a closing tag of nothing open is damage: ignored
                    if let Some(k) = open.iter().rposition(same) {
                        for &i in &open[k..] {
                            all[i].end = all.len() as u32;
                        }
                        open.truncate(k);
                    }
                    continue;
                }
                _ => {}
            }
            if all.len() >= most || open.len() >= deep {
                cut = true;
                break;
            }
            let empty = b[next - 2] == b'/' && next - 2 > lt;
            let inner = (lt + 1, next - 1 - usize::from(empty));
            let stop = b[inner.0..inner.1].iter().position(u8::is_ascii_whitespace);
            let stop = stop.map_or(inner.1, |i| inner.0 + i);
            all.push(Element {
                name: local(b, (inner.0, stop)),
                attributes: (stop as u32, inner.1 as u32),
                text: (0, 0),
                end: all.len() as u32 + 1,
            });
            fresh = !empty;
            if !empty {
                open.push(all.len() - 1);
            }
        }
        if let (true, Some(&i)) = (fresh, open.last()) {
            all[i].text = (at as u32, b.len() as u32);
        }
        cut |= !open.is_empty();
        for i in open {
            all[i].end = all.len() as u32;
        }
        Document { bytes, all, cut }
    }

    pub(crate) fn root(&self) -> Option<Node<'_>> {
        (!self.all.is_empty()).then_some(Node { d: self, i: 0 })
    }

    pub(crate) fn node(&self, i: usize) -> Node<'_> {
        Node { d: self, i }
    }

    fn span(&self, s: Span) -> &[u8] {
        self.bytes
            .get(s.0 as usize..s.1 as usize)
            .unwrap_or_default()
    }
}

#[derive(Clone, Copy)]
pub(crate) struct Node<'a> {
    d: &'a Document,
    /// Its place in the document, for `Document::node`.
    pub(crate) i: usize,
}

impl<'a> Node<'a> {
    fn element(self) -> &'a Element {
        &self.d.all[self.i]
    }

    pub(crate) fn name(self) -> String {
        words(self.d.span(self.element().name))
    }

    pub(crate) fn is(self, name: &str) -> bool {
        self.d.span(self.element().name) == name.as_bytes()
    }

    /// The characters as they are written in the file.
    pub(crate) fn raw(self) -> &'a [u8] {
        self.d.span(self.element().text)
    }

    pub(crate) fn text(self) -> String {
        words(self.raw())
    }

    /// `text` of the first child called `name`; empty without one.
    pub(crate) fn text_of(self, name: &str) -> String {
        self.first(name).map_or_else(String::new, Node::text)
    }

    pub(crate) fn number(self) -> Option<f64> {
        std::str::from_utf8(self.raw())
            .ok()?
            .trim_ascii()
            .parse()
            .ok()
    }

    /// The value of an attribute, empty when it is not there.
    pub(crate) fn get(self, name: &str) -> String {
        let mut b = self.d.span(self.element().attributes);
        loop {
            b = b.trim_ascii_start();
            let Some(eq) = b.iter().position(|&c| c == b'=') else {
                return String::new();
            };
            let (key, rest) = (b[..eq].trim_ascii(), b[eq + 1..].trim_ascii_start());
            let Some((&q @ (b'"' | b'\''), rest)) = rest.split_first() else {
                return String::new();
            };
            let end = rest.iter().position(|&c| c == q).unwrap_or(rest.len());
            if key == name.as_bytes() {
                return words(&rest[..end]);
            }
            b = rest.get(end + 1..).unwrap_or_default();
        }
    }

    pub(crate) fn children(self) -> impl Iterator<Item = Node<'a>> {
        let end = self.element().end as usize;
        let next = move |n: &Node<'a>| Some(n.element().end as usize).filter(|&i| i < end);
        let first = Some(self.i + 1).filter(|&i| i < end);
        let node = move |i| self.of(i);
        std::iter::successors(first.map(node), move |n| next(n).map(node))
    }

    pub(crate) fn all<'n>(self, name: &'n str) -> impl Iterator<Item = Node<'a>> + use<'a, 'n> {
        self.children().filter(move |c| c.is(name))
    }

    pub(crate) fn first(self, name: &str) -> Option<Node<'a>> {
        self.children().find(|c| c.is(name))
    }

    /// Another element of the same document.
    pub(crate) fn of(self, i: usize) -> Node<'a> {
        Node { d: self.d, i }
    }

    /// The nearest element called `name` that holds this one.
    pub(crate) fn parent(self, name: &str) -> Option<Node<'a>> {
        let holds = |n: &Node| n.element().end as usize > self.i && n.is(name);
        (0..self.i).rev().map(|i| self.of(i)).find(holds)
    }

    /// Every element called `name` below this one.
    pub(crate) fn below<'n>(self, name: &'n str) -> impl Iterator<Item = Node<'a>> + use<'a, 'n> {
        let inside = self.i + 1..self.element().end as usize;
        let node = move |i| self.of(i);
        inside.map(node).filter(move |c| c.is(name))
    }
}

/// Characters of the file as text on one line: the five entities and those by number, Latin-1 when they are not UTF-8.
fn words(b: &[u8]) -> String {
    let s: Cow<str> = match std::str::from_utf8(b) {
        Ok(s) => s.into(),
        Err(_) => b.iter().map(|&c| char::from(c)).collect::<String>().into(),
    };
    let mut out = String::with_capacity(s.len());
    let mut parts = s.trim().split('&');
    out.push_str(parts.next().unwrap_or_default());
    for p in parts {
        let known = p.split_once(';').and_then(|(name, rest)| {
            let c = match name {
                "amp" => '&',
                "lt" => '<',
                "gt" => '>',
                "quot" => '"',
                "apos" => '\'',
                _ => {
                    let n = name.strip_prefix('#')?;
                    let n = match n.strip_prefix('x') {
                        Some(h) => u32::from_str_radix(h, 16).ok(),
                        None => n.parse().ok(),
                    };
                    char::from_u32(n?)?
                }
            };
            Some((c, rest))
        });
        match known {
            Some((c, rest)) => {
                out.push(c);
                out.push_str(rest);
            }
            None => {
                out.push('&');
                out.push_str(p);
            }
        }
    }
    if out.contains(['\n', '\r', '\t']) {
        return out.split_whitespace().collect::<Vec<_>>().join(" ");
    }
    out
}

/// The kind of the numbers of an array.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Kind {
    F32,
    F64,
    I32,
    I64,
}

/// The numbers of a base64 text up to the first character that is not one of its alphabet: an array cut by the end of the file keeps the part before.
pub(crate) fn numbers(text: &[u8], kind: Kind, little: bool) -> Vec<f64> {
    let digit = |c: u8| {
        Some(match c {
            b'A'..=b'Z' => c - b'A',
            b'a'..=b'z' => c - b'a' + 26,
            b'0'..=b'9' => c - b'0' + 52,
            b'+' => 62,
            b'/' => 63,
            _ => return None,
        })
    };
    let mut bytes = Vec::with_capacity(text.len() / 4 * 3);
    let (mut held, mut bits) = (0u32, 0);
    for d in text.iter().filter(|c| !c.is_ascii_whitespace()) {
        let Some(d) = digit(*d) else { break };
        held = held << 6 | u32::from(d);
        bits += 6;
        if bits >= 8 {
            bits -= 8;
            bytes.push((held >> bits) as u8);
        }
    }
    numbers_of(&bytes, kind, little).collect()
}

impl Kind {
    pub(crate) fn size(self) -> usize {
        match self {
            Kind::F32 | Kind::I32 => 4,
            Kind::F64 | Kind::I64 => 8,
        }
    }
}

/// The numbers these bytes are.
pub(crate) fn numbers_of(bytes: &[u8], kind: Kind, little: bool) -> impl Iterator<Item = f64> + '_ {
    let size = kind.size();
    let one = move |c: &[u8]| {
        let mut b = [0u8; 8];
        b[..size].copy_from_slice(c);
        if !little {
            b[..size].reverse();
        }
        let four = [b[0], b[1], b[2], b[3]];
        match kind {
            Kind::F32 => f64::from(f32::from_le_bytes(four)),
            Kind::I32 => f64::from(i32::from_le_bytes(four)),
            Kind::F64 => f64::from_le_bytes(b),
            Kind::I64 => i64::from_le_bytes(b) as f64,
        }
    };
    bytes.chunks_exact(size).map(one)
}
