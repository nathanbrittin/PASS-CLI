//! The parameter streams of a Q-TOF `.lcd`: messages in the wire format of protocol buffers (varint, 64-bit and length-delimited fields). A repeated field keeps its order.

/// The value of a field.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Value<'a> {
    Int(u64),
    Bits(u64),
    Bytes(&'a [u8]),
}

/// The fields of one message.
#[derive(Debug, Default)]
pub(super) struct Message<'a>(Vec<(u64, Value<'a>)>);

fn varint(b: &[u8], i: &mut usize) -> Option<u64> {
    let mut r = 0u64;
    for shift in (0..64).step_by(7) {
        let c = *b.get(*i)?;
        *i += 1;
        r |= u64::from(c & 0x7F) << shift;
        if c & 0x80 == 0 {
            return Some(r);
        }
    }
    None
}

impl<'a> Message<'a> {
    /// `None` when the bytes are not a whole message.
    pub(super) fn of(b: &'a [u8]) -> Option<Message<'a>> {
        let (mut out, mut i) = (Vec::new(), 0);
        while i < b.len() {
            let key = varint(b, &mut i)?;
            let v = match key & 7 {
                0 => Value::Int(varint(b, &mut i)?),
                1 => {
                    let v = b.get(i..i.checked_add(8)?)?;
                    i += 8;
                    Value::Bits(u64::from_le_bytes(v.try_into().ok()?))
                }
                2 => {
                    let n = usize::try_from(varint(b, &mut i)?).ok()?;
                    let v = b.get(i..i.checked_add(n)?)?;
                    i += n;
                    Value::Bytes(v)
                }
                _ => return None,
            };
            out.push((key >> 3, v));
        }
        Some(Message(out))
    }

    /// Every occurrence of `field` that is a message.
    pub(super) fn messages(&self, field: u64) -> Vec<Message<'a>> {
        let mut out = Vec::new();
        for (f, v) in &self.0 {
            if let (true, Value::Bytes(b)) = (*f == field, v) {
                out.extend(Message::of(b));
            }
        }
        out
    }

    /// The first occurrence of `field` that is a message, or an empty one.
    pub(super) fn first(&self, field: u64) -> Message<'a> {
        self.messages(field).into_iter().next().unwrap_or_default()
    }

    /// The messages `inner` of every message `outer`.
    pub(super) fn nested(&self, outer: u64, inner: u64) -> Vec<Message<'a>> {
        let mut out = Vec::new();
        for m in self.messages(outer) {
            out.append(&mut m.messages(inner));
        }
        out
    }

    pub(super) fn int(&self, field: u64) -> Option<u64> {
        self.0.iter().find_map(|(f, v)| match v {
            Value::Int(x) if *f == field => Some(*x),
            _ => None,
        })
    }

    pub(super) fn double(&self, field: u64) -> Option<f64> {
        self.0.iter().find_map(|(f, v)| match v {
            Value::Bits(x) if *f == field => Some(f64::from_bits(*x)),
            _ => None,
        })
    }
}
