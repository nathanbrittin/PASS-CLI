//! The schema of a file to write: a tree of columns, groups and lists, flattened to the leaves with their levels as the reader does.
use super::thrift_out::Out;

/// What a leaf holds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Bool,
    I8,
    U8,
    I32,
    U32,
    I64,
    U64,
    F32,
    F64,
    Text,
}

/// How the values of a leaf are laid out in its pages (gzip follows).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Coding {
    Plain,
    /// DELTA_BINARY_PACKED, for an index that grows slowly.
    Delta,
    /// BYTE_STREAM_SPLIT, for floats: the same byte of every value together.
    Split,
}

impl Coding {
    pub(super) fn code(self) -> i32 {
        match self {
            Coding::Plain => 0,
            Coding::Delta => 5,
            Coding::Split => 9,
        }
    }
}

#[derive(Debug, Clone)]
pub(super) enum Shape {
    Leaf(Kind, Coding),
    Group(Vec<Node>),
    List(Box<Node>),
}

#[derive(Debug, Clone)]
pub struct Node {
    pub(super) name: String,
    pub(super) optional: bool,
    pub(super) shape: Shape,
}

impl Node {
    fn new(name: &str, shape: Shape) -> Node {
        Node {
            name: name.into(),
            optional: true,
            shape,
        }
    }
    /// An optional column.
    pub fn leaf(name: &str, kind: Kind) -> Node {
        Node::new(name, Shape::Leaf(kind, Coding::Plain))
    }
    /// An optional column with its own layout.
    pub fn coded(name: &str, kind: Kind, coding: Coding) -> Node {
        Node::new(name, Shape::Leaf(kind, coding))
    }
    pub fn group(name: &str, children: Vec<Node>) -> Node {
        Node::new(name, Shape::Group(children))
    }
    /// A list with the three levels of the format (`name.list.item`); the name of `item` is not used.
    pub fn list(name: &str, mut item: Node) -> Node {
        item.name = "item".into();
        Node::new(name, Shape::List(Box::new(item)))
    }
    /// Never null.
    pub fn required(mut self) -> Node {
        self.optional = false;
        self
    }
}

/// A leaf with its place in the tree.
#[derive(Debug, Clone)]
pub(super) struct Leaf {
    pub path: Vec<String>,
    pub kind: Kind,
    pub coding: Coding,
    pub max_def: u8,
    pub max_rep: u8,
}

pub(super) fn leaves(nodes: &[Node]) -> Vec<Leaf> {
    fn walk(n: &Node, path: &[String], def: u8, rep: u8, out: &mut Vec<Leaf>) {
        let mut path = path.to_vec();
        path.push(n.name.clone());
        let def = def + u8::from(n.optional);
        match &n.shape {
            Shape::Leaf(kind, coding) => out.push(Leaf {
                path,
                kind: *kind,
                coding: *coding,
                max_def: def,
                max_rep: rep,
            }),
            Shape::Group(c) => c.iter().for_each(|c| walk(c, &path, def, rep, out)),
            Shape::List(item) => {
                path.push("list".into());
                walk(item, &path, def + 1, rep + 1, out);
            }
        }
    }
    let mut out = Vec::new();
    nodes.iter().for_each(|n| walk(n, &[], 0, 0, &mut out));
    out
}

pub(super) fn physical(k: Kind) -> i32 {
    match k {
        Kind::Bool => 0,
        Kind::I8 | Kind::U8 | Kind::I32 | Kind::U32 => 1,
        Kind::I64 | Kind::U64 => 2,
        Kind::F32 => 4,
        Kind::F64 => 5,
        Kind::Text => 6,
    }
}

/// Bits and sign of an integer annotation; the plain 32 and 64-bit signed integers and the other kinds have none.
fn integer(k: Kind) -> Option<(i8, bool, i32)> {
    Some(match k {
        Kind::U8 => (8, false, 11),
        Kind::U32 => (32, false, 13),
        Kind::U64 => (64, false, 14),
        Kind::I8 => (8, true, 15),
        _ => return None,
    })
}

const REQUIRED: i32 = 0;
const OPTIONAL: i32 = 1;
const REPEATED: i32 = 2;

fn count(n: &Node) -> usize {
    1 + match &n.shape {
        Shape::Leaf(..) => 0,
        Shape::Group(c) => c.iter().map(count).sum(),
        Shape::List(i) => 1 + count(i),
    }
}

fn element(o: &mut Out, n: &Node) {
    let rep = if n.optional { OPTIONAL } else { REQUIRED };
    match &n.shape {
        Shape::Leaf(k, _) => {
            o.begin().i32(1, physical(*k)).i32(3, rep);
            o.bin(4, n.name.as_bytes());
            if *k == Kind::Text {
                o.i32(6, 0).sub(10, |o| {
                    o.sub(1, |_| {});
                });
            } else if let Some((bits, signed, converted)) = integer(*k) {
                o.i32(6, converted).sub(10, |o| {
                    o.sub(10, |o| {
                        o.i8(1, bits).bool(2, signed);
                    });
                });
            }
            o.end();
        }
        Shape::Group(c) => {
            o.begin().i32(3, rep).bin(4, n.name.as_bytes());
            o.i32(5, c.len() as i32).end();
            c.iter().for_each(|c| element(o, c));
        }
        Shape::List(item) => {
            o.begin().i32(3, rep).bin(4, n.name.as_bytes());
            o.i32(5, 1).i32(6, 3).sub(10, |o| {
                o.sub(3, |_| {});
            });
            o.end();
            o.begin().i32(3, REPEATED).bin(4, b"list").i32(5, 1).end();
            element(o, item);
        }
    }
}

/// Field 2 of the footer: the root and every element below it, depth first.
pub(super) fn write(o: &mut Out, nodes: &[Node]) {
    let n = 1 + nodes.iter().map(count).sum::<usize>();
    o.list(2, super::thrift_out::STRUCT, n);
    o.begin().bin(4, b"schema").i32(5, nodes.len() as i32).end();
    nodes.iter().for_each(|n| element(o, n));
}
