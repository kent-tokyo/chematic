//! Ring systems known only as a whole, unsubstituted name: the parents the
//! generator emits (heterocycles, naphthalene, spiro and bicyclo alkanes).

use super::graph::Graph;
use super::{NameError, NameErrorKind};
use core::ops::Range;

const C: u8 = 6;
const N: u8 = 7;
const O: u8 = 8;
const S: u8 = 16;

/// A ring written as its atoms in order.
struct Ring {
    name: &'static str,
    atoms: &'static [u8],
    aromatic: bool,
    /// The nitrogen that carries the hydrogen of `pyrrole` or `imidazole`.
    nh: Option<usize>,
}

macro_rules! aromatic {
    ($name:literal, $atoms:expr, $nh:expr) => {
        Ring {
            name: $name,
            atoms: $atoms,
            aromatic: true,
            nh: $nh,
        }
    };
}

macro_rules! saturated {
    ($name:literal, $atoms:expr) => {
        Ring {
            name: $name,
            atoms: $atoms,
            aromatic: false,
            nh: None,
        }
    };
}

const RINGS: &[Ring] = &[
    aromatic!("pyridine", &[N, C, C, C, C, C], None),
    aromatic!("pyrimidine", &[N, C, N, C, C, C], None),
    aromatic!("pyrazine", &[N, C, C, N, C, C], None),
    aromatic!("pyridazine", &[N, N, C, C, C, C], None),
    aromatic!("furan", &[O, C, C, C, C], None),
    aromatic!("thiophene", &[S, C, C, C, C], None),
    aromatic!("pyrrole", &[N, C, C, C, C], Some(0)),
    aromatic!("imidazole", &[N, C, N, C, C], Some(0)),
    saturated!("azetidine", &[N, C, C, C]),
    saturated!("pyrrolidine", &[N, C, C, C, C]),
    saturated!("piperidine", &[N, C, C, C, C, C]),
    saturated!("azepane", &[N, C, C, C, C, C, C]),
    saturated!("piperazine", &[N, C, C, N, C, C]),
    saturated!("morpholine", &[O, C, C, N, C, C]),
    aromatic!("naphthalene", &[C; 10], None),
];

/// Carbons of an alkane name such as `octane`.
fn alkane(word: &str) -> Option<usize> {
    let stem = word.strip_suffix("ane")?;
    super::grammar::stem_carbons(stem)
}

/// `[a.b]octane` or `[a.b.c]octane` after `spiro` or `bicyclo`: the bridge
/// lengths and the number of carbons.
fn bridges(rest: &str) -> Option<(Vec<usize>, usize)> {
    let (inside, stem) = rest.strip_prefix('[')?.split_once(']')?;
    let lengths = inside
        .split('.')
        .map(|n| n.parse().ok().filter(|&n| n <= 20))
        .collect::<Option<Vec<usize>>>()?;
    Some((lengths, alkane(stem)?))
}

fn chain(
    graph: &mut Graph,
    from: usize,
    to: usize,
    atoms: usize,
    span: &Range<usize>,
) -> Result<(), NameError> {
    let mut previous = from;
    for _ in 0..atoms {
        let next = graph.atom(C, 0, span)?;
        graph.bond(previous, next, 1, span)?;
        previous = next;
    }
    graph.bond(previous, to, 1, span)
}

fn polycycle(name: &str, span: &Range<usize>) -> Option<Result<Graph, NameError>> {
    let (spiro, rest) = match name.strip_prefix("spiro") {
        Some(rest) => (true, rest),
        None => (false, name.strip_prefix("bicyclo")?),
    };
    let (lengths, carbons) = bridges(rest)?;
    let shared = if spiro { 1 } else { 2 };
    let fits = match lengths.as_slice() {
        [a, b] => spiro && *a >= 2 && *b >= 2,
        // A zero bridge is the fusion bond.
        [a, b, c] => !spiro && *a >= 1 && *b >= 1 && (*c >= 1 || (*a >= 2 && *b >= 2)),
        _ => false,
    };
    if !fits || lengths.iter().sum::<usize>() + shared != carbons {
        return Some(Err(NameError {
            kind: NameErrorKind::Unsupported,
            span: span.clone(),
        }));
    }
    Some((|| {
        let mut graph = Graph::default();
        let first = graph.atom(C, 0, span)?;
        if spiro {
            for &length in &lengths {
                chain(&mut graph, first, first, length, span)?;
            }
        } else {
            let second = graph.atom(C, 0, span)?;
            for &length in &lengths {
                if length == 0 {
                    graph.bond(first, second, 1, span)?;
                } else {
                    chain(&mut graph, first, second, length, span)?;
                }
            }
        }
        Ok(graph)
    })())
}

/// The structure of a whole ring-system name, or `None` if it is not one.
pub(super) fn structure(name: &str) -> Option<Result<Graph, NameError>> {
    let span = 0..name.len();
    let Some(ring) = RINGS.iter().find(|r| r.name == name) else {
        return polycycle(name, &span);
    };
    // Naphthalene is a ten-ring with one bond across it.
    let across = (ring.name == "naphthalene").then_some((0, 5));
    Some(Graph::ring(
        ring.atoms,
        ring.aromatic,
        ring.nh,
        across,
        &span,
    ))
}
