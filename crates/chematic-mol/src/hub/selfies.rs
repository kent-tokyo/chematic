//! Hub reader and writer for SELFIES strings (`selfies`), one per line with
//! an optional name after whitespace.
//!
//! A port of the decoder and encoder of the `selfies` Python package 2.2.0
//! (Apache-2.0, Krenn et al.) with its default bonding constraints. Decoding
//! gives the same SMILES as the reference, which chematic then parses.

use std::collections::HashMap;

use chematic_core::Element;

use super::graph::graph;
use super::write_more::first_line;
use super::{HubOptions, HubStructure};

/// Deepest branch nesting followed.
const MAX_DEPTH: usize = 512;

const INDEX_ALPHABET: [&str; 16] = [
    "[C]",
    "[Ring1]",
    "[Ring2]",
    "[Branch1]",
    "[=Branch1]",
    "[#Branch1]",
    "[Branch2]",
    "[=Branch2]",
    "[#Branch2]",
    "[O]",
    "[N]",
    "[=N]",
    "[=C]",
    "[#C]",
    "[S]",
    "[P]",
];

/// `None` when `id` is not this format.
pub(super) fn read(id: &str, text: &str) -> Option<Result<Vec<HubStructure>, String>> {
    (id == "selfies").then(|| read_selfies(text))
}

#[derive(Clone)]
struct Atom {
    element: String,
    isotope: Option<u32>,
    /// `@` or `@@`.
    chirality: Option<&'static str>,
    hydrogens: Option<u8>,
    charge: i32,
}

#[derive(Clone, Copy)]
struct Bond {
    dst: usize,
    order: u8,
    stereo: Option<char>,
    ring: bool,
}

/// A directed molecular graph in string order.
#[derive(Default)]
struct Graph {
    atoms: Vec<Atom>,
    out: Vec<Vec<Option<Bond>>>,
    /// Bond orders summed per atom.
    used: Vec<u32>,
    roots: Vec<usize>,
}

impl Graph {
    fn add_atom(&mut self, atom: Atom, root: bool) -> usize {
        let i = self.atoms.len();
        if root {
            self.roots.push(i);
        }
        self.atoms.push(atom);
        self.out.push(Vec::new());
        self.used.push(0);
        i
    }

    fn add_bond(&mut self, src: usize, dst: usize, order: u8, stereo: Option<char>) {
        self.out[src].push(Some(Bond {
            dst,
            order,
            stereo,
            ring: false,
        }));
        self.used[src] += u32::from(order);
        self.used[dst] += u32::from(order);
    }

    fn bond(&self, src: usize, dst: usize) -> Option<Bond> {
        self.out[src]
            .iter()
            .flatten()
            .find(|b| b.dst == dst)
            .copied()
    }

    fn set_order(&mut self, a: usize, b: usize, order: u8) {
        let (a, b) = (a.min(b), a.max(b));
        let Some(old) = self.bond(a, b).map(|x| x.order) else {
            return;
        };
        for (src, dst) in [(a, b), (b, a)] {
            for x in self.out[src].iter_mut().flatten() {
                if x.dst == dst {
                    x.order = order;
                }
            }
        }
        for i in [a, b] {
            self.used[i] = self.used[i] + u32::from(order) - u32::from(old);
        }
    }
}

/// Bonds an atom may make under the default constraints, before its
/// hydrogens.
fn capacity(element: &str, charge: i32) -> i32 {
    match (element, charge) {
        ("H" | "F" | "Cl" | "Br" | "I", 0) => 1,
        ("B", 0) => 3,
        ("B", 1) => 2,
        ("B", -1) => 4,
        ("O", 0) => 2,
        ("O", 1) => 3,
        ("O", -1) => 1,
        ("N", 0) => 3,
        ("N", 1) => 4,
        ("N", -1) => 2,
        ("C", 0) => 4,
        ("C", 1 | -1) => 3,
        ("P", 0) => 5,
        ("P", 1) => 4,
        ("P", -1) => 6,
        ("S", 0) => 6,
        ("S", 1 | -1) => 5,
        _ => 8,
    }
}

impl Atom {
    fn plain(element: String) -> Self {
        Self {
            element,
            isotope: None,
            chirality: None,
            hydrogens: None,
            charge: 0,
        }
    }

    fn capacity(&self) -> i32 {
        capacity(&self.element, self.charge) - i32::from(self.hydrogens.unwrap_or(0))
    }

    /// The atom without its brackets.
    fn smiles(&self) -> (String, bool) {
        let plain = self.isotope.is_none()
            && self.chirality.is_none()
            && self.hydrogens.is_none()
            && self.charge == 0;
        if plain {
            return (self.element.clone(), false);
        }
        let mut out = String::new();
        if let Some(i) = self.isotope {
            out.push_str(&i.to_string());
        }
        out.push_str(&self.element);
        out.push_str(self.chirality.unwrap_or(""));
        match self.hydrogens {
            Some(h) if h != 0 => out.push_str(&format!("H{h}")),
            Some(_)
                if self.isotope.is_none()
                    && self.chirality.is_none()
                    && self.charge == 0
                    && organic(&self.element) =>
            {
                out.push_str("H0");
            }
            _ => {}
        }
        if self.charge != 0 {
            out.push_str(&format!("{:+}", self.charge));
        }
        (out, true)
    }
}

fn organic(element: &str) -> bool {
    matches!(
        element,
        "B" | "C" | "N" | "O" | "S" | "P" | "F" | "Cl" | "Br" | "I"
    )
}

/// Leading decimal digits, and the rest.
fn digits(s: &str) -> (&str, &str) {
    let end = s.find(|c: char| !c.is_ascii_digit()).unwrap_or(s.len());
    s.split_at(end)
}

fn element_prefix(s: &str) -> Option<(&str, &str)> {
    let mut chars = s.chars();
    if !chars.next()?.is_ascii_uppercase() {
        return None;
    }
    let n = 1 + usize::from(chars.next().is_some_and(|c| c.is_ascii_lowercase()));
    Some(s.split_at(n))
}

fn chirality_prefix(s: &str) -> (Option<&'static str>, &str) {
    if let Some(rest) = s.strip_prefix("@@") {
        (Some("@@"), rest)
    } else if let Some(rest) = s.strip_prefix('@') {
        (Some("@"), rest)
    } else {
        (None, s)
    }
}

/// `[<bond><isotope><element><chirality><H n><charge>]`, or `None`.
fn atom_symbol(symbol: &str) -> Option<(u8, Option<char>, Atom)> {
    let body = symbol.strip_prefix('[')?.strip_suffix(']')?;
    let first = body.chars().next()?;
    let (order, stereo, body) = match first {
        '=' => (2, None, &body[1..]),
        '#' => (3, None, &body[1..]),
        '/' | '\\' => (1, Some(first), &body[1..]),
        _ => (1, None, body),
    };
    let mut atom = Atom::plain(body.to_string());
    if organic(body) {
        return Some((order, stereo, atom));
    }
    let (isotope, rest) = digits(body);
    let (element, rest) = element_prefix(rest)?;
    Element::from_symbol(element)?;
    if !isotope.is_empty() {
        atom.isotope = Some(isotope.parse().ok()?);
    }
    atom.element = element.to_string();
    let (chirality, mut rest) = chirality_prefix(rest);
    atom.chirality = chirality;
    atom.hydrogens = Some(0);
    if let Some(after) = rest.strip_prefix('H')
        && let Some(n) = after.chars().next().and_then(|c| c.to_digit(10))
    {
        atom.hydrogens = Some(n as u8);
        rest = &after[1..];
    }
    if !rest.is_empty() {
        let sign = match rest.chars().next()? {
            '+' => 1,
            '-' => -1,
            _ => return None,
        };
        let value = &rest[1..];
        if value.is_empty() || value.contains(|c: char| !('1'..='9').contains(&c)) {
            return None;
        }
        atom.charge = sign * value.parse::<i32>().ok()?;
    }
    (atom.capacity() >= 0).then_some((order, stereo, atom))
}

// ---------------------------------------------------------------- decoder

/// `[<b>Branch<n>]` as (bond order, index symbols).
fn branch_symbol(symbol: &str) -> Option<(u8, usize)> {
    let body = symbol.strip_prefix('[')?.strip_suffix(']')?;
    let (order, body) = match body.chars().next()? {
        '=' => (2, &body[1..]),
        '#' => (3, &body[1..]),
        _ => (1, body),
    };
    let n: usize = body.strip_prefix("Branch")?.parse().ok()?;
    (1..=3).contains(&n).then_some((order, n))
}

type Stereo = (Option<char>, Option<char>);

/// `[<b>Ring<n>]` or `[<x><y>Ring<n>]` as (order, index symbols, marks).
fn ring_symbol(symbol: &str) -> Option<(u8, usize, Stereo)> {
    let body = symbol.strip_prefix('[')?.strip_suffix(']')?;
    let at = body.find("Ring")?;
    let n: usize = body[at + 4..].parse().ok()?;
    if !(1..=3).contains(&n) {
        return None;
    }
    let mark = |c: char| matches!(c, '/' | '\\').then_some(c);
    let marks: Vec<char> = body[..at].chars().collect();
    let (order, stereo) = match marks[..] {
        [] => (1, (None, None)),
        ['='] => (2, (None, None)),
        ['#'] => (3, (None, None)),
        [a, b] if "-/\\".contains(a) && "-/\\".contains(b) && (a, b) != ('-', '-') => {
            (1, (mark(a), mark(b)))
        }
        _ => return None,
    };
    Some((order, n, stereo))
}

/// The symbols of one fragment, without `[nop]`.
fn symbols(fragment: &str) -> Result<Vec<&str>, String> {
    let mut out = Vec::new();
    let mut rest = fragment;
    while !rest.is_empty() {
        let end = rest
            .starts_with('[')
            .then(|| rest.find(']'))
            .flatten()
            .ok_or_else(|| format!("selfies: malformed symbol at {rest:?}"))?;
        let (symbol, tail) = rest.split_at(end + 1);
        if symbol != "[nop]" {
            out.push(symbol);
        }
        rest = tail;
    }
    Ok(out)
}

struct Decoder<'a> {
    symbols: std::vec::IntoIter<&'a str>,
    graph: Graph,
    /// Ring bonds to form: (atom, atom, order, marks).
    rings: Vec<(usize, usize, u8, Stereo)>,
}

impl Decoder<'_> {
    /// The number spelled by the next `n` symbols.
    fn index(&mut self, n: usize) -> usize {
        (0..n).fold(0, |value, _| {
            let digit = self
                .symbols
                .next()
                .and_then(|s| INDEX_ALPHABET.iter().position(|&a| a == s));
            value * 16 + digit.unwrap_or(0)
        })
    }

    /// Consume up to `limit` symbols; returns how many were taken.
    fn derive(
        &mut self,
        limit: usize,
        init: i32,
        root: Option<usize>,
        depth: usize,
    ) -> Result<usize, String> {
        if depth > MAX_DEPTH {
            return Err("selfies: branches nested too deeply".into());
        }
        let mut taken = 0;
        let mut state = init;
        let mut previous = root;
        while taken < limit {
            let Some(symbol) = self.symbols.next() else {
                break;
            };
            taken += 1;
            let invalid = || format!("selfies: invalid symbol {symbol:?}");
            let kind = symbol
                .len()
                .checked_sub(4)
                .and_then(|s| symbol.get(s..s + 2));
            // `None` ends the derivation.
            let next = if kind == Some("ch") {
                let (order, n) = branch_symbol(symbol).ok_or_else(invalid)?;
                if state <= 1 {
                    Some(state)
                } else {
                    let start = (state - 1).min(i32::from(order));
                    let q = self.index(n);
                    taken += n + self.derive(q + 1, start, previous, depth + 1)?;
                    Some(state - start)
                }
            } else if kind == Some("ng") {
                let (order, n, stereo) = ring_symbol(symbol).ok_or_else(invalid)?;
                match previous {
                    Some(p) if state != 0 => {
                        let order = i32::from(order).min(state);
                        let q = self.index(n);
                        taken += n;
                        self.rings
                            .push((p.saturating_sub(q + 1), p, order as u8, stereo));
                        Some(state - order).filter(|&s| s != 0)
                    }
                    _ => Some(state),
                }
            } else if symbol.contains("eps") {
                (state == 0).then_some(0)
            } else {
                let (order, stereo, atom) = atom_symbol(symbol).ok_or_else(invalid)?;
                let cap = atom.capacity();
                let order = if state == 0 {
                    0
                } else {
                    i32::from(order).min(state).min(cap)
                };
                if order == 0 {
                    if state == 0 {
                        previous = Some(self.graph.add_atom(atom, true));
                    }
                } else {
                    let i = self.graph.add_atom(atom, false);
                    if let Some(p) = previous {
                        self.graph.add_bond(p, i, order as u8, stereo);
                    }
                    previous = Some(i);
                }
                Some(cap - order).filter(|&s| s != 0)
            };
            match next {
                Some(s) => state = s,
                None => break,
            }
        }
        while taken < limit && self.symbols.next().is_some() {
            taken += 1;
        }
        Ok(taken)
    }

    fn form_rings(&mut self) {
        let g = &mut self.graph;
        let mut made = vec![0_usize; g.atoms.len()];
        for &(a, b, order, (left, right)) in &self.rings {
            if a == b {
                continue;
            }
            let free = |i: usize| g.atoms[i].capacity() - g.used[i] as i32;
            let room = free(a).min(free(b));
            if room <= 0 {
                continue;
            }
            let order = i32::from(order).min(room) as u8;
            if let Some(old) = g.bond(a, b) {
                g.set_order(a, b, (order + old.order).min(3));
                continue;
            }
            for (src, dst, stereo) in [(a, b, left), (b, a, right)] {
                let at = made[src].min(g.out[src].len());
                g.out[src].insert(
                    at,
                    Some(Bond {
                        dst,
                        order,
                        stereo,
                        ring: true,
                    }),
                );
                made[src] += 1;
                g.used[src] += u32::from(order);
            }
        }
    }
}

fn bond_text(b: Bond) -> String {
    match b.order {
        2 => "=".into(),
        3 => "#".into(),
        _ => b.stereo.map(String::from).unwrap_or_default(),
    }
}

/// SMILES of the graph, atoms in derivation order.
fn graph_smiles(g: &Graph) -> Result<String, String> {
    let mut rings: HashMap<(usize, usize), usize> = HashMap::new();
    let mut fragments = Vec::with_capacity(g.roots.len());
    let atom = |i: usize| {
        let (text, bracket) = g.atoms[i].smiles();
        if bracket { format!("[{text}]") } else { text }
    };
    for &root in &g.roots {
        let mut out = atom(root);
        // (atom, next bond, inside parentheses)
        let mut stack = vec![(root, 0, false)];
        while let Some(&(current, k, closing)) = stack.last() {
            let bonds = &g.out[current];
            let Some(Some(b)) = bonds.get(k).copied() else {
                stack.pop();
                if closing {
                    out.push(')');
                }
                continue;
            };
            if let Some(top) = stack.last_mut() {
                top.1 += 1;
            }
            if b.ring {
                out.push_str(&bond_text(b));
                let count = rings.len() + 1;
                let number = *rings
                    .entry((current.min(b.dst), current.max(b.dst)))
                    .or_insert(count);
                match number {
                    0..10 => out.push_str(&number.to_string()),
                    10..100 => out.push_str(&format!("%{number}")),
                    _ => return Err("selfies: more than 99 ring closures".into()),
                }
            } else {
                let branch = k + 1 < bonds.len();
                if branch {
                    out.push('(');
                }
                out.push_str(&bond_text(b));
                out.push_str(&atom(b.dst));
                stack.push((b.dst, 0, branch));
            }
        }
        fragments.push(out);
    }
    Ok(fragments.join("."))
}

/// The SMILES of a SELFIES string, as the reference decoder writes it.
pub(super) fn decode(selfies: &str) -> Result<String, String> {
    let mut d = Decoder {
        symbols: Vec::new().into_iter(),
        graph: Graph::default(),
        rings: Vec::new(),
    };
    for fragment in selfies.split('.') {
        d.symbols = symbols(fragment)?.into_iter();
        d.derive(usize::MAX, 0, None, 0)?;
    }
    d.form_rings();
    graph_smiles(&d.graph)
}

// ---------------------------------------------------------------- encoder

/// Bond order and `/` `\` mark of a SMILES bond character.
fn bond_char(c: char) -> Option<(u8, Option<char>)> {
    match c {
        '-' => Some((1, None)),
        '/' | '\\' => Some((1, Some(c))),
        '=' => Some((2, None)),
        '#' => Some((3, None)),
        _ => None,
    }
}

fn smiles_bracket(body: &str) -> Option<Atom> {
    let (isotope, rest) = digits(body);
    // A Kekulé SMILES may still spell ring atoms in lower case; every bond
    // order is then explicit.
    let (element, rest) = match aromatic_prefix(rest) {
        Some(found) => found,
        None => element_prefix(rest).map(|(e, r)| (e.to_string(), r))?,
    };
    let (chirality, mut rest) = chirality_prefix(rest);
    let mut hydrogens = 0;
    if let Some(after) = rest.strip_prefix('H') {
        let (n, tail) = digits(after);
        hydrogens = if n.is_empty() { 1 } else { n.parse().ok()? };
        rest = tail;
    }
    let mut charge = 0;
    if let Some(sign @ ('+' | '-')) = rest.chars().next() {
        let unit = if sign == '+' { 1 } else { -1 };
        let (n, tail) = digits(&rest[1..]);
        if n.is_empty() {
            let repeats = rest.chars().take_while(|&c| c == sign).count();
            charge = unit * repeats as i32;
            rest = &rest[repeats..];
        } else {
            charge = unit * n.parse::<i32>().ok()?;
            rest = tail;
        }
    }
    // An atom-map number is not carried.
    let mapped = rest.strip_prefix(':').map(digits);
    let done = rest.is_empty() || mapped.is_some_and(|(_, tail)| tail.is_empty());
    done.then(|| Atom {
        element,
        isotope: isotope.parse().ok(),
        chirality,
        hydrogens: Some(hydrogens),
        charge,
    })
}

fn aromatic_prefix(s: &str) -> Option<(String, &str)> {
    let first = s.chars().next()?;
    "bcnops"
        .contains(first)
        .then(|| (first.to_ascii_uppercase().to_string(), &s[1..]))
}

/// The next atom of a Kekulé SMILES, and the rest.
fn smiles_atom(s: &str) -> Option<(Atom, &str)> {
    if let Some(inner) = s.strip_prefix('[') {
        let end = inner.find(']')?;
        return Some((smiles_bracket(&inner[..end])?, &inner[end + 1..]));
    }
    if let Some((element, rest)) = aromatic_prefix(s) {
        return Some((Atom::plain(element), rest));
    }
    let n = if s.starts_with("Cl") || s.starts_with("Br") {
        2
    } else {
        1
    };
    let (element, rest) = s.split_at_checked(n)?;
    organic(element).then(|| (Atom::plain(element.to_string()), rest))
}

struct Opening {
    atom: usize,
    slot: usize,
    bond: Option<(u8, Option<char>)>,
}

fn close_ring(g: &mut Graph, open: Opening, atom: usize, bond: Option<(u8, Option<char>)>) {
    let order = open.bond.map_or(1, |b| b.0).max(bond.map_or(1, |b| b.0));
    g.out[open.atom][open.slot] = Some(Bond {
        dst: atom,
        order,
        stereo: open.bond.and_then(|b| b.1),
        ring: true,
    });
    g.out[atom].push(Some(Bond {
        dst: open.atom,
        order,
        stereo: bond.and_then(|b| b.1),
        ring: true,
    }));
    g.used[atom] += u32::from(order);
    g.used[open.atom] += u32::from(order);
}

fn parse_smiles(smiles: &str) -> Result<Graph, String> {
    let bad = || format!("selfies: cannot encode SMILES {smiles:?}");
    let mut g = Graph::default();
    let mut rings: HashMap<u32, Opening> = HashMap::new();
    let mut branches = Vec::new();
    let mut previous: Option<usize> = None;
    let mut rest = smiles;
    while let Some(c) = rest.chars().next() {
        match c {
            '.' => (previous, rest) = (None, &rest[1..]),
            '(' => {
                branches.push(previous.ok_or_else(bad)?);
                rest = &rest[1..];
            }
            ')' => {
                previous = Some(branches.pop().ok_or_else(bad)?);
                rest = &rest[1..];
            }
            _ => {
                let bond = bond_char(c);
                if bond.is_some() {
                    rest = &rest[1..];
                }
                let number = match rest.chars().next().ok_or_else(bad)? {
                    '%' => rest.get(1..3).and_then(|n| n.parse().ok()).map(|n| (n, 3)),
                    d => d.to_digit(10).map(|n| (n, 1)),
                };
                if let Some((number, width)) = number {
                    let atom = previous.ok_or_else(bad)?;
                    if let Some(open) = rings.remove(&number) {
                        close_ring(&mut g, open, atom, bond);
                    } else {
                        let slot = g.out[atom].len();
                        g.out[atom].push(None);
                        rings.insert(number, Opening { atom, slot, bond });
                    }
                    rest = &rest[width..];
                } else {
                    let (atom, tail) = smiles_atom(rest).ok_or_else(bad)?;
                    rest = tail;
                    let i = g.add_atom(atom, previous.is_none());
                    if let Some(p) = previous {
                        let (order, stereo) = bond.unwrap_or((1, None));
                        g.add_bond(p, i, order, stereo);
                    }
                    previous = Some(i);
                }
            }
        }
    }
    if !rings.is_empty() || !branches.is_empty() || g.atoms.is_empty() {
        return Err(bad());
    }
    Ok(g)
}

/// The base-16 spelling of a length.
fn index_symbols(mut index: usize) -> Vec<&'static str> {
    let mut out = vec![INDEX_ALPHABET[index % 16]];
    index /= 16;
    while index > 0 {
        out.push(INDEX_ALPHABET[index % 16]);
        index /= 16;
    }
    out.reverse();
    out
}

/// Flip the tetrahedral tag where SELFIES reorders an atom's ring bonds.
fn fix_chirality(g: &mut Graph) {
    for i in 0..g.atoms.len() {
        let Some(tag) = g.atoms[i].chirality else {
            continue;
        };
        let bonds: Vec<Bond> = g.out[i].iter().flatten().copied().collect();
        if !bonds.iter().any(|b| b.ring) {
            continue;
        }
        // Ring closings, then ring openings by partner, then the rest.
        let key = |k: &usize| match bonds[*k] {
            b if b.ring && b.dst < i => (0, *k),
            b if b.ring => (1, b.dst),
            _ => (2, *k),
        };
        let mut permutation: Vec<usize> = (0..bonds.len()).collect();
        permutation.sort_by_key(key);
        let inversions = (0..permutation.len())
            .flat_map(|a| (a + 1..permutation.len()).map(move |b| (a, b)))
            .filter(|&(a, b)| permutation[a] > permutation[b])
            .count();
        if inversions % 2 == 1 {
            g.atoms[i].chirality = Some(if tag == "@" { "@@" } else { "@" });
        }
    }
}

fn fragment_symbols(g: &Graph, root: usize, into: Option<Bond>, out: &mut Vec<String>) {
    let (mut current, mut bond) = (root, into);
    loop {
        let mark = bond.map(bond_text).unwrap_or_default();
        out.push(format!("[{mark}{}]", g.atoms[current].smiles().0));
        let bonds: Vec<Bond> = g.out[current].iter().flatten().copied().collect();
        let mut next = None;
        for (k, &b) in bonds.iter().enumerate() {
            if b.ring {
                if b.dst > current {
                    continue;
                }
                let index = index_symbols(current - b.dst - 1);
                let opening = g.bond(b.dst, current).and_then(|o| o.stereo);
                let mark = if b.order == 1 && (opening.is_some() || b.stereo.is_some()) {
                    format!("{}{}", opening.unwrap_or('-'), b.stereo.unwrap_or('-'))
                } else {
                    bond_text(Bond { stereo: None, ..b })
                };
                out.push(format!("[{mark}Ring{}]", index.len()));
                out.extend(index.into_iter().map(str::to_string));
            } else if k + 1 == bonds.len() {
                next = Some(b);
            } else {
                let mut branch = Vec::new();
                fragment_symbols(g, b.dst, Some(b), &mut branch);
                let index = index_symbols(branch.len() - 1);
                let mark = bond_text(Bond { stereo: None, ..b });
                out.push(format!("[{mark}Branch{}]", index.len()));
                out.extend(index.into_iter().map(str::to_string));
                out.append(&mut branch);
            }
        }
        match next {
            Some(b) => (current, bond) = (b.dst, Some(b)),
            None => break,
        }
    }
}

/// SELFIES of a Kekulé SMILES, as the reference encoder writes it.
pub(super) fn encode(smiles: &str) -> Result<String, String> {
    let mut g = parse_smiles(smiles)?;
    for (i, a) in g.atoms.iter().enumerate() {
        if g.used[i] as i32 > a.capacity() {
            return Err(format!(
                "selfies: {} with {} bonds exceeds its bonding capacity",
                a.element, g.used[i]
            ));
        }
    }
    fix_chirality(&mut g);
    let fragments: Vec<String> = g
        .roots
        .iter()
        .map(|&root| {
            let mut out = Vec::new();
            fragment_symbols(&g, root, None, &mut out);
            out.concat()
        })
        .collect();
    Ok(fragments.join("."))
}

fn read_selfies(text: &str) -> Result<Vec<HubStructure>, String> {
    text.lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .enumerate()
        .map(|(k, line)| {
            let (selfies, name) = line.split_once(char::is_whitespace).unwrap_or((line, ""));
            let at = |e: String| format!("record {}: {e}", k + 1);
            let smiles = decode(selfies).map_err(at)?;
            let m = chematic_smiles::parse(&smiles).map_err(|e| at(e.to_string()))?;
            Ok(HubStructure::from_molecule(m, None, name.trim()))
        })
        .collect()
}

fn line(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let m = graph(s, o)?.into_owned();
    let mut m = if o.smiles_implicit_hydrogens {
        chematic_chem::remove_hydrogens(&m)
    } else {
        m
    };
    chematic_perception::kekulize_inplace(&mut m).map_err(|e| format!("selfies: {e}"))?;
    let selfies = encode(&chematic_smiles::write(&m))?;
    let name = first_line(&s.title);
    Ok(if name.is_empty() {
        format!("{selfies}\n")
    } else {
        format!("{selfies}\t{name}\n")
    })
}

/// One line per structure.
pub(super) fn write(all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    all.iter().map(|s| line(s, o)).collect()
}
