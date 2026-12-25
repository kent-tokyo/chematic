//! `CipSequenceRules`: neighbours in order of priority, lowest first.

use std::cell::Cell;
use std::cmp::Ordering as Cmp;
use std::collections::VecDeque;
use std::rc::Rc;

use crate::opsin::Error;
use crate::opsin::chem::{AtomId, Molecule};

/// Atoms expanded before the comparison is given up: fused systems have a
/// number of paths exponential in their size.
const BUDGET: usize = 200_000;

pub(in crate::opsin) type Ordering = std::result::Result<Vec<AtomId>, Error>;

fn unordered() -> Error {
    Error::new("Failed to assign CIP stereochemistry")
}

#[derive(Clone)]
struct Node {
    element: u8,
    isotope: Option<u32>,
    /// None for the duplicate of an atom, which has no neighbours.
    atom: Option<AtomId>,
    path: Rc<Vec<AtomId>>,
    /// Where on the path the duplicated atom is.
    duplicate_of: Option<usize>,
}

struct Comparison<'a> {
    mol: &'a Molecule,
    centre: AtomId,
    rule: Cell<u8>,
    expanded: Cell<usize>,
}

impl Comparison<'_> {
    fn by_rules(&self, a: &Node, b: &Node) -> Cmp {
        let mut order = a.element.cmp(&b.element);
        let rule = self.rule.get();
        if rule > 0 {
            // A duplicate outranks an atom, the one nearer the root more so.
            order = order.then_with(|| match (a.duplicate_of, b.duplicate_of) {
                (Some(x), Some(y)) => y.cmp(&x),
                (x, y) => x.is_some().cmp(&y.is_some()),
            });
        }
        if rule > 1 {
            order = order.then_with(|| a.isotope.cmp(&b.isotope));
        }
        order
    }

    /// Compare two lists from their highest entry; a shorter list is lower.
    fn lists(&self, a: &[Node], b: &[Node]) -> Cmp {
        for (x, y) in a.iter().rev().zip(b.iter().rev()) {
            let order = self.by_rules(x, y);
            if order != Cmp::Equal {
                return order;
            }
        }
        a.len().cmp(&b.len())
    }

    fn sort(&self, nodes: &mut [Node]) {
        nodes.sort_by(|a, b| self.by_rules(a, b));
    }

    fn node(&self, atom: AtomId, path: Rc<Vec<AtomId>>) -> Node {
        let a = self.mol.atom(atom);
        Node {
            element: a.element,
            isotope: a.isotope,
            atom: Some(atom),
            path,
            duplicate_of: None,
        }
    }

    fn next(&self, node: &Node) -> Result<Vec<Node>, Error> {
        let Some(atom) = node.atom else {
            return Ok(Vec::new());
        };
        self.expanded.set(self.expanded.get() + 1);
        if self.expanded.get() > BUDGET || node.path.len() > 200 {
            return Err(unordered());
        }
        let previous = node.path.last().copied();
        let mut path = (*node.path).clone();
        path.push(atom);
        let path = Rc::new(path);
        let duplicate = |of: AtomId, index: usize| Node {
            element: self.mol.atom(of).element,
            isotope: None,
            atom: None,
            path: Rc::clone(&path),
            duplicate_of: (self.rule.get() > 0).then_some(index),
        };
        let mut found = Vec::new();
        for &b in &self.mol.atom(atom).bonds {
            let bond = self.mol.bond(b);
            let other = bond.other(atom);
            if other != self.centre {
                for _ in 1..bond.order {
                    let index = node
                        .path
                        .iter()
                        .position(|&x| x == other)
                        .unwrap_or(node.path.len() + 1);
                    found.push(duplicate(other, index));
                }
            }
            if Some(other) != previous {
                match node.path.iter().position(|&x| x == other) {
                    Some(index) => found.push(duplicate(other, index)),
                    None => found.push(self.node(other, Rc::clone(&path))),
                }
            }
        }
        self.sort(&mut found);
        Ok(found)
    }

    fn next_level(&self, nodes: &[Node]) -> Result<Vec<Vec<Node>>, Error> {
        let mut lists = nodes
            .iter()
            .map(|n| self.next(n))
            .collect::<Result<Vec<_>, _>>()?;
        lists.sort_by(|a, b| self.lists(a, b));
        Ok(lists)
    }

    /// Join the lists of equal rank, then split them into ranks of atoms.
    fn by_priority(&self, lists: Vec<Vec<Node>>) -> Vec<Vec<Node>> {
        let mut joined: Vec<(Vec<Node>, Vec<Node>)> = Vec::new();
        for list in lists {
            match joined.last_mut() {
                Some((first, all)) if self.lists(first, &list) == Cmp::Equal => all.extend(list),
                _ => joined.push((list.clone(), list)),
            }
        }
        let mut ranks = Vec::new();
        for (_, mut all) in joined {
            self.sort(&mut all);
            for chunk in all.chunk_by(|a, b| self.by_rules(a, b) == Cmp::Equal) {
                ranks.push(chunk.to_vec());
            }
        }
        ranks
    }

    fn compare(&self, a: AtomId, b: AtomId) -> Result<Cmp, Error> {
        for rule in 0..=2 {
            self.rule.set(rule);
            let path = Rc::new(vec![self.centre]);
            let one = self.node(a, Rc::clone(&path));
            let two = self.node(b, path);
            let order = self.by_rules(&one, &two);
            if order != Cmp::Equal {
                return Ok(order);
            }
            let mut queue = VecDeque::from([(vec![one], vec![two])]);
            while let Some((one, two)) = queue.pop_front() {
                let one = self.next_level(&one)?;
                let two = self.next_level(&two)?;
                // Level by level, from the highest list.
                for (x, y) in one.iter().rev().zip(two.iter().rev()) {
                    let order = self.lists(x, y);
                    if order != Cmp::Equal {
                        return Ok(order);
                    }
                }
                let order = one.len().cmp(&two.len());
                if order != Cmp::Equal {
                    return Ok(order);
                }
                let (one, two) = (self.by_priority(one), self.by_priority(two));
                for (x, y) in one.into_iter().zip(two).rev() {
                    queue.push_back((x, y));
                }
            }
        }
        Err(unordered())
    }
}

/// The neighbours of `centre`, apart from `ignored`, from the lowest priority.
pub(in crate::opsin) fn cip_neighbours(
    mol: &Molecule,
    centre: AtomId,
    ignored: Option<AtomId>,
) -> Ordering {
    let mut neighbours = mol.neighbours(centre);
    if let Some(ignored) = ignored
        && let Some(i) = neighbours.iter().position(|&n| n == ignored)
    {
        neighbours.remove(i);
    }
    let comparison = Comparison {
        mol,
        centre,
        rule: Cell::new(0),
        expanded: Cell::new(0),
    };
    let mut sorted: Vec<AtomId> = Vec::with_capacity(neighbours.len());
    for atom in neighbours {
        let mut at = sorted.len();
        while at > 0 && comparison.compare(sorted[at - 1], atom)? == Cmp::Greater {
            at -= 1;
        }
        sorted.insert(at, atom);
    }
    Ok(sorted)
}
