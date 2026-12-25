//! Choosing a parent and its suffix, and writing the whole name.

use super::rings::Ring;
use super::substituents::{Graph, HYDROGEN_STYLES, join, spell};
use crate::helpers::{alkane_stem, multiplier};
use chematic_core::{AtomIdx, BondOrder};
use std::collections::HashSet;

/// Suffix classes in increasing seniority (IUPAC P-41).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Class {
    None,
    Amine,
    Thiol,
    Alcohol,
    Ketone,
    Aldehyde,
    Nitrile,
    Sulfonamide,
    Amide,
    Ester,
    Acid,
}

/// One suffix group on a parent atom: the atoms it takes and the atom whose
/// groups are cited with `N-` (or, for an ester, as the leading word).
struct Suffix {
    position: usize,
    taken: Vec<AtomIdx>,
    substituted: Option<AtomIdx>,
}

/// A numbered parent.
struct Parent<'g> {
    atoms: Vec<AtomIdx>,
    ring: Option<&'g Ring>,
}

impl Parent<'_> {
    /// The suffix of `class` that `atom` (at `position`) carries, if any.
    fn suffix(&self, g: &Graph, class: Class, position: usize) -> Vec<Suffix> {
        let atom = self.atoms[position];
        let outside = g.outside(atom, &self.atoms);
        if self.ring.is_some() {
            outside
                .iter()
                .filter_map(|&(next, order)| ring_suffix(g, class, atom, next, order))
                .map(|(taken, substituted)| Suffix {
                    position,
                    taken,
                    substituted,
                })
                .collect()
        } else {
            chain_suffix(g, class, atom, &outside)
                .into_iter()
                .map(|(taken, substituted)| Suffix {
                    position,
                    taken,
                    substituted,
                })
                .collect()
        }
    }
}

type Taken = Option<(Vec<AtomIdx>, Option<AtomIdx>)>;

/// The oxygen double-bonded to `carbon`, and its other neighbours.
fn carbonyl(g: &Graph, carbon: AtomIdx, parent: &[AtomIdx]) -> Option<(AtomIdx, Vec<AtomIdx>)> {
    let rest = g.outside(carbon, parent);
    let oxo = rest
        .iter()
        .find(|(n, o)| *o == BondOrder::Double && g.element(*n) == 8)?
        .0;
    let others = rest.iter().map(|r| r.0).filter(|&n| n != oxo).collect();
    Some((oxo, others))
}

/// The acid, ester or amide that the carbonyl carbon `carbon` carries.
fn acid_derivative(g: &Graph, class: Class, carbon: AtomIdx, parent: &[AtomIdx]) -> Taken {
    let (oxo, others) = carbonyl(g, carbon, parent)?;
    let [hetero] = others[..] else {
        return None;
    };
    if g.ring_of[hetero.0 as usize].is_some() && class != Class::Amide {
        return None;
    }
    let alone = g.outside(hetero, &[carbon]).is_empty();
    let fits = match class {
        Class::Acid => g.element(hetero) == 8 && alone,
        Class::Ester => g.element(hetero) == 8 && !alone,
        Class::Amide => g.element(hetero) == 7 && g.ring_of[hetero.0 as usize].is_none(),
        _ => false,
    };
    fits.then(|| (vec![oxo, hetero], (!alone).then_some(hetero)))
}

/// A suffix on a ring atom, carried by its neighbour `next`.
fn ring_suffix(g: &Graph, class: Class, atom: AtomIdx, next: AtomIdx, order: BondOrder) -> Taken {
    let element = g.element(next);
    let outside_ring = g.ring_of[next.0 as usize].is_none();
    let rest = g.outside(next, &[atom]);
    match (class, order) {
        (Class::Ketone, BondOrder::Double) if element == 8 => Some((vec![next], None)),
        (Class::Alcohol, BondOrder::Single) if element == 8 && rest.is_empty() => {
            Some((vec![next], None))
        }
        (Class::Thiol, BondOrder::Single) if element == 16 && rest.is_empty() => {
            Some((vec![next], None))
        }
        (Class::Amine, BondOrder::Single) if element == 7 && outside_ring && !g.is_nitro(next) => {
            let plain = rest.iter().all(|&(n, o)| {
                o == BondOrder::Single && g.element(n) == 6 && carbonyl(g, n, &[next]).is_none()
            });
            plain.then(|| (vec![next], (!rest.is_empty()).then_some(next)))
        }
        (Class::Aldehyde, BondOrder::Single) if element == 6 && outside_ring => match rest[..] {
            [(o, BondOrder::Double)] if g.element(o) == 8 => Some((vec![next, o], None)),
            _ => None,
        },
        (Class::Nitrile, BondOrder::Single) if element == 6 && outside_ring => match rest[..] {
            [(n, BondOrder::Triple)] if g.element(n) == 7 => Some((vec![next, n], None)),
            _ => None,
        },
        (Class::Sulfonamide, BondOrder::Single) if element == 16 => sulfonamide(g, next, atom),
        (Class::Acid | Class::Ester | Class::Amide, BondOrder::Single)
            if element == 6 && outside_ring =>
        {
            acid_derivative(g, class, next, &[atom]).map(|(mut taken, n)| {
                taken.push(next);
                (taken, n)
            })
        }
        _ => None,
    }
}

fn sulfonamide(g: &Graph, sulfur: AtomIdx, from: AtomIdx) -> Taken {
    let rest = g.outside(sulfur, &[from]);
    let mut taken = vec![sulfur];
    let mut nitrogen = None;
    for (n, order) in rest {
        match (g.element(n), order) {
            (8, BondOrder::Double) => taken.push(n),
            (7, BondOrder::Single) if g.ring_of[n.0 as usize].is_none() => nitrogen = Some(n),
            _ => return None,
        }
    }
    let nitrogen = nitrogen?;
    let complete = taken.len() == 3;
    taken.push(nitrogen);
    let substituted = !g.outside(nitrogen, &[sulfur]).is_empty();
    complete.then_some((taken, substituted.then_some(nitrogen)))
}

/// A suffix on a chain carbon, which is itself part of the parent.
fn chain_suffix(
    g: &Graph,
    class: Class,
    atom: AtomIdx,
    outside: &[(AtomIdx, BondOrder)],
) -> Vec<(Vec<AtomIdx>, Option<AtomIdx>)> {
    let chain: Vec<AtomIdx> = vec![atom];
    let oxygens = |order: BondOrder| {
        outside
            .iter()
            .filter(move |(n, o)| *o == order && g.element(*n) == 8)
    };
    match class {
        Class::Acid | Class::Ester | Class::Amide => {
            let parent: Vec<AtomIdx> = g
                .mol
                .neighbors(atom)
                .map(|(n, _)| n)
                .filter(|n| !outside.iter().any(|o| o.0 == *n))
                .collect();
            acid_derivative(g, class, atom, &parent)
                .into_iter()
                .collect()
        }
        // An aldehyde carbon keeps a hydrogen; a ketone carbon has two
        // other neighbours.
        Class::Ketone | Class::Aldehyde => oxygens(BondOrder::Double)
            .filter(|_| (g.hydrogens(atom) > 0) == (class == Class::Aldehyde))
            .map(|&(n, _)| (vec![n], None))
            .collect(),
        Class::Alcohol => oxygens(BondOrder::Single)
            .filter(|(n, _)| g.outside(*n, &chain).is_empty())
            .map(|&(n, _)| (vec![n], None))
            .collect(),
        Class::Nitrile => outside
            .iter()
            .filter(|(n, o)| *o == BondOrder::Triple && g.element(*n) == 7)
            .map(|&(n, _)| (vec![n], None))
            .collect(),
        Class::Amine | Class::Thiol => outside
            .iter()
            .filter_map(|&(n, o)| ring_suffix(g, class, atom, n, o))
            .collect(),
        _ => Vec::new(),
    }
}

/// Every carbon chain (a path through carbons outside rings).
fn chains(g: &Graph) -> Vec<Vec<AtomIdx>> {
    let carbons: Vec<AtomIdx> = g
        .mol
        .atoms()
        .filter(|(i, a)| a.element.atomic_number() == 6 && g.ring_of[i.0 as usize].is_none())
        .map(|(i, _)| i)
        .collect();
    let mut paths = Vec::new();
    // A chain starts at an end: from the middle it would not be the whole arm.
    let ends = carbons.iter().filter(|&&c| {
        let inner = |n: &AtomIdx| g.element(*n) == 6 && g.ring_of[n.0 as usize].is_none();
        g.mol.neighbors(c).filter(|(n, _)| inner(n)).count() <= 1
    });
    for &start in ends {
        walk(g, start, &mut vec![start], &mut paths);
    }
    paths.sort_by_key(|p| std::cmp::Reverse(p.len()));
    paths.truncate(64);
    paths
}

fn walk(g: &Graph, atom: AtomIdx, path: &mut Vec<AtomIdx>, paths: &mut Vec<Vec<AtomIdx>>) {
    let mut ended = true;
    for (next, _) in g.outside(atom, path) {
        if g.element(next) == 6 && g.ring_of[next.0 as usize].is_none() {
            ended = false;
            path.push(next);
            walk(g, next, path, paths);
            path.pop();
        }
    }
    // Every path is found twice, once from each end: both numberings.
    if ended && paths.len() < 4000 {
        paths.push(path.clone());
    }
}

const CLASSES: [Class; 10] = [
    Class::Acid,
    Class::Ester,
    Class::Amide,
    Class::Sulfonamide,
    Class::Nitrile,
    Class::Aldehyde,
    Class::Ketone,
    Class::Alcohol,
    Class::Thiol,
    Class::Amine,
];

struct Candidate<'g> {
    parent: Parent<'g>,
    class: Class,
    suffixes: Vec<Suffix>,
    /// Sorts the preferred candidate first.
    key: (Class, usize, bool, usize, std::cmp::Reverse<Vec<usize>>),
}

fn candidate<'g>(g: &Graph, parent: Parent<'g>) -> Candidate<'g> {
    let mut class = Class::None;
    let mut suffixes = Vec::new();
    for possible in CLASSES {
        suffixes = (0..parent.atoms.len())
            .flat_map(|i| parent.suffix(g, possible, i))
            .collect();
        if !suffixes.is_empty() {
            class = possible;
            break;
        }
    }
    let taken: Vec<AtomIdx> = suffixes.iter().flat_map(|s| s.taken.clone()).collect();
    // Lowest locants: suffixes, then multiple bonds, then prefixes.
    let mut locants: Vec<usize> = suffixes.iter().map(|s| s.position).collect();
    if parent.ring.is_none() {
        let multiple = parent.atoms.windows(2).enumerate().filter(|(_, pair)| {
            g.mol
                .bond_between(pair[0], pair[1])
                .is_some_and(|(_, b)| b.order != BondOrder::Single)
        });
        locants.extend(multiple.map(|(i, _)| 50 + i));
    }
    for (i, &atom) in parent.atoms.iter().enumerate() {
        let others = g
            .outside(atom, &parent.atoms)
            .into_iter()
            .filter(|(n, _)| !taken.contains(n));
        locants.extend(others.map(|_| 100 + i));
    }
    let size = parent.ring.map_or(parent.atoms.len(), |r| r.atoms.len());
    let key = (
        class,
        suffixes.len(),
        parent.ring.is_some(),
        size,
        std::cmp::Reverse(locants),
    );
    Candidate {
        parent,
        class,
        suffixes,
        key,
    }
}

/// The proposals for one candidate with one spelling of hydrogen positions.
fn write(g: &Graph, c: &Candidate, style: usize) -> Option<String> {
    let parent = &c.parent;
    let taken: Vec<AtomIdx> = c.suffixes.iter().flat_map(|s| s.taken.clone()).collect();
    let mut held = parent.atoms.clone();
    held.extend(&taken);
    let numbered = parent.ring.map_or(parent.atoms.len(), |r| r.numbered);
    if parent.atoms.len() > numbered
        && parent.atoms[numbered..]
            .iter()
            .any(|&a| !g.outside(a, &parent.atoms).is_empty())
    {
        return None;
    }
    let mut prefixes = g.prefixes(&parent.atoms, &held, style, 0, |i| (i + 1).to_string())?;
    let mut leading = String::new();
    for suffix in &c.suffixes {
        let Some(atom) = suffix.substituted else {
            continue;
        };
        for (next, _) in g.outside(atom, &held) {
            let name = g.group(next, atom, style, 1)?;
            if c.class == Class::Ester {
                leading = format!("{name} ");
            } else {
                prefixes.push(("N".to_string(), name));
            }
        }
    }
    // One carbon, one possible position: no locants.
    let only = parent.ring.is_none() && parent.atoms.len() == 1
        || parent.ring.is_some_and(|r| r.carbocycle) && prefixes.len() + c.suffixes.len() == 1;
    if only && prefixes.windows(2).all(|p| p[0].1 == p[1].1) {
        for p in prefixes.iter_mut().filter(|p| p.0 != "N") {
            p.0.clear();
        }
    }
    let body = match parent.ring {
        Some(ring) => ring_body(g, c, ring, style, only)?,
        None => chain_body(g, c, !prefixes.is_empty())?,
    };
    Some(format!("{leading}{}", join(&spell(&prefixes)?, &body)))
}

fn suffix_word(class: Class, ring: bool) -> Option<&'static str> {
    Some(match (class, ring) {
        (Class::Acid, true) => "carboxylic acid",
        (Class::Acid, false) => "oic acid",
        (Class::Ester, true) => "carboxylate",
        (Class::Ester, false) => "oate",
        (Class::Amide, true) => "carboxamide",
        (Class::Amide, false) => "amide",
        (Class::Sulfonamide, true) => "sulfonamide",
        (Class::Nitrile, true) => "carbonitrile",
        (Class::Nitrile, false) => "nitrile",
        (Class::Aldehyde, true) => "carbaldehyde",
        (Class::Aldehyde, false) => "al",
        (Class::Ketone, _) => "one",
        (Class::Alcohol, _) => "ol",
        (Class::Thiol, _) => "thiol",
        (Class::Amine, _) => "amine",
        _ => return None,
    })
}

/// `-2,6-dione`, `-3-carboxylic acid`; `stem` keeps its `e` before a consonant.
fn with_suffix(stem: &str, e: bool, c: &Candidate, locants: bool) -> Option<String> {
    let word = suffix_word(c.class, c.parent.ring.is_some())?;
    let count = c.suffixes.len();
    let many = multiplier(count)?;
    let vowel = many.is_empty() && word.starts_with(['a', 'o']);
    let e = if e && !vowel { "e" } else { "" };
    let list: Vec<String> = c
        .suffixes
        .iter()
        .map(|s| (s.position + 1).to_string())
        .collect();
    Some(if locants {
        format!("{stem}{e}-{}-{many}{word}", list.join(","))
    } else {
        format!("{stem}{e}{many}{word}")
    })
}

fn ring_body(g: &Graph, c: &Candidate, ring: &Ring, style: usize, only: bool) -> Option<String> {
    let spelled = |name: &str| g.with_hydrogens(ring, &c.parent.atoms, style, name);
    let e = if ring.e { "e" } else { "" };
    if c.class == Class::None {
        return Some(spelled(&format!("{}{e}", ring.stem)));
    }
    if ring.benzene && c.suffixes.len() == 1 {
        let retained = match c.class {
            Class::Acid => "benzoic acid",
            Class::Ester => "benzoate",
            Class::Amide => "benzamide",
            Class::Nitrile => "benzonitrile",
            Class::Aldehyde => "benzaldehyde",
            Class::Alcohol => "phenol",
            Class::Amine => "aniline",
            _ => "",
        };
        if !retained.is_empty() {
            return Some(retained.to_string());
        }
    }
    let name = with_suffix(&ring.stem, ring.e, c, !only)?;
    Some(spelled(&name))
}

fn chain_body(g: &Graph, c: &Candidate, has_prefixes: bool) -> Option<String> {
    let length = c.parent.atoms.len();
    let stem = format!(
        "{}{}",
        alkane_stem(length),
        g.unsaturation(&c.parent.atoms)?
    );
    if c.class == Class::None {
        return Some(format!("{stem}e"));
    }
    let at_ends = matches!(
        c.class,
        Class::Acid | Class::Ester | Class::Amide | Class::Nitrile | Class::Aldehyde
    );
    let locants = !at_ends && length > 1;
    // Ethenol and ethylamine have one position to be at.
    let locants =
        locants && !(length == 2 && c.suffixes.len() == 1 && !has_prefixes && stem.ends_with("an"));
    let name = with_suffix(&stem, true, c, locants)?;
    Some(match name.as_str() {
        "ethanoic acid" => "acetic acid".to_string(),
        "ethanoate" => "acetate".to_string(),
        "ethanamide" => "acetamide".to_string(),
        "ethanenitrile" => "acetonitrile".to_string(),
        _ => name,
    })
}

/// Names to try, the preferred parent and numbering first.
pub(super) fn proposals<'g>(g: &'g Graph) -> impl Iterator<Item = String> + 'g {
    let ring_parents = g.rings.iter().flat_map(|ring| {
        ring.numberings.iter().map(move |n| Parent {
            atoms: n.clone(),
            ring: Some(ring),
        })
    });
    let chain_parents = chains(g)
        .into_iter()
        .map(|atoms| Parent { atoms, ring: None });
    let mut candidates: Vec<Candidate> = ring_parents
        .chain(chain_parents)
        .map(|p| candidate(g, p))
        .collect();
    candidates.sort_by(|a, b| b.key.cmp(&a.key));
    // Hydrogen positions are only spelled for unsaturated ring parents.
    let styles = if g.rings.iter().any(|r| r.unsaturated_parent) {
        HYDROGEN_STYLES
    } else {
        1
    };
    let mut seen = HashSet::new();
    candidates
        .into_iter()
        .take(120)
        .flat_map(move |c| (0..styles).filter_map(move |style| write(g, &c, style)))
        .filter(move |name| seen.insert(name.clone()))
}
