//! Names of the groups hanging from a parent.

use super::rings::{self, Ring};
use crate::helpers::{alkane_stem, halogen_prefix, multiplier};
use chematic_core::{AtomIdx, BondOrder, Molecule, implicit_hcount};
use std::cell::RefCell;
use std::collections::HashMap;

/// Deepest nesting of one group in another.
const MAX_DEPTH: usize = 6;

/// Spellings of the hydrogen positions of a ring that are tried.
pub(super) const HYDROGEN_STYLES: usize = 5;

pub(super) struct Graph<'a> {
    pub(super) mol: &'a Molecule,
    pub(super) rings: Vec<Ring>,
    /// The ring system each atom belongs to.
    pub(super) ring_of: Vec<Option<usize>>,
    aromatic: Molecule,
    /// Groups named so far, by atom, atom it hangs from, style and depth:
    /// proposals for different parents share most of them.
    named: RefCell<HashMap<GroupKey, Option<String>>>,
}

/// Atom, the atom it hangs from, hydrogen style and nesting depth.
type GroupKey = (AtomIdx, AtomIdx, usize, usize);

impl<'a> Graph<'a> {
    pub(super) fn new(mol: &'a Molecule) -> Option<Self> {
        let plain = mol.atoms().all(|(i, a)| {
            let element = a.element.atomic_number();
            let nitro = a.charge == 0 || is_nitro_atom(mol, i);
            matches!(element, 6 | 7 | 8 | 9 | 16 | 17 | 35 | 53) && a.isotope.is_none() && nitro
        });
        if !plain || mol.atom_count() > super::MAX_ATOMS {
            return None;
        }
        let mut ring_of = vec![None; mol.atom_count()];
        let mut rings = Vec::new();
        for atoms in rings::systems(mol) {
            let ring = rings::ring(mol, &atoms)?;
            for a in &ring.atoms {
                ring_of[a.0 as usize] = Some(rings.len());
            }
            rings.push(ring);
        }
        Some(Self {
            mol,
            rings,
            ring_of,
            aromatic: chematic_perception::apply_aromaticity(mol),
            named: RefCell::default(),
        })
    }

    pub(super) fn element(&self, atom: AtomIdx) -> u8 {
        self.mol.atom(atom).element.atomic_number()
    }

    pub(super) fn hydrogens(&self, atom: AtomIdx) -> usize {
        usize::from(implicit_hcount(self.mol, atom))
    }

    /// The heavy neighbours of `atom` outside `inside`, with bond orders.
    pub(super) fn outside(&self, atom: AtomIdx, inside: &[AtomIdx]) -> Vec<(AtomIdx, BondOrder)> {
        self.mol
            .neighbors(atom)
            .filter(|(n, _)| !inside.contains(n) && self.element(*n) != 1)
            .map(|(n, b)| (n, self.mol.bond(b).order))
            .collect()
    }

    /// A nitro group's nitrogen, however it is written.
    pub(super) fn is_nitro(&self, atom: AtomIdx) -> bool {
        is_nitro_atom(self.mol, atom)
    }

    /// The name of the group that starts at `atom` and hangs from `from`.
    pub(super) fn group(
        &self,
        atom: AtomIdx,
        from: AtomIdx,
        style: usize,
        depth: usize,
    ) -> Option<String> {
        if depth > MAX_DEPTH {
            return None;
        }
        let key = (atom, from, style, depth);
        if let Some(known) = self.named.borrow().get(&key) {
            return known.clone();
        }
        let name = self.name_group(atom, from, style, depth);
        self.named.borrow_mut().insert(key, name.clone());
        name
    }

    fn name_group(
        &self,
        atom: AtomIdx,
        from: AtomIdx,
        style: usize,
        depth: usize,
    ) -> Option<String> {
        let order = self.mol.bond_between(from, atom).map(|(_, b)| b.order)?;
        if order == BondOrder::Double {
            return (self.element(atom) == 8).then(|| "oxo".to_string());
        }
        if self.ring_of[atom.0 as usize].is_some() {
            return self.ring_group(atom, from, style, depth);
        }
        let rest = self.outside(atom, &[from]);
        match self.element(atom) {
            8 => self.oxygen_group(atom, &rest, style, depth),
            7 => self.nitrogen_group(atom, &rest, style, depth),
            16 => self.sulfur_group(atom, &rest, style, depth),
            6 => self.carbon_group(atom, from, &rest, style, depth),
            other => rest
                .is_empty()
                .then(|| halogen_prefix(other).map(str::to_string))?,
        }
    }

    fn oxygen_group(
        &self,
        atom: AtomIdx,
        rest: &[(AtomIdx, BondOrder)],
        style: usize,
        depth: usize,
    ) -> Option<String> {
        match rest {
            [] => Some("hydroxy".to_string()),
            [(next, _)] => {
                let group = self.group(*next, atom, style, depth + 1)?;
                Some(match group.as_str() {
                    "methyl" => "methoxy".to_string(),
                    "ethyl" => "ethoxy".to_string(),
                    "propyl" => "propoxy".to_string(),
                    "butyl" => "butoxy".to_string(),
                    "phenyl" => "phenoxy".to_string(),
                    _ => format!("{}oxy", enclose(&group)),
                })
            }
            _ => None,
        }
    }

    fn nitrogen_group(
        &self,
        atom: AtomIdx,
        rest: &[(AtomIdx, BondOrder)],
        style: usize,
        depth: usize,
    ) -> Option<String> {
        if self.is_nitro(atom) {
            return Some("nitro".to_string());
        }
        if rest.iter().any(|(_, o)| *o != BondOrder::Single) {
            return None;
        }
        let groups = rest
            .iter()
            .map(|(next, _)| self.group(*next, atom, style, depth + 1))
            .collect::<Option<Vec<_>>>()?;
        Some(format!("{}amino", side_by_side(groups)?))
    }

    fn sulfur_group(
        &self,
        atom: AtomIdx,
        rest: &[(AtomIdx, BondOrder)],
        style: usize,
        depth: usize,
    ) -> Option<String> {
        let oxo = rest
            .iter()
            .filter(|(n, o)| *o == BondOrder::Double && self.element(*n) == 8)
            .count();
        let others: Vec<AtomIdx> = rest
            .iter()
            .filter(|(_, o)| *o == BondOrder::Single)
            .map(|(n, _)| *n)
            .collect();
        if oxo + others.len() != rest.len() || others.len() > 1 {
            return None;
        }
        let ending = match oxo {
            0 => "sulfanyl",
            1 => "sulfinyl",
            2 => "sulfonyl",
            _ => return None,
        };
        let Some(&next) = others.first() else {
            return (oxo == 0).then(|| "sulfanyl".to_string());
        };
        if oxo == 2 && self.element(next) == 7 && self.outside(next, &[atom]).is_empty() {
            return Some("sulfamoyl".to_string());
        }
        let group = self.group(next, atom, style, depth + 1)?;
        Some(format!("{}{ending}", enclose(&group)))
    }

    /// A group starting at a carbon outside any ring.
    fn carbon_group(
        &self,
        atom: AtomIdx,
        from: AtomIdx,
        rest: &[(AtomIdx, BondOrder)],
        style: usize,
        depth: usize,
    ) -> Option<String> {
        if let [(n, BondOrder::Triple)] = rest
            && self.element(*n) == 7
        {
            return Some("cyano".to_string());
        }
        let oxo = rest
            .iter()
            .position(|(n, o)| *o == BondOrder::Double && self.element(*n) == 8);
        if let Some(oxo) = oxo {
            let others: Vec<AtomIdx> = rest
                .iter()
                .enumerate()
                .filter(|(i, _)| *i != oxo)
                .map(|(_, (n, _))| *n)
                .collect();
            match others[..] {
                [] => return Some("formyl".to_string()),
                [next] if self.element(next) != 6 => {
                    return self.acid_group(atom, next, style, depth);
                }
                [next] if self.ring_of[next.0 as usize].is_some() => {
                    let group = self.group(next, atom, style, depth + 1)?;
                    return Some(match group.strip_suffix("phenyl") {
                        Some(substituents) => format!("{substituents}benzoyl"),
                        None => format!("{}carbonyl", enclose(&group)),
                    });
                }
                _ => {}
            }
        }
        self.alkyl(atom, from, style, depth)
    }

    /// `carboxy`, `carbamoyl` or `...oxycarbonyl`.
    fn acid_group(
        &self,
        carbon: AtomIdx,
        hetero: AtomIdx,
        style: usize,
        depth: usize,
    ) -> Option<String> {
        let rest = self.outside(hetero, &[carbon]);
        match self.element(hetero) {
            8 if rest.is_empty() => Some("carboxy".to_string()),
            8 => {
                let group = self.oxygen_group(hetero, &rest, style, depth)?;
                Some(format!("{group}carbonyl"))
            }
            7 if rest.iter().all(|(_, o)| *o == BondOrder::Single) => {
                let groups = rest
                    .iter()
                    .map(|(next, _)| self.group(*next, hetero, style, depth + 1))
                    .collect::<Option<Vec<_>>>()?;
                Some(format!("{}carbamoyl", side_by_side(groups)?))
            }
            _ => None,
        }
    }

    /// The carbons reachable from `atom` without rings, carbonyl carbons of
    /// acids and nitriles included.
    fn chain_paths(
        &self,
        atom: AtomIdx,
        from: AtomIdx,
        path: &mut Vec<AtomIdx>,
    ) -> Vec<Vec<AtomIdx>> {
        path.push(atom);
        let mut paths = Vec::new();
        for (next, _) in self.outside(atom, &[from]) {
            if self.element(next) == 6 && self.ring_of[next.0 as usize].is_none() {
                paths.extend(self.chain_paths(next, atom, path));
            }
        }
        if paths.is_empty() {
            paths.push(path.clone());
        }
        path.pop();
        paths
    }

    /// `propyl`, `propan-2-yl`, `2-hydroxyethyl`, `prop-2-enyl`.
    fn alkyl(&self, atom: AtomIdx, from: AtomIdx, style: usize, depth: usize) -> Option<String> {
        // Longest chain through the attachment: the two longest arms.
        let mut arms: Vec<Vec<AtomIdx>> = Vec::new();
        for (next, _) in self.outside(atom, &[from]) {
            if self.element(next) == 6 && self.ring_of[next.0 as usize].is_none() {
                let longest = self
                    .chain_paths(next, atom, &mut Vec::new())
                    .into_iter()
                    .max_by_key(Vec::len)?;
                arms.push(longest);
            }
        }
        arms.sort_by_key(|a| std::cmp::Reverse(a.len()));
        let mut chain: Vec<AtomIdx> = Vec::new();
        if let Some(second) = arms.get(1) {
            chain.extend(second.iter().rev());
        }
        chain.push(atom);
        if let Some(first) = arms.first() {
            chain.extend(first.iter());
        }
        let mut reversed = chain.clone();
        reversed.reverse();
        let at = |c: &[AtomIdx]| c.iter().position(|&a| a == atom);
        if at(&reversed)? < at(&chain)? {
            chain = reversed;
        }
        let position = at(&chain)? + 1;
        let mut held = chain.clone();
        held.push(from);
        let prefixes = self.prefixes(&chain, &held, style, depth, |i| (i + 1).to_string())?;
        let stem = alkane_stem(chain.len());
        let unsaturation = self.unsaturation(&chain)?;
        let tail = match (position, unsaturation.as_str()) {
            (1, "an") => "yl".to_string(),
            (1, ene) => format!("{ene}yl"),
            (n, ene) => format!("{ene}-{n}-yl"),
        };
        // A one-carbon chain needs no locants.
        let prefixes = if chain.len() == 1 && prefixes.iter().all(|p| p.1 == prefixes[0].1) {
            drop_locants(&prefixes)
        } else {
            prefixes
        };
        let name = join(&spell(&prefixes)?, &format!("{stem}{tail}"));
        Some(match name.as_str() {
            "1-oxoethyl" => "acetyl".to_string(),
            "phenylmethyl" => "benzyl".to_string(),
            _ => name,
        })
    }

    /// `an`, `-2-en`, `-1,3-dien`, `-2-yn` for a chain numbered in order.
    pub(super) fn unsaturation(&self, chain: &[AtomIdx]) -> Option<String> {
        let mut doubles = Vec::new();
        let mut triples = Vec::new();
        for (i, pair) in chain.windows(2).enumerate() {
            match self.mol.bond_between(pair[0], pair[1])?.1.order {
                BondOrder::Double => doubles.push(i + 1),
                BondOrder::Triple => triples.push(i + 1),
                _ => {}
            }
        }
        // Two carbons have one place for a multiple bond.
        if chain.len() == 2 && doubles.len() + triples.len() == 1 {
            return Some(if triples.is_empty() { "en" } else { "yn" }.to_string());
        }
        let list = |l: &[usize]| {
            l.iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(",")
        };
        Some(match (doubles.len(), triples.len()) {
            (0, 0) => "an".to_string(),
            (d, 0) => format!("{}-{}-{}en", linking(d), list(&doubles), multiplier(d)?),
            (0, t) => format!("{}-{}-{}yn", linking(t), list(&triples), multiplier(t)?),
            _ => return None,
        })
    }

    /// Every group on `atoms` except toward `held`, with its locant.
    pub(super) fn prefixes(
        &self,
        atoms: &[AtomIdx],
        held: &[AtomIdx],
        style: usize,
        depth: usize,
        locant: impl Fn(usize) -> String,
    ) -> Option<Vec<(String, String)>> {
        let mut found = Vec::new();
        for (i, &atom) in atoms.iter().enumerate() {
            for (next, _) in self.outside(atom, held) {
                found.push((locant(i), self.group(next, atom, style, depth + 1)?));
            }
        }
        Some(found)
    }

    /// `parent` (the ring's name) with the indicated hydrogen and `hydro`
    /// prefixes that `style` gives this numbering.
    pub(super) fn with_hydrogens(
        &self,
        ring: &Ring,
        numbering: &[AtomIdx],
        style: usize,
        parent: &str,
    ) -> String {
        if !ring.unsaturated_parent {
            return parent.to_string();
        }
        let pyrrole: Vec<usize> = (0..ring.numbered)
            .filter(|&i| {
                let a = numbering[i];
                self.aromatic.atom(a).aromatic
                    && self.element(a) == 7
                    && self.mol.neighbors(a).count() + self.hydrogens(a) == 3
            })
            .map(|i| i + 1)
            .collect();
        // Positions with no double bond in or out of the ring.
        let saturated: Vec<usize> = (0..ring.numbered)
            .filter(|&i| {
                let a = numbering[i];
                !self.aromatic.atom(a).aromatic
                    && !matches!(self.element(a), 8 | 16)
                    && self
                        .mol
                        .neighbors(a)
                        .all(|(_, b)| self.mol.bond(b).order == BondOrder::Single)
            })
            .map(|i| i + 1)
            .collect();
        let indicated = |n: &usize| format!("{n}H-");
        let hydro = |places: &[usize]| {
            let list: Vec<String> = places.iter().map(ToString::to_string).collect();
            match multiplier(places.len()) {
                Some(m) if places.len().is_multiple_of(2) && !places.is_empty() => {
                    format!("{}-{m}hydro", list.join(","))
                }
                _ => String::new(),
            }
        };
        let marked =
            |place: Option<&usize>| format!("{}{parent}", place.map(indicated).unwrap_or_default());
        match style {
            0 => marked(pyrrole.first()),
            2 => marked(saturated.first()),
            3 => join(&hydro(&saturated), parent),
            4 => {
                let first = pyrrole.first().or(saturated.first());
                let rest: Vec<usize> = saturated
                    .iter()
                    .copied()
                    .filter(|n| Some(n) != first)
                    .collect();
                join(&hydro(&rest), &marked(first))
            }
            _ => parent.to_string(),
        }
    }

    /// `phenyl`, `pyridin-3-yl`, `4-methylpiperazin-1-yl`.
    fn ring_group(
        &self,
        atom: AtomIdx,
        from: AtomIdx,
        style: usize,
        depth: usize,
    ) -> Option<String> {
        let ring = &self.rings[self.ring_of[atom.0 as usize]?];
        let mut held = ring.atoms.clone();
        held.push(from);
        let mut best: Option<(Vec<usize>, &Vec<AtomIdx>)> = None;
        for numbering in &ring.numberings {
            let at = numbering.iter().position(|&a| a == atom)?;
            if at >= ring.numbered {
                continue;
            }
            let mut key = vec![at];
            for (i, &a) in numbering.iter().enumerate() {
                key.extend(self.outside(a, &held).iter().map(|_| i));
            }
            if best.as_ref().is_none_or(|(k, _)| key < *k) {
                best = Some((key, numbering));
            }
        }
        let (key, numbering) = best?;
        let prefixes = self.prefixes(numbering, &held, style, depth, |i| (i + 1).to_string())?;
        let locant = key[0] + 1;
        let base = if ring.benzene {
            "phenyl".to_string()
        } else if ring.carbocycle {
            format!("{}yl", ring.stem.trim_end_matches("an"))
        } else {
            let name = format!("{}-{locant}-yl", ring.stem);
            self.with_hydrogens(ring, numbering, style, &name)
        };
        Some(join(&spell(&prefixes)?, &base))
    }
}

fn is_nitro_atom(mol: &Molecule, atom: AtomIdx) -> bool {
    let element = |a: AtomIdx| mol.atom(a).element.atomic_number();
    let nitro_nitrogen = |n: AtomIdx| {
        element(n) == 7
            && mol.neighbors(n).count() == 3
            && mol
                .neighbors(n)
                .filter(|(o, _)| element(*o) == 8 && mol.neighbors(*o).count() == 1)
                .count()
                == 2
    };
    nitro_nitrogen(atom)
        || (element(atom) == 8 && mol.neighbors(atom).any(|(n, _)| nitro_nitrogen(n)))
}

/// Prefixes that are written without parentheses.
const PLAIN: &[&str] = &[
    "fluoro",
    "chloro",
    "bromo",
    "iodo",
    "hydroxy",
    "amino",
    "oxo",
    "nitro",
    "cyano",
    "methyl",
    "ethyl",
    "propyl",
    "butyl",
    "methoxy",
    "ethoxy",
    "phenyl",
    "acetyl",
    "carboxy",
    "carbamoyl",
    "sulfamoyl",
    "formyl",
    "benzyl",
    "ethenyl",
    "cyclopropyl",
    "cyclobutyl",
    "cyclopentyl",
    "cyclohexyl",
    "benzoyl",
    "acetyl",
    "sulfanyl",
];

pub(super) fn enclose(name: &str) -> String {
    if PLAIN.contains(&name) {
        name.to_string()
    } else if name.contains('[') {
        format!("{{{name}}}")
    } else if name.contains('(') {
        format!("[{name}]")
    } else {
        format!("({name})")
    }
}

/// Two or three groups on one atom: `dimethyl`, `(ethyl)(methyl)`.
fn side_by_side(mut groups: Vec<String>) -> Option<String> {
    groups.sort_by_key(|g| letters(g));
    Some(match groups.as_slice() {
        [] => String::new(),
        [one] => enclose(one),
        [a, b] if a == b && PLAIN.contains(&a.as_str()) => format!("di{a}"),
        [a, b] if a == b => format!("bis({a})"),
        [a, b] => format!("{}({b})", enclose(a)),
        _ => return None,
    })
}

fn letters(name: &str) -> String {
    name.chars().filter(char::is_ascii_alphabetic).collect()
}

fn drop_locants(prefixes: &[(String, String)]) -> Vec<(String, String)> {
    prefixes
        .iter()
        .map(|(_, name)| (String::new(), name.clone()))
        .collect()
}

/// Prefixes grouped, multiplied and in alphabetical order.
pub(super) fn spell(prefixes: &[(String, String)]) -> Option<String> {
    let mut groups: Vec<(&str, Vec<&str>)> = Vec::new();
    for (locant, name) in prefixes {
        match groups.iter_mut().find(|(n, _)| n == name) {
            Some(group) => group.1.push(locant),
            None => groups.push((name, vec![locant])),
        }
    }
    groups.sort_by_key(|(name, _)| letters(name));
    let mut out = String::new();
    for (name, locants) in groups {
        let count = locants.len();
        let word = match (count, PLAIN.contains(&name)) {
            (1, _) => enclose(name),
            (_, true) => format!("{}{name}", group_multiplier(count)?),
            (2, false) => format!("bis({name})"),
            (3, false) => format!("tris({name})"),
            _ => return None,
        };
        if !out.is_empty() {
            out.push('-');
        }
        if locants.iter().all(|l| !l.is_empty()) {
            out.push_str(&locants.join(","));
            out.push('-');
        }
        out.push_str(&word);
    }
    Some(out)
}

/// Prefixes followed by a parent, hyphenated before a locant.
pub(super) fn join(prefixes: &str, parent: &str) -> String {
    let locant = parent.starts_with(|c: char| c.is_ascii_digit());
    if locant && !prefixes.is_empty() {
        format!("{prefixes}-{parent}")
    } else {
        format!("{prefixes}{parent}")
    }
}

/// The `a` of `buta-1,3-diene`.
fn linking(count: usize) -> &'static str {
    if count > 1 { "a" } else { "" }
}

/// Multipliers for identical simple prefixes, past [`multiplier`]'s range.
fn group_multiplier(count: usize) -> Option<&'static str> {
    multiplier(count).or(match count {
        7 => Some("hepta"),
        8 => Some("octa"),
        9 => Some("nona"),
        10 => Some("deca"),
        _ => None,
    })
}
