//! `FragmentTools` and the locant lookups of `Fragment` and `Atom`: searching,
//! labelling and unsaturating the fragments of a [`Molecule`].

use std::cmp::Ordering;
use std::collections::{HashMap, HashSet, VecDeque};

use super::Error;
use super::chem::{AtomId, AtomParity, BondId, FragId, Molecule, is_element_symbol_locant};
use super::electronegativity::pauling;
use super::valency;

type Result<T> = std::result::Result<T, Error>;

const HYDROGEN: u8 = 1;
const CARBON: u8 = 6;
const NITROGEN: u8 = 7;
const OXYGEN: u8 = 8;
const SILICON: u8 = 14;
const PHOSPHORUS: u8 = 15;

pub(crate) fn is_chalcogen(element: u8) -> bool {
    matches!(element, 8 | 16 | 34 | 52)
}

/// Number of trailing primes, not counting a first character.
pub(crate) fn count_primes(locant: &str) -> usize {
    locant
        .bytes()
        .skip(1)
        .rev()
        .take_while(|&c| c == b'\'')
        .count()
}

/// `\d+[a-z]?'*` with an optional `^\d+`.
pub(crate) fn is_numeric_locant(locant: &str) -> bool {
    let b = locant.as_bytes();
    let digits = |from: usize| b[from..].iter().take_while(|c| c.is_ascii_digit()).count();
    let mut i = digits(0);
    if i == 0 {
        return false;
    }
    if b.get(i) == Some(&b'^') {
        let more = digits(i + 1);
        if more == 0 {
            return false;
        }
        i += 1 + more;
    }
    if b.get(i).is_some_and(u8::is_ascii_lowercase) {
        i += 1;
    }
    b[i..].iter().all(|&c| c == b'\'')
}

/// A locant such as `N'5`: element, primes and the backbone locant.
fn amino_acid_style_locant(locant: &str) -> Option<(&str, &str, &str)> {
    let b = locant.as_bytes();
    if !b.first()?.is_ascii_uppercase() {
        return None;
    }
    // `Nalpha` is nitrogen at alpha, not sodium.
    let two = b.get(1).is_some_and(u8::is_ascii_lowercase);
    two.then(|| split_amino_acid_locant(locant, 2))
        .flatten()
        .or_else(|| split_amino_acid_locant(locant, 1))
}

fn split_amino_acid_locant(locant: &str, element_end: usize) -> Option<(&str, &str, &str)> {
    let b = locant.as_bytes();
    let primes_end = element_end + b[element_end..].iter().take_while(|&&c| c == b'\'').count();
    let rest = &locant[primes_end..];
    let base = rest.trim_end_matches('\'');
    let greek = matches!(
        base,
        "alpha" | "beta" | "gamma" | "delta" | "epsilon" | "zeta" | "eta" | "omega"
    );
    (greek || (is_numeric_locant(base) && !base.contains('\''))).then(|| {
        (
            &locant[..element_end],
            &locant[element_end..primes_end],
            rest,
        )
    })
}

impl Molecule {
    pub(crate) fn element(&self, atom: AtomId) -> u8 {
        self.atom(atom).element
    }

    pub(crate) fn is_suffix_atom(&self, atom: AtomId) -> bool {
        self.atom(atom).kind == "suffix"
    }

    fn has_numeric_locant(&self, atom: AtomId) -> bool {
        self.atom(atom)
            .locants()
            .iter()
            .any(|l| is_numeric_locant(l))
    }

    pub(crate) fn element_symbol_locants(&self, atom: AtomId) -> Vec<String> {
        self.atom(atom)
            .locants()
            .iter()
            .filter(|l| super::chem::is_element_symbol_locant(l))
            .cloned()
            .collect()
    }

    /// `Fragment.getAtomByLocant`, including `N5` style locants.
    pub(crate) fn atom_by_locant(&self, frag: FragId, locant: &str) -> Option<AtomId> {
        if let Some(atom) = self.mapped_locant(frag, locant) {
            return Some(atom);
        }
        let (element, primes, base) = amino_acid_style_locant(locant)?;
        let backbone = self.mapped_locant(frag, base)?;
        self.atom_by_amino_acid_locant(backbone, element, primes)
    }

    pub(crate) fn require_locant(&self, frag: FragId, locant: &str) -> Result<AtomId> {
        self.atom_by_locant(frag, locant)
            .ok_or_else(|| Error::new(format!("Could not find the atom with locant {locant}.")))
    }

    /// `Atom.hasLocant`.
    pub(crate) fn atom_has_locant(&self, atom: AtomId, locant: &str) -> bool {
        if self.atom(atom).locants().iter().any(|l| l == locant) {
            return true;
        }
        let Some((element, primes, base)) = amino_acid_style_locant(locant) else {
            return false;
        };
        if self.symbol(atom) != element {
            return false;
        }
        if !primes.is_empty() && !self.atom_has_locant(atom, &format!("{element}{primes}")) {
            return false;
        }
        self.search_non_suffix_locant(atom, base).is_some()
    }

    fn search_non_suffix_locant(&self, start: AtomId, target: &str) -> Option<AtomId> {
        let mut stack = vec![start];
        let mut visited = HashSet::new();
        while let Some(current) = stack.pop() {
            visited.insert(current);
            for neighbour in self.neighbours(current) {
                if visited.contains(&neighbour) {
                    continue;
                }
                let locants: Vec<&String> = self
                    .atom(neighbour)
                    .locants()
                    .iter()
                    .filter(|l| !super::chem::is_element_symbol_locant(l))
                    .collect();
                if !locants.is_empty() && !self.is_suffix_atom(neighbour) {
                    if locants.iter().any(|l| *l == target) {
                        return Some(neighbour);
                    }
                    continue;
                }
                // A tree is walked at most once per bond.
                if stack.len() > self.bonds.len() {
                    return None;
                }
                stack.push(neighbour);
            }
        }
        None
    }

    /// The first atom outside the suffixes, reached through unnumbered atoms,
    /// if it has `target` as a locant.
    pub(crate) fn depth_first_non_suffix_locant(
        &self,
        start: AtomId,
        target: &str,
    ) -> Option<AtomId> {
        let mut stack = vec![start];
        let mut visited = HashSet::new();
        while let Some(current) = stack.pop() {
            visited.insert(current);
            for neighbour in self.neighbours(current) {
                if visited.contains(&neighbour) {
                    continue;
                }
                let atom = self.atom(neighbour);
                let mut numbered = atom
                    .locants()
                    .iter()
                    .filter(|l| !is_element_symbol_locant(l))
                    .peekable();
                if atom.kind != "suffix" && numbered.peek().is_some() {
                    if numbered.any(|l| l == target) {
                        return Some(neighbour);
                    }
                    continue;
                }
                if stack.len() > self.bonds.len() {
                    return None;
                }
                stack.push(neighbour);
            }
        }
        None
    }

    /// The first atom reached that has a numeric locant.
    pub(crate) fn search_numeric_locant(&self, start: AtomId) -> Option<AtomId> {
        let mut stack = vec![start];
        let mut visited = HashSet::new();
        while let Some(current) = stack.pop() {
            visited.insert(current);
            for neighbour in self.neighbours(current) {
                if visited.contains(&neighbour) {
                    continue;
                }
                if self.has_numeric_locant(neighbour) {
                    return Some(neighbour);
                }
                if stack.len() > self.bonds.len() {
                    return None;
                }
                stack.push(neighbour);
            }
        }
        None
    }

    /// Neighbours in the same fragment, each with the order of its bond.
    fn local_neighbours(&self, atom: AtomId, orders: &mut HashMap<AtomId, i32>) -> Vec<AtomId> {
        let frag = self.atom(atom).frag;
        let mut found = Vec::new();
        for &bond in &self.atom(atom).bonds {
            let other = self.bond(bond).other(atom);
            if self.atom(other).frag == frag {
                found.push(other);
                orders.insert(other, self.bond(bond).order);
            }
        }
        found
    }

    pub(crate) fn substitutable_hydrogens(&self, atom: AtomId) -> i32 {
        let a = self.atom(atom);
        if !a.implicit_hydrogen_allowed {
            return 0;
        }
        (self.valency(atom, true) - self.incoming_valency(atom) - a.out_valency).max(0)
    }

    /// `SortAtomsForElementSymbols`: lower bond order, then out valency, then
    /// more hydrogen.
    fn sort_for_element_symbols(&self, atoms: &mut [AtomId], orders: &HashMap<AtomId, i32>) {
        atoms.sort_by_key(|&a| {
            (
                orders.get(&a).copied().unwrap_or(0),
                -self.atom(a).out_valency,
                -self.substitutable_hydrogens(a),
            )
        });
    }

    fn atom_by_amino_acid_locant(
        &self,
        backbone: AtomId,
        element: &str,
        primes: &str,
    ) -> Option<AtomId> {
        let mut orders = HashMap::new();
        let mut visited = HashSet::new();
        let mut starting = Vec::new();
        for neighbour in self.local_neighbours(backbone, &mut orders) {
            visited.insert(neighbour);
            if !self.is_suffix_atom(neighbour) && self.has_numeric_locant(neighbour) {
                continue;
            }
            starting.push(neighbour);
        }
        self.sort_for_element_symbols(&mut starting, &orders);
        let mut counts: HashMap<u8, usize> = HashMap::new();
        let mut queue: VecDeque<AtomId> = starting.into();
        // IUPAC is broken for hydrazones: the locant of `=N-` is skipped.
        let mut hydrazone = false;
        let mut steps = 0;
        while let Some(atom) = queue.pop_front() {
            steps += 1;
            if steps > self.atoms.len() * 4 {
                return None;
            }
            visited.insert(atom);
            let matches = self.symbol(atom) == element;
            let count = counts.entry(self.element(atom)).or_insert(0);
            let primes_here = *count;
            *count += 1;
            if hydrazone {
                if matches && primes_here.checked_sub(1) == Some(primes.len()) {
                    return Some(atom);
                }
                hydrazone = false;
            }
            let mut neighbours = self.local_neighbours(atom, &mut orders);
            neighbours.retain(|n| !visited.contains(n));
            neighbours.retain(|&n| self.is_suffix_atom(n) || !self.has_numeric_locant(n));
            if self.element(atom) == NITROGEN
                && self.incoming_valency(atom) == 3
                && self.atom(atom).charge == 0
                && neighbours.len() == 1
                && self.element(neighbours[0]) == NITROGEN
            {
                hydrazone = true;
            } else if matches && primes.len() == primes_here {
                return Some(atom);
            }
            self.sort_for_element_symbols(&mut neighbours, &orders);
            for &n in neighbours.iter().rev() {
                queue.push_front(n);
            }
        }
        (primes.is_empty() && self.symbol(backbone) == element).then_some(backbone)
    }

    // ------------------------------------------------------------ labelling

    fn assign_element_locant(&mut self, atom: AtomId, counts: &mut HashMap<u8, usize>) {
        let count = counts.entry(self.element(atom)).or_insert(0);
        let locant = format!("{}{}", self.symbol(atom), "'".repeat(*count));
        *count += 1;
        self.add_locant(atom, locant);
    }

    fn label_and_explore(
        &mut self,
        counts: &mut HashMap<u8, usize>,
        ignore: &HashSet<AtomId>,
        visited: &mut HashSet<AtomId>,
        queue: &mut VecDeque<AtomId>,
        orders: &mut HashMap<AtomId, i32>,
    ) {
        let Some(atom) = queue.pop_front() else {
            return;
        };
        // A ring can put an atom in the queue twice; OPSIN labels it again.
        visited.insert(atom);
        if !ignore.contains(&atom) {
            self.assign_element_locant(atom, counts);
        }
        let mut next = self.local_neighbours(atom, orders);
        next.retain(|n| !visited.contains(n));
        self.sort_for_element_symbols(&mut next, orders);
        for &n in next.iter().rev() {
            queue.push_front(n);
        }
    }

    /// `assignElementLocants`: `N`, `N'`, `O` and so on.
    pub(crate) fn assign_element_locants(
        &mut self,
        frag: FragId,
        suffixes: &[FragId],
    ) -> Result<()> {
        let mut counts: HashMap<u8, usize> = HashMap::new();
        let mut ignore = HashSet::new();
        let mut all = suffixes.to_vec();
        all.push(frag);
        for &f in &all {
            for &atom in &self.frag(f).atoms {
                for locant in self.element_symbol_locants(atom) {
                    let primes = count_primes(&locant);
                    let symbol = &locant[..locant.len() - primes];
                    if let Some(element) = valency::atomic_number(symbol) {
                        let seen = counts.entry(element).or_insert(0);
                        *seen = (*seen).max(primes + 1);
                    }
                    ignore.insert(atom);
                }
            }
        }
        for &f in &all {
            for &atom in &self.frag(f).atoms {
                if counts.contains_key(&self.element(atom)) {
                    ignore.insert(atom);
                }
            }
        }
        let kind = self.frag_type(frag).to_string();
        if kind == "nonCarboxylicAcid" || kind == "chalcogenAcidStem" {
            if !suffixes.is_empty() {
                return Err(Error::new(
                    "No suffix fragments were expected on a non carboxylic acid",
                ));
            }
            self.label_non_carboxylic_acid(frag, &mut counts, &ignore)?;
        } else {
            if !suffixes.is_empty() {
                self.label_suffixes(suffixes, &mut counts, &ignore)?;
                if counts.get(&NITROGEN).is_some_and(|&c| c > 1) {
                    self.correct_hydrazone_locants(suffixes);
                }
            }
            self.label_main_group(frag, &mut counts, &ignore);
        }
        Ok(())
    }

    /// `=(N)=(NN)` is N//N' in practice rather than N/N'/N''.
    fn correct_hydrazone_locants(&mut self, suffixes: &[FragId]) {
        'fragments: for &f in suffixes {
            for atom in self.frag(f).atoms.clone() {
                if self.element(atom) != NITROGEN || self.incoming_valency(atom) != 3 {
                    continue;
                }
                let [locant] = self.atom(atom).locants() else {
                    continue;
                };
                if !super::chem::is_element_symbol_locant(locant) {
                    continue;
                }
                let locant = locant.clone();
                for neighbour in self.neighbours(atom) {
                    if self.element(neighbour) == NITROGEN && self.incoming_valency(neighbour) == 1
                    {
                        self.clear_locants(atom);
                        self.add_locant(neighbour, locant);
                        continue 'fragments;
                    }
                }
            }
        }
    }

    fn label_main_group(
        &mut self,
        frag: FragId,
        counts: &mut HashMap<u8, usize>,
        ignore: &HashSet<AtomId>,
    ) {
        let elements: HashSet<u8> = counts.keys().copied().collect();
        let mut atoms = self.frag(frag).atoms.clone();
        // `SortAtomsForMainGroupElementSymbols`; OPSIN orders elements as its
        // `ChemEl` enum does, by atomic number.
        atoms.sort_by_key(|&a| {
            (
                self.element(a),
                self.substitutable_hydrogens(a) == 0,
                !self.atom(a).locants().is_empty(),
            )
        });
        let mut carbon = None;
        let mut several_carbons = false;
        for atom in atoms {
            if ignore.contains(&atom) || elements.contains(&self.element(atom)) {
                continue;
            }
            if self.element(atom) != CARBON {
                self.assign_element_locant(atom, counts);
            } else if !several_carbons {
                if carbon.take().is_some() {
                    several_carbons = true;
                } else {
                    carbon = Some(atom);
                }
            }
        }
        if let Some(atom) = carbon {
            self.add_locant(atom, "C");
        }
    }

    fn label_suffixes(
        &mut self,
        suffixes: &[FragId],
        counts: &mut HashMap<u8, usize>,
        ignore: &HashSet<AtomId>,
    ) -> Result<()> {
        let mut orders = HashMap::new();
        let mut visited = HashSet::new();
        let mut starting = Vec::new();
        for &f in suffixes {
            let r = self.first_atom(f)?;
            let next = self.local_neighbours(r, &mut orders);
            visited.extend(next.iter().copied());
            starting.extend(next);
        }
        self.sort_for_element_symbols(&mut starting, &orders);
        self.label_all(starting, counts, ignore, &mut visited, &mut orders)
    }

    fn label_all(
        &mut self,
        starting: Vec<AtomId>,
        counts: &mut HashMap<u8, usize>,
        ignore: &HashSet<AtomId>,
        visited: &mut HashSet<AtomId>,
        orders: &mut HashMap<AtomId, i32>,
    ) -> Result<()> {
        let mut queue: VecDeque<AtomId> = starting.into();
        let mut steps = 0;
        while !queue.is_empty() {
            steps += 1;
            if steps > self.atoms.len() * 4 {
                return Err(Error::new("The suffix is too large to label"));
            }
            self.label_and_explore(counts, ignore, visited, &mut queue, orders);
        }
        Ok(())
    }

    fn label_non_carboxylic_acid(
        &mut self,
        frag: FragId,
        counts: &mut HashMap<u8, usize>,
        ignore: &HashSet<AtomId>,
    ) -> Result<()> {
        let mut orders = HashMap::new();
        let first = self.first_atom(frag)?;
        let mut starting = self.local_neighbours(first, &mut orders);
        self.sort_for_element_symbols(&mut starting, &orders);
        let mut visited = HashSet::from([first]);
        self.label_all(starting, counts, ignore, &mut visited, &mut orders)?;
        if !ignore.contains(&first) && self.valency(first, true) > self.incoming_valency(first) {
            self.assign_element_locant(first, counts);
        }
        Ok(())
    }

    /// `1`, `2`, `3a`, ... in atom order.
    pub(crate) fn relabel_as_fused_ring(&mut self, atoms: &[AtomId]) {
        for &atom in atoms {
            self.clear_locants(atom);
        }
        let mut number = 0;
        let mut letter = b'a';
        for &atom in atoms {
            if self.element(atom) != CARBON || self.atom(atom).bonds.len() < 3 {
                number += 1;
                letter = b'a';
                self.add_locant(atom, number.to_string());
            } else {
                self.add_locant(atom, format!("{number}{}", letter as char));
                letter = letter.saturating_add(1);
            }
        }
    }

    /// `Fragment.sortAtomListByLocant`: suffix atoms last, then by primes,
    /// number and letter. Atoms without such a locant keep their place.
    pub(crate) fn sort_atoms_by_locant(&mut self, frag: FragId) {
        let atoms = self.frag(frag).atoms.clone();
        self.frag_mut(frag).atoms = self.sorted_by_locant(atoms);
    }

    /// The order `SortByLocants` gives.
    pub(crate) fn sorted_by_locant(&self, atoms: Vec<AtomId>) -> Vec<AtomId> {
        let key = |mol: &Molecule, atom: AtomId| -> Option<(usize, u32, Option<char>)> {
            let locant = mol.atom(atom).locants().first()?;
            let digits = locant.len()
                - locant
                    .trim_start_matches(|c: char| c.is_ascii_digit())
                    .len();
            let number = locant[..digits].parse().ok()?;
            let rest = &locant[digits..];
            let letter = rest.chars().next().filter(char::is_ascii_lowercase);
            let primes = &rest[usize::from(letter.is_some())..];
            primes
                .bytes()
                .all(|b| b == b'\'')
                .then_some((primes.len(), number, letter))
        };
        let suffix = |mol: &Molecule, atom: AtomId| mol.atom(atom).kind == "suffix";
        // Insertion sort: the comparison is not a total order.
        let mut sorted: Vec<AtomId> = Vec::with_capacity(atoms.len());
        for atom in atoms {
            let mut at = sorted.len();
            while at > 0 {
                let before = sorted[at - 1];
                let greater = match (suffix(self, before), suffix(self, atom)) {
                    (true, false) => true,
                    (false, true) => false,
                    _ => match (key(self, before), key(self, atom)) {
                        (Some(a), Some(b)) => a > b,
                        _ => false,
                    },
                };
                if !greater {
                    break;
                }
                at -= 1;
            }
            sorted.insert(at, atom);
        }
        sorted
    }

    pub(crate) fn relabel_locants(&mut self, atoms: &[AtomId], suffix: &str) {
        for &atom in atoms {
            let locants = self.atom(atom).locants().to_vec();
            self.clear_locants(atom);
            for locant in locants {
                self.add_locant(atom, format!("{locant}{suffix}"));
            }
        }
    }

    pub(crate) fn relabel_numeric_locants(&mut self, atoms: &[AtomId], suffix: &str) {
        for &atom in atoms {
            for locant in self.atom(atom).locants().to_vec() {
                if is_numeric_locant(&locant) {
                    self.remove_locant(atom, &locant);
                    self.add_locant(atom, format!("{locant}{suffix}"));
                }
            }
        }
    }

    // ------------------------------------------------------------ unsaturation

    fn require_bond(&self, a: AtomId, b: AtomId) -> Result<BondId> {
        self.bond_between(a, b)
            .ok_or_else(|| Error::new("Couldn't find specified bond"))
    }

    fn set_unsaturated(&mut self, bond: BondId, order: i32) -> Result<BondId> {
        if self.bond(bond).order != 1 {
            return Err(Error::new(
                "Bond indicated to be unsaturated was already unsaturated",
            ));
        }
        self.bond_mut(bond).order = order;
        Ok(bond)
    }

    /// Unsaturate the bond from `from` to the next atom.
    pub(crate) fn unsaturate(&mut self, from: AtomId, order: i32, frag: FragId) -> Result<BondId> {
        let numbered = self.atom(from).locants().first().and_then(|locant| {
            let primes = count_primes(locant);
            let number: i32 = locant[..locant.len() - primes].parse().ok()?;
            Some((number, "'".repeat(primes)))
        });
        let to = match &numbered {
            Some((number, primes)) => {
                let bonded = |to: AtomId| self.bond_between(from, to).is_some();
                let next =
                    self.atom_by_locant(frag, &format!("{}{primes}", number.saturating_add(1)));
                match next {
                    Some(next) => Some(next).filter(|&a| bonded(a)),
                    // Something like cyclohexan-6-ene closes the ring.
                    None if self.atom(from).in_cycle => self
                        .atom_by_locant(frag, &format!("1{primes}"))
                        .filter(|&a| bonded(a)),
                    None => None,
                }
            }
            None => {
                let atoms = &self.frag(frag).atoms;
                let at = atoms.iter().position(|&a| a == from);
                let next = match at {
                    Some(at) => atoms.get(at + 1),
                    None => atoms.first(),
                };
                next.copied()
                    .filter(|&a| self.bond_between(from, a).is_some())
            }
        };
        let Some(to) = to else {
            return Err(Error::new("Could not find bond to unsaturate"));
        };
        let bond = self.require_bond(from, to)?;
        self.set_unsaturated(bond, order)
    }

    pub(crate) fn unsaturate_to(
        &mut self,
        from: AtomId,
        to: &str,
        order: i32,
        frag: FragId,
    ) -> Result<()> {
        let to = self.require_locant(frag, to)?;
        let bond = self.require_bond(from, to)?;
        self.set_unsaturated(bond, order)?;
        Ok(())
    }

    /// Turn an out atom of valency n into n of valency 1.
    pub(crate) fn split_out_atom(&mut self, frag: FragId, index: usize) {
        let out = self.frag(frag).out_atoms[index].clone();
        let holder = self.atom(out.atom).frag;
        // The new entries add their valency; the original gives it up below.
        for _ in 1..out.valency {
            self.add_out_atom(holder, out.atom, 1, out.explicit);
        }
        if out.explicit {
            self.atom_mut(out.atom).out_valency -= (out.valency - 1).max(0);
        }
        self.frag_mut(frag).out_atoms[index].valency = 1;
    }

    // ------------------------------------------------------------ spare valency

    pub(crate) fn simple_nitrogen_tautomer(&self, nitrogen: AtomId) -> Option<AtomId> {
        if self.element(nitrogen) != NITROGEN || !self.atom(nitrogen).in_cycle {
            return None;
        }
        for neighbour in self.neighbours(nitrogen) {
            let n = self.atom(neighbour);
            if n.spare_valency && n.element == CARBON && n.in_cycle {
                for second in self.neighbours(neighbour) {
                    let s = self.atom(second);
                    if second != nitrogen
                        && s.spare_valency
                        && s.element == NITROGEN
                        && s.in_cycle
                        && s.charge == 0
                    {
                        return Some(second);
                    }
                }
            }
        }
        None
    }

    /// Valency of the atom counting only non-suffix atoms of its fragment.
    fn intra_valency(&self, atom: AtomId) -> i32 {
        let frag = self.atom(atom).frag;
        self.atom(atom)
            .bonds
            .iter()
            .map(|&b| self.bond(b))
            .filter(|b| {
                let other = b.other(atom);
                self.atom(other).frag == frag && !self.is_suffix_atom(other)
            })
            .map(|b| b.order)
            .sum()
    }

    pub(crate) fn ensure_spare_valency_consistent(
        &mut self,
        atom: AtomId,
        external_bonds: bool,
    ) -> Result<()> {
        let a = self.atom(atom);
        if !a.spare_valency {
            return Ok(());
        }
        let max = match a.lambda {
            Some(lambda) => lambda + a.protons,
            None => {
                let Some(hw) = valency::hw_valency(a.element) else {
                    return Err(Error::new(format!(
                        "{} is not expected to be aromatic!",
                        self.symbol(atom)
                    )));
                };
                hw + a.protons
            }
        };
        let used = if external_bonds {
            self.incoming_valency(atom) + a.out_valency
        } else {
            self.intra_valency(atom)
        };
        if max - used < 1 {
            self.atom_mut(atom).spare_valency = false;
        }
        Ok(())
    }

    /// Neighbours within the fragment `frag`.
    pub(crate) fn intra_neighbours(&self, frag: FragId, atom: AtomId) -> Vec<AtomId> {
        let mut found = self.neighbours(atom);
        found.retain(|&n| self.atom(n).frag == frag);
        found
    }

    fn has_spare_neighbour(&self, frag: FragId, atom: AtomId) -> bool {
        self.intra_neighbours(frag, atom)
            .iter()
            .any(|&n| self.atom(n).spare_valency)
    }

    fn make_double(&mut self, a: AtomId, b: AtomId) -> Result<()> {
        self.atom_mut(a).spare_valency = false;
        self.atom_mut(b).spare_valency = false;
        let bond = self.require_bond(a, b)?;
        self.bond_mut(bond).order += 1;
        Ok(())
    }

    /// Place the double bonds of an aromatic fragment.
    pub(crate) fn convert_spare_valencies(&mut self, frag: FragId) -> Result<()> {
        let atoms = self.frag(frag).atoms.clone();
        for &a in &atoms {
            self.ensure_spare_valency_consistent(a, true)?;
        }
        for &a in &atoms {
            if self.atom(a).spare_valency && !self.has_spare_neighbour(frag, a) {
                self.atom_mut(a).spare_valency = false;
            }
        }
        let original = self.frag(frag).indicated_hydrogen.clone();
        let indicated: Vec<AtomId> = original
            .iter()
            .copied()
            .filter(|&a| self.atom(a).spare_valency && self.atom(a).charge == 0)
            .collect();
        let reduce = self.settle_indicated_hydrogens(&indicated, &original);
        let mut count = atoms
            .iter()
            .filter(|&&a| self.atom(a).spare_valency)
            .count() as i64;
        if count % 2 == 1 {
            let atom = match reduce {
                Some(atom) => atom,
                None => self.atom_to_remove_spare_valency(frag, &atoms)?,
            };
            self.atom_mut(atom).spare_valency = false;
            count -= 1;
        }
        self.assign_double_bonds(frag, &atoms, count)
    }
    /// With several indicated hydrogens their atoms take no double bond; a
    /// single one is the candidate to lose it should the count be odd.
    fn settle_indicated_hydrogens(
        &mut self,
        indicated: &[AtomId],
        original: &[AtomId],
    ) -> Option<AtomId> {
        let mut reduce = None;
        if indicated.len() > 1 {
            for &atom in indicated {
                // Guanine like purine derivatives may be a nitrogen tautomer.
                let tautomer = self.element(atom) == NITROGEN
                    && self.atom(atom).in_cycle
                    && self.neighbours(atom).into_iter().any(|n| {
                        self.element(n) == CARBON
                            && self.atom(n).in_cycle
                            && self.neighbours(n).into_iter().any(|second| {
                                second != atom
                                    && self.element(second) == NITROGEN
                                    && self.atom(second).in_cycle
                                    && !original.contains(&second)
                            })
                    });
                if !tautomer || self.simple_nitrogen_tautomer(atom).is_some() {
                    self.atom_mut(atom).spare_valency = false;
                }
            }
        } else {
            reduce = indicated.first().copied();
        }
        reduce
    }
    fn assign_double_bonds(
        &mut self,
        frag: FragId,
        atoms: &[AtomId],
        mut count: i64,
    ) -> Result<()> {
        while count > 0 {
            // First the atoms with only one possible double bond.
            let mut terminal = false;
            for &a in atoms {
                if !self.atom(a).spare_valency {
                    continue;
                }
                let spare: Vec<AtomId> = self
                    .intra_neighbours(frag, a)
                    .into_iter()
                    .filter(|&n| self.atom(n).spare_valency)
                    .collect();
                if let [only] = spare.as_slice() {
                    self.make_double(a, *only)?;
                    terminal = true;
                    count -= 2;
                }
            }
            if terminal {
                continue;
            }
            // Then an atom that is not a bridge head, then any atom.
            let pick = |mol: &Molecule, max_neighbours: usize| {
                atoms.iter().copied().find_map(|a| {
                    let neighbours = mol.intra_neighbours(frag, a);
                    if !mol.atom(a).spare_valency || neighbours.len() > max_neighbours {
                        return None;
                    }
                    neighbours
                        .into_iter()
                        .find(|&n| mol.atom(n).spare_valency)
                        .map(|n| (a, n))
                })
            };
            let Some((a, b)) = pick(self, 2).or_else(|| pick(self, usize::MAX)) else {
                return Err(Error::new(
                    "Failed to assign all double bonds! (Check that indicated hydrogens have been appropriately specified)",
                ));
            };
            self.make_double(a, b)?;
            count -= 2;
        }
        Ok(())
    }

    fn atom_to_remove_spare_valency(&self, frag: FragId, atoms: &[AtomId]) -> Result<AtomId> {
        let spare = |a: AtomId| self.atom(a).spare_valency;
        // An atom next to only one atom with spare valency.
        for &a in atoms {
            let neighbours = self.intra_neighbours(frag, a);
            if spare(a) && neighbours.iter().filter(|&&n| spare(n)).count() == 1 {
                return Ok(a);
            }
        }
        // An atom between two bridge heads, c.f. phenoxastibinine.
        for &a in atoms {
            let neighbours = self.intra_neighbours(frag, a);
            if spare(a)
                && neighbours.len() == 2
                && neighbours
                    .iter()
                    .all(|&n| self.intra_neighbours(frag, n).len() >= 3)
            {
                return Ok(a);
            }
        }
        let mut first = None;
        let mut first_hetero = None;
        for &a in atoms {
            if !spare(a) {
                continue;
            }
            if self.element(a) != CARBON {
                if self.atom(a).charge == 0 {
                    return Ok(a);
                }
                first_hetero = first_hetero.or(Some(a));
            }
            first = first.or(Some(a));
        }
        first_hetero
            .or(first)
            .ok_or_else(|| Error::new("No atom had spare valency"))
    }

    // ------------------------------------------------------------ predicates

    pub(crate) fn is_functional_atom(&self, atom: AtomId) -> bool {
        let a = self.atom(atom);
        is_chalcogen(a.element) && self.frag(a.frag).functional_atoms.contains(&atom)
    }

    pub(crate) fn is_functional_atom_or_aldehyde(&self, atom: AtomId) -> bool {
        self.atom(atom).is_aldehyde || self.is_functional_atom(atom)
    }

    pub(crate) fn is_characteristic_atom(&self, atom: AtomId) -> bool {
        let a = self.atom(atom);
        self.is_suffix_atom(atom)
            || (is_chalcogen(a.element)
                && self.frag_subtype(a.frag) != "heteroStem"
                && self.incoming_valency(atom) == 1
                && a.out_valency == 0
                && a.charge == 0)
            || self.is_functional_atom_or_aldehyde(atom)
    }

    /// An aryl atom with three connections and no hydrogen.
    pub(crate) fn is_aryl_d3(&self, atom: AtomId) -> bool {
        let a = self.atom(atom);
        if a.bonds.len() != 3 || !(0..=1).contains(&a.charge) {
            return false;
        }
        if self
            .neighbours(atom)
            .iter()
            .any(|&n| self.element(n) == HYDROGEN)
        {
            return false;
        }
        let v = self.incoming_valency(atom);
        match a.element {
            CARBON | SILICON => v == 4 && a.charge == 0,
            NITROGEN | PHOSPHORUS => v == if a.charge == 1 { 4 } else { 3 },
            _ => false,
        }
    }

    pub(crate) fn all_ring_atoms_identical(&self, ring: FragId) -> Result<bool> {
        let first = self.first_atom(ring)?;
        let key = |a: AtomId| {
            (
                self.element(a),
                self.incoming_valency(a),
                self.atom(a).spare_valency,
            )
        };
        Ok(self.frag(ring).atoms.iter().all(|&a| key(a) == key(first)))
    }

    // ------------------------------------------------------------ editing

    /// Remove an atom with one neighbour, leaving a deoxy hydrogen in parities.
    pub(crate) fn remove_terminal_atom(&mut self, atom: AtomId) -> Result<()> {
        let neighbour = *self
            .neighbours(atom)
            .first()
            .ok_or_else(|| Error::new("Atom without neighbours"))?;
        if let Some(AtomParity { refs, .. }) = self.atom_mut(neighbour).parity.as_mut()
            && let Some(slot) = refs.iter_mut().find(|r| **r == Some(atom))
        {
            *slot = Some(AtomId::DEOXY_HYDROGEN);
        }
        self.remove_atom_and_bonds(atom);
        Ok(())
    }

    pub(crate) fn remove_terminal_oxygen(&mut self, atom: AtomId, order: i32) -> Result<()> {
        for neighbour in self.neighbours(atom) {
            if self.element(neighbour) != OXYGEN || self.atom(neighbour).bonds.len() != 1 {
                continue;
            }
            let bond = self.require_bond(atom, neighbour)?;
            let bond_order = self.bond(bond).order;
            let charge = self.atom(neighbour).charge;
            if bond_order == order && charge == 0 {
                self.remove_terminal_atom(neighbour)?;
                // Corrects the valency of phosphin/arsin/stibin.
                let a = self.atom_mut(atom);
                a.lambda = a.lambda.map(|l| l - order);
                a.minimum_valency = a.minimum_valency.map(|m| m - order);
                return Ok(());
            }
            if charge == -1
                && bond_order == 1
                && order == 2
                && self.atom(atom).charge == 1
                && self.element(atom) == NITROGEN
            {
                self.remove_terminal_atom(neighbour)?;
                let a = self.atom_mut(atom);
                a.charge = 0;
                a.protons = 0;
                return Ok(());
            }
        }
        Err(Error::new(match order {
            2 => "Double bonded oxygen not found at suffix attachment position",
            1 => "Hydroxy oxygen not found at suffix attachment position",
            _ => "Suitable oxygen not found at suffix attachment position",
        }))
    }

    pub(crate) fn hydroxy_like_atoms(&self, atoms: &[AtomId], element: u8) -> Vec<AtomId> {
        atoms
            .iter()
            .copied()
            .filter(|&a| {
                self.element(a) == element
                    && self.incoming_valency(a) == 1
                    && self.atom(a).out_valency == 0
                    && self.atom(a).charge == 0
            })
            .collect()
    }

    /// Whether the bond is in no ring of six atoms or fewer.
    pub(crate) fn not_in_small_ring(&self, bond: BondId) -> bool {
        let b = self.bond(bond);
        let (from, to) = (b.from, b.to);
        if !self.atom(from).in_cycle || !self.atom(to).in_cycle {
            return true;
        }
        let mut frontier = self.neighbours(from);
        frontier.retain(|&n| n != to);
        let mut visited = HashSet::from([from]);
        for _ in 0..5 {
            let mut next = Vec::new();
            for current in frontier {
                if current == to {
                    return false;
                }
                visited.insert(current);
                for n in self.neighbours(current) {
                    if !visited.contains(&n) && self.atom(n).in_cycle && !next.contains(&n) {
                        next.push(n);
                    }
                }
            }
            frontier = next;
        }
        true
    }

    /// Hydroxy groups on carbon that are not part of an acid.
    pub(crate) fn hydroxy_groups(&self, frag: FragId) -> Result<Vec<AtomId>> {
        let mut found = Vec::new();
        for &atom in &self.frag(frag).atoms {
            let a = self.atom(atom);
            if a.element != OXYGEN
                || self.incoming_valency(atom) != 1
                || a.out_valency != 0
                || a.charge != 0
            {
                continue;
            }
            let adjacent = self.neighbours(atom)[0];
            if self.element(adjacent) != CARBON {
                continue;
            }
            let mut others = self.neighbours(adjacent);
            others.retain(|&n| n != atom);
            let carbonyl = others.iter().take(2).any(|&n| {
                self.element(n) == OXYGEN
                    && self
                        .bond_between(adjacent, n)
                        .is_some_and(|b| self.bond(b).order == 2)
            });
            if !carbonyl {
                found.push(atom);
            }
        }
        Ok(found)
    }

    fn elementary_substitutions(&self, atom: AtomId) -> i32 {
        let oxidation = self.atom(atom).oxidation_number.unwrap_or_else(|| {
            let token = self.frag(self.atom(atom).frag).token;
            self.tree
                .attr(token, "commonOxidationStatesAndMax")
                .and_then(|states| states.split(':').next())
                .and_then(|common| common.rsplit(',').next())
                .and_then(|last| last.parse().ok())
                .unwrap_or(0)
        });
        (oxidation - self.incoming_valency(atom)).max(0)
    }

    /// Atoms that can take `required` bonds of `order`, one entry for each
    /// bond, trying ever looser rules. The search starts at `preferred`.
    pub(crate) fn atoms_for_substitution(
        &self,
        atoms: &[AtomId],
        preferred: Option<AtomId>,
        required: usize,
        order: i32,
        out_valency: bool,
        preserve_valency: bool,
    ) -> Option<Vec<AtomId>> {
        let start = match preferred {
            Some(p) => atoms.iter().position(|&a| a == p)?,
            None => 0,
        };
        let order = order.max(1);
        let cycle = || atoms[start..].iter().chain(&atoms[..start]).copied();
        let mut found = Vec::new();
        let add = |found: &mut Vec<AtomId>, atom: AtomId, times: i32| {
            for _ in 0..times.max(0) {
                found.push(atom);
            }
        };
        let used = |atom: AtomId, spare: bool| {
            let a = self.atom(atom);
            self.incoming_valency(atom)
                + i32::from(spare && a.spare_valency)
                + if out_valency { a.out_valency } else { 0 }
        };
        let elementary =
            atoms.len() == 1 && self.frag_type(self.atom(atoms[0]).frag) == "elementaryAtom";
        if elementary {
            add(
                &mut found,
                atoms[0],
                self.elementary_substitutions(atoms[0]),
            );
        } else {
            // Characteristic atoms ignored, aromaticity and valency kept.
            for atom in cycle() {
                if !self.is_characteristic_atom(atom) || (required == 1 && Some(atom) == preferred)
                {
                    let free = self.valency(atom, out_valency) - used(atom, true);
                    add(&mut found, atom, free / order);
                }
            }
        }
        if found.len() >= required {
            return Some(found);
        }
        // Only functional suffixes ignored.
        found.clear();
        for atom in cycle() {
            if !self.is_functional_atom_or_aldehyde(atom)
                || (required == 1 && Some(atom) == preferred)
            {
                let free = self.valency(atom, out_valency) - used(atom, true);
                add(&mut found, atom, free / order);
            }
        }
        if found.len() >= required {
            return Some(found);
        }
        if preserve_valency {
            return None;
        }
        // Any sensible valency, first keeping aromaticity, then not.
        for keep_aromaticity in [true, false] {
            found.clear();
            for atom in cycle() {
                match self.maximum_valency(atom) {
                    Some(max) => {
                        add(
                            &mut found,
                            atom,
                            (max - used(atom, keep_aromaticity)) / order,
                        );
                    }
                    None => add(&mut found, atom, required.min(1000) as i32),
                }
            }
            if found.len() >= required {
                return Some(found);
            }
        }
        None
    }

    pub(crate) fn substitutable_atoms(&self, frag: FragId, order: i32) -> Vec<AtomId> {
        let f = self.frag(frag);
        self.atoms_for_substitution(&f.atoms, f.default_in_atom, 1, order, true, false)
            .unwrap_or_default()
    }

    pub(crate) fn last_non_suffix_carbon(&self, frag: FragId) -> Option<AtomId> {
        self.frag(frag).atoms.iter().rev().copied().find(|&a| {
            !self.is_suffix_atom(a)
                && self.element(a) == CARBON
                && self
                    .maximum_valency(a)
                    .is_none_or(|max| self.incoming_valency(a) < max)
        })
    }
}

/// Whether a bond between the two elements is likely covalent.
pub(crate) fn is_covalent(a: u8, b: u8) -> bool {
    let (Some(a), Some(b)) = (
        pauling(valency::SYMBOLS[usize::from(a)]),
        pauling(valency::SYMBOLS[usize::from(b)]),
    ) else {
        return false;
    };
    let half = (a + b) / 2.0;
    // Below 1.6 it is probably metallic.
    half >= 1.6 && (a - b).abs() < 1.76 * half - 3.03
}

/// `SortByLocants`: suffix atoms last, then primes, number and letter. Atoms
/// whose first locant is of another form compare equal.
pub(crate) fn compare_by_locant(mol: &Molecule, a: AtomId, b: AtomId) -> Ordering {
    match (mol.is_suffix_atom(a), mol.is_suffix_atom(b)) {
        (true, false) => return Ordering::Greater,
        (false, true) => return Ordering::Less,
        _ => {}
    }
    let split = |atom: AtomId| -> Option<(usize, u64, Option<char>)> {
        let locant = mol.atom(atom).locants().first()?;
        let base = locant.trim_end_matches('\'');
        let primes = locant.len() - base.len();
        let digits = base.bytes().take_while(u8::is_ascii_digit).count();
        let letter = match &base.as_bytes()[digits..] {
            [] => None,
            [c] if c.is_ascii_lowercase() => Some(*c as char),
            _ => return None,
        };
        Some((primes, base[..digits].parse().ok()?, letter))
    };
    match (split(a), split(b)) {
        (Some(a), Some(b)) => a.cmp(&b),
        _ => Ordering::Equal,
    }
}
