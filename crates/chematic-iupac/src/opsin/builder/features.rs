//! Unsaturation, hydrogenation, heteroatom replacement, subtractive prefixes
//! and isotopes on one group.

use std::collections::BTreeMap;

use super::super::Error;
use super::super::build_state::BuildState;
use super::super::chem::{AtomId, BondId, FragId};
use super::super::isotope::parse_isotope;
use super::super::tree::NodeId;
use super::super::valency;
use super::{Result, missing};

const HYDROGEN: u8 = 1;
const CARBON: u8 = 6;
const OXYGEN: u8 = 8;
const SULFUR: u8 = 16;
const SELENIUM: u8 = 34;
const TELLURIUM: u8 = 52;

fn element_of(text: Option<&str>) -> Result<u8> {
    text.and_then(valency::atomic_number)
        .ok_or_else(|| Error::new("Unknown element in a prefix"))
}

/// `1(10)` as the locant `1` and its partner `10`.
fn split_compound_locant(locant: &str) -> Option<(String, String)> {
    let open = locant.find(['[', '(', '{'])?;
    let close = open + locant[open..].find([']', ')', '}'])?;
    let inner = &locant[open + 1..close];
    super::super::fragment_tools::is_numeric_locant(inner).then(|| {
        (
            format!("{}{}", &locant[..open], &locant[close + 1..]),
            inner.to_string(),
        )
    })
}

impl BuildState {
    fn only_group(&self, element: NodeId) -> Result<NodeId> {
        match self.mol.tree.children_named(element, "group")[..] {
            [group] => Ok(group),
            _ => Err(Error::new(
                "Each sub or root should only have one group element",
            )),
        }
    }

    fn require(&self, frag: FragId, locant: &str) -> Result<AtomId> {
        self.mol.require_locant(frag, locant)
    }

    pub(crate) fn resolve_locanted_features(&mut self, element: NodeId) -> Result<()> {
        let group = self.only_group(element)?;
        let frag = self.mol.group_frag(group)?;
        let tree = &self.mol.tree;
        let mut unsaturators = Vec::new();
        let mut heteroatoms = Vec::new();
        let mut hydrogens = Vec::new();
        let mut subtractive = Vec::new();
        let mut isotopes = Vec::new();
        for &child in tree.children(element) {
            match tree.name(child) {
                "unsaturator" => unsaturators.push(child),
                "heteroatom" => heteroatoms.push(child),
                "subtractivePrefix" => subtractive.push(child),
                "hydro" | "indicatedHydrogen" | "addedHydrogen" => hydrogens.push(child),
                "isotopeSpecification" => isotopes.push(child),
                _ => {}
            }
        }
        if !subtractive.is_empty() {
            self.subtractive_prefixes(group, frag, &subtractive)?;
        }
        for &hydrogen in hydrogens.iter().rev() {
            let Some(locant) = self.mol.tree.attr(hydrogen, "locant").map(str::to_string) else {
                continue;
            };
            let atom = self.require(frag, &locant)?;
            if self.mol.atom(atom).spare_valency {
                self.mol.atom_mut(atom).spare_valency = false;
            } else if !self.acd_spiro_hydrogen_bug(group, &locant) {
                return Err(Error::new(format!(
                    "hydrogen addition at locant: {locant} was requested, but this atom is not unsaturated"
                )));
            }
            self.mol.tree.detach(hydrogen);
        }
        self.locanted_unsaturators(frag, &unsaturators)?;
        self.locanted_heteroatoms(frag, &heteroatoms)?;
        if !isotopes.is_empty() {
            self.apply_isotopes(frag, &isotopes, true)?;
        }
        Ok(())
    }

    fn locanted_heteroatoms(&mut self, frag: FragId, heteroatoms: &[NodeId]) -> Result<()> {
        for &heteroatom in heteroatoms.iter().rev() {
            let Some(locant) = self.mol.tree.attr(heteroatom, "locant").map(str::to_string) else {
                continue;
            };
            let smiles = self
                .mol
                .tree
                .attr(heteroatom, "value")
                .ok_or_else(missing)?
                .to_string();
            let new = self.mol.heteroatom(&smiles)?;
            let old = self.require(frag, &locant)?;
            let (a, b) = (self.mol.atom(new), self.mol.atom(old));
            if a.element == b.element && a.charge == b.charge {
                return Err(Error::new(format!(
                    "The replacement term {} was used on an atom that already is that element",
                    self.mol.tree.value(heteroatom)
                )));
            }
            self.mol.replace_atom(old, new, true)?;
            if let Some(lambda) = self.mol.tree.attr(heteroatom, "lambda") {
                let lambda = lambda.parse().map_err(|_| Error::new("Invalid lambda"))?;
                self.mol.atom_mut(old).lambda = Some(lambda);
            }
            self.mol.tree.detach(heteroatom);
        }
        Ok(())
    }

    fn locanted_unsaturators(&mut self, frag: FragId, unsaturators: &[NodeId]) -> Result<()> {
        for &unsaturator in unsaturators.iter().rev() {
            let order: i32 = self
                .mol
                .tree
                .attr(unsaturator, "value")
                .and_then(|v| v.parse().ok())
                .ok_or_else(missing)?;
            if order <= 1 {
                self.mol.tree.detach(unsaturator);
                continue;
            }
            let Some(locant) = self
                .mol
                .tree
                .attr(unsaturator, "locant")
                .map(str::to_string)
            else {
                continue;
            };
            if let Some((locant, partner)) = split_compound_locant(&locant) {
                let from = self.require(frag, &locant)?;
                self.mol.unsaturate_to(from, &partner, order, frag)?;
            } else {
                let from = self.require(frag, &locant)?;
                self.mol.unsaturate(from, order, frag)?;
            }
            self.mol.tree.detach(unsaturator);
        }
        Ok(())
    }

    /// ACD/Name writes indicated hydrogen on a suffix position of spiro
    /// systems.
    fn acd_spiro_hydrogen_bug(&self, group: NodeId, locant: &str) -> bool {
        let tree = &self.mol.tree;
        tree.value(group).starts_with("spiro")
            && tree.parent(group).is_some_and(|p| {
                tree.children_named(p, "suffix")
                    .iter()
                    .any(|&s| tree.attr(s, "locant") == Some(locant))
            })
    }

    fn subtractive_prefixes(
        &mut self,
        group: NodeId,
        frag: FragId,
        prefixes: &[NodeId],
    ) -> Result<()> {
        let mut dehydro = Vec::new();
        let mut deoxy: BTreeMap<u8, usize> = BTreeMap::new();
        let mut removals: BTreeMap<u8, usize> = BTreeMap::new();
        for &prefix in prefixes.iter().rev() {
            let tree = &self.mol.tree;
            let kind = tree.attr(prefix, "type").unwrap_or_default().to_string();
            let locant = tree.attr(prefix, "locant").map(str::to_string);
            let value = tree.attr(prefix, "value").map(str::to_string);
            match kind.as_str() {
                "deoxy" => {
                    let element = element_of(value.as_deref())?;
                    match &locant {
                        Some(l) => self.remove_hydroxy_at(frag, element, l)?,
                        None => *deoxy.entry(element).or_default() += 1,
                    }
                }
                "anhydro" => self.anhydro_prefix(frag, element_of(value.as_deref())?, locant)?,
                "dehydro" => {
                    let locant = locant.ok_or_else(|| {
                        Error::new("locants are assumed to be required for dehydro")
                    })?;
                    dehydro.push(self.require(frag, &locant)?);
                }
                "heteratomRemoval" => {
                    let element = element_of(value.as_deref())?;
                    match &locant {
                        Some(l) => {
                            let atom = self.require(frag, l)?;
                            if self.mol.atom(atom).element != element {
                                return Err(Error::new(format!(
                                    "Removal of a heteroatom requested, but the atom at locant {l} is not that element"
                                )));
                            }
                            self.make_carbon(atom);
                        }
                        None => *removals.entry(element).or_default() += 1,
                    }
                }
                _ => return Err(Error::new("Unexpected subtractive prefix type")),
            }
            self.mol.tree.detach(prefix);
        }
        for (element, count) in deoxy {
            self.remove_unlocanted_hydroxies(frag, element, count)?;
        }
        for (element, count) in removals {
            let atoms: Vec<AtomId> = self
                .mol
                .frag(frag)
                .atoms
                .iter()
                .copied()
                .filter(|&a| self.mol.atom(a).element == element)
                .collect();
            if atoms.len() < count {
                return Err(Error::new("Unable to find sufficient atoms to replace"));
            }
            if self.mol.is_substitution_ambiguous(&atoms, count) {
                self.ambiguous("Group to remove with subtractive prefix");
            }
            for &atom in &atoms[..count] {
                self.make_carbon(atom);
            }
        }
        if !dehydro.is_empty() {
            self.dehydro(group, dehydro)?;
        }
        Ok(())
    }

    fn make_carbon(&mut self, atom: AtomId) {
        self.mol.atom_mut(atom).element = CARBON;
        self.mol.remove_element_symbol_locants(atom);
    }

    fn dehydro(&mut self, group: NodeId, atoms: Vec<AtomId>) -> Result<()> {
        let mut unique = atoms.clone();
        unique.sort_unstable_by_key(|a| a.0);
        unique.dedup();
        // On carbohydrates, unless it forms triple bonds, it gives ketoses.
        if self.mol.tree.attr(group, "type") == Some("carbohydrate") && unique.len() == atoms.len()
        {
            for &atom in &atoms {
                let neighbours = self.mol.neighbours(atom);
                let &hydroxy = self
                    .mol
                    .hydroxy_like_atoms(&neighbours, OXYGEN)
                    .first()
                    .ok_or_else(|| {
                        Error::new("atom did not have a hydroxy group to convert to a ketose")
                    })?;
                let bond = self.mol.atom(hydroxy).bonds[0];
                self.mol.bond_mut(bond).order = 2;
            }
            return Ok(());
        }
        let mut double = Vec::new();
        let mut triple = Vec::new();
        for &atom in &atoms {
            if self.mol.atom(atom).spare_valency {
                triple.push(atom);
            } else {
                self.mol.atom_mut(atom).spare_valency = true;
                double.push(atom);
            }
        }
        for atom in double {
            if !self
                .mol
                .neighbours(atom)
                .iter()
                .any(|&n| self.mol.atom(n).spare_valency)
            {
                return Err(Error::new(
                    "Unexpected use of dehydro; two adjacent atoms were not unsaturated",
                ));
            }
        }
        self.dehydro_triple_bonds(triple)
    }

    fn dehydro_triple_bonds(&mut self, mut atoms: Vec<AtomId>) -> Result<()> {
        let mut unique = atoms.clone();
        unique.sort_unstable_by_key(|a| a.0);
        unique.dedup();
        if unique.len() != atoms.len() {
            return Err(Error::new(
                "locants specified for dehydro specify the same atom too many times",
            ));
        }
        while let Some(atom) = atoms.pop() {
            let neighbour = self
                .mol
                .neighbours(atom)
                .into_iter()
                .find(|n| atoms.contains(n))
                .ok_or_else(|| {
                    Error::new("dehydro atom should form a triple bond but has no partner")
                })?;
            atoms.retain(|&a| a != neighbour);
            let bond = self.mol.bond_between(atom, neighbour).ok_or_else(missing)?;
            self.mol.bond_mut(bond).order = 3;
            self.mol.atom_mut(atom).spare_valency = false;
            self.mol.atom_mut(neighbour).spare_valency = false;
        }
        Ok(())
    }

    /// Remove a terminal atom, moving a functional mark to its neighbour.
    fn remove_hydroxy(&mut self, frag: FragId, atom: AtomId) -> Result<()> {
        // Aminoglycosides may deoxy the anomeric OH.
        if self.mol.is_functional_atom(atom) {
            let &other = self.mol.neighbours(atom).first().ok_or_else(missing)?;
            let list = &mut self.mol.frag_mut(frag).functional_atoms;
            list.retain(|&a| a != atom);
            list.push(other);
        }
        self.mol.remove_terminal_atom(atom)
    }

    fn remove_hydroxy_at(&mut self, frag: FragId, element: u8, locant: &str) -> Result<()> {
        let atom = self.require(frag, locant)?;
        let neighbours = self.mol.neighbours(atom);
        let &target = self
            .mol
            .hydroxy_like_atoms(&neighbours, element)
            .first()
            .ok_or_else(|| {
                Error::new(format!(
                    "Unable to find terminal atom at locant {locant} for subtractive nomenclature"
                ))
            })?;
        self.remove_hydroxy(frag, target)
    }

    fn remove_unlocanted_hydroxies(
        &mut self,
        frag: FragId,
        element: u8,
        count: usize,
    ) -> Result<()> {
        let atoms = self
            .mol
            .hydroxy_like_atoms(&self.mol.frag(frag).atoms, element);
        if atoms.is_empty() || atoms.len() < count {
            return Err(Error::new(
                "Unable to find terminal atom for subtractive nomenclature",
            ));
        }
        if self.mol.is_substitution_ambiguous(&atoms, count) {
            self.ambiguous("Group to remove with subtractive prefix");
        }
        for &atom in &atoms[..count] {
            self.remove_hydroxy(frag, atom)?;
        }
        Ok(())
    }

    fn anhydro_prefix(&mut self, frag: FragId, element: u8, locant: Option<String>) -> Result<()> {
        let locant = locant.unwrap_or_default();
        let [a, b] = locant.split(',').collect::<Vec<_>>()[..] else {
            return Err(Error::new(
                "Two locants are required before an anhydro prefix",
            ));
        };
        let (first, second) = (self.require(frag, a)?, self.require(frag, b)?);
        let terminal = |state: &Self, atom: AtomId| {
            let neighbours = state.mol.neighbours(atom);
            state
                .mol
                .hydroxy_like_atoms(&neighbours, element)
                .first()
                .copied()
                .ok_or_else(|| {
                    Error::new("Unable to find terminal atom for subtractive nomenclature")
                })
        };
        let removed = terminal(self, first)?;
        self.mol.remove_terminal_atom(removed)?;
        let kept = terminal(self, second)?;
        self.mol.create_bond(first, kept, 1)?;
        Ok(())
    }

    pub(crate) fn resolve_unlocanted_features(&mut self, element: NodeId) -> Result<()> {
        let group = self.only_group(element)?;
        let frag = self.mol.group_frag(group)?;
        let mut orders = Vec::new();
        let mut heteroatoms = Vec::new();
        let mut hydrogens = Vec::new();
        let mut isotopes = Vec::new();
        for child in self.mol.tree.children(element).to_vec() {
            match self.mol.tree.name(child) {
                "unsaturator" => {
                    let order: i32 = self
                        .mol
                        .tree
                        .attr(child, "value")
                        .and_then(|v| v.parse().ok())
                        .ok_or_else(missing)?;
                    if order > 1 {
                        orders.push(order);
                    }
                    self.mol.tree.detach(child);
                }
                "heteroatom" => {
                    heteroatoms.push(child);
                    self.mol.tree.detach(child);
                }
                "hydro" | "indicatedHydrogen" | "addedHydrogen" => {
                    hydrogens.push(child);
                    self.mol.tree.detach(child);
                }
                "isotopeSpecification" => isotopes.push(child),
                _ => {}
            }
        }
        if !hydrogens.is_empty() {
            self.unlocanted_hydro(frag, &hydrogens)?;
        }
        for order in [3, 2] {
            let count = orders.iter().filter(|&&o| o == order).count();
            if count > 0 {
                self.unlocanted_unsaturation(frag, order, count)?;
            }
        }
        if orders.iter().any(|&o| o != 2 && o != 3) {
            return Err(Error::new("Unexpected unsaturation bond order"));
        }
        if !heteroatoms.is_empty() {
            self.unlocanted_heteroatoms(frag, &heteroatoms)?;
        }
        if !isotopes.is_empty() {
            self.apply_isotopes(frag, &isotopes, false)?;
        }
        // Radicals not yet on a definite atom go on one now.
        for i in 0..self.mol.frag(frag).out_atoms.len() {
            let out = self.mol.frag(frag).out_atoms[i].clone();
            if !out.explicit {
                let atom = self.atom_for_unlocanted_radical(frag, out.atom, out.valency)?;
                self.mol.atom_mut(atom).out_valency += out.valency;
                let out = &mut self.mol.frag_mut(frag).out_atoms[i];
                out.atom = atom;
                out.explicit = true;
            }
        }
        Ok(())
    }

    pub(super) fn atom_for_unlocanted_radical(
        &mut self,
        frag: FragId,
        preferred: AtomId,
        valency: i32,
    ) -> Result<AtomId> {
        let atoms = self.mol.frag(frag).atoms.clone();
        let possible = self
            .mol
            .atoms_for_substitution(&atoms, Some(preferred), 1, valency, true, false)
            .ok_or_else(|| {
                Error::new("Failed to assign all unlocanted radicals to actual atoms")
            })?;
        let chain = matches!(self.mol.frag_subtype(frag), "alkaneStem" | "heteroStem");
        if !(chain && possible[0] == self.mol.first_atom(frag)?)
            && self.mol.is_substitution_ambiguous(&possible, 1)
        {
            let name = self.group_name(frag);
            self.ambiguous(format!("Positioning of radical on: {name}"));
        }
        Ok(possible[0])
    }

    fn unlocanted_hydro(&mut self, frag: FragId, hydrogens: &[NodeId]) -> Result<()> {
        let mut accepting = Vec::new();
        let mut removed = Vec::new();
        for atom in self.mol.frag(frag).atoms.clone() {
            if self.mol.atom(atom).kind == "suffix" {
                continue;
            }
            self.mol.ensure_spare_valency_consistent(atom, false)?;
            if self.mol.atom(atom).spare_valency {
                accepting.push(atom);
                self.mol.ensure_spare_valency_consistent(atom, true)?;
                if !self.mol.atom(atom).spare_valency {
                    removed.push(atom);
                }
            }
        }
        let count = hydrogens.len();
        if hydrogens
            .iter()
            .any(|&h| self.mol.tree.value(h) == "perhydro")
        {
            if count != 1 {
                return Err(Error::new(
                    "Unexpected indication of hydrogen when perhydro makes it redundant",
                ));
            }
            for atom in accepting {
                self.mol.atom_mut(atom).spare_valency = false;
            }
            return Ok(());
        }
        let (definite, others): (Vec<AtomId>, Vec<AtomId>) =
            accepting.into_iter().partition(|&a| {
                !removed.contains(&a)
                    && self
                        .mol
                        .intra_neighbours(frag, a)
                        .iter()
                        .any(|&n| self.mol.atom(n).spare_valency)
            });
        let ordered: Vec<AtomId> = definite.iter().chain(&others).copied().collect();
        if count > ordered.len() {
            return Err(Error::new(format!(
                "Cannot find atom to add hydrogen to ({count} requested, {} available)",
                ordered.len()
            )));
        }
        if definite.len() > count + 1
            && !(self.mol.all_atoms_equivalent(&definite)
                && (count == 1 || count == definite.len() - 1))
        {
            let name = self.group_name(frag);
            self.ambiguous(format!(
                "Ambiguous choice of positions to add hydrogen to on {name}"
            ));
        }
        for &atom in &ordered[..count] {
            self.mol.atom_mut(atom).spare_valency = false;
        }
        Ok(())
    }

    fn max_valency_for_unsaturation(&self, atom: AtomId) -> Option<i32> {
        let a = self.mol.atom(atom);
        if let Some(lambda) = a.lambda {
            Some(lambda + a.protons)
        } else if a.charge == 0 {
            valency::hw_valency(a.element)
        } else {
            valency::possible_valencies(a.element, a.charge).and_then(|v| v.last().copied())
        }
    }

    /// Bonds of `frag` that could each take the order `order`.
    pub(crate) fn bonds_to_unsaturate(
        &self,
        frag: FragId,
        order: i32,
        allow_adjacent: bool,
        ignore: &[BondId],
    ) -> Vec<BondId> {
        let mut found: Vec<BondId> = Vec::new();
        let blocked = |a: AtomId| {
            let atom = self.mol.atom(a);
            atom.spare_valency || atom.kind == "suffix" || atom.is_aldehyde
        };
        // The valency the atom would have, or nothing if it has a multiple
        // bond that must not be neighboured.
        let used = |a: AtomId, found: &[BondId]| {
            let mut total = 0;
            for &bond in &self.mol.atom(a).bonds {
                let current = self.mol.bond(bond).order;
                if current != 1 && !allow_adjacent {
                    return None;
                }
                if found.contains(&bond) {
                    if !allow_adjacent {
                        return None;
                    }
                    total += order;
                } else {
                    total += current;
                }
            }
            Some(total)
        };
        let fits = |a: AtomId, total: i32| {
            self.max_valency_for_unsaturation(a)
                .is_none_or(|max| total + (order - 1) + self.mol.atom(a).out_valency <= max)
        };
        for &first in &self.mol.frag(frag).atoms {
            if blocked(first) {
                continue;
            }
            let Some(total) = used(first, &found) else {
                continue;
            };
            if !fits(first, total) {
                continue;
            }
            for &bond in &self.mol.atom(first).bonds {
                if self.mol.bond(bond).order != 1 || found.contains(&bond) || ignore.contains(&bond)
                {
                    continue;
                }
                let second = self.mol.bond(bond).other(first);
                if self.mol.atom(second).frag != frag || blocked(second) {
                    continue;
                }
                if let Some(total) = used(second, &found)
                    && fits(second, total)
                {
                    found.push(bond);
                    break;
                }
            }
        }
        found
    }

    fn unlocanted_unsaturation(&mut self, frag: FragId, order: i32, count: usize) -> Result<()> {
        let mut bonds = self.bonds_to_unsaturate(frag, order, false, &[]);
        let mut alternatives = Vec::new();
        if bonds.len() < count {
            bonds = self.bonds_to_unsaturate(frag, order, true, &[]);
        } else {
            alternatives = self.bonds_to_unsaturate(frag, order, false, &bonds);
        }
        if bonds.len() < count {
            return Err(Error::new(format!(
                "Failed to find bond to change to a bond of order: {order}"
            )));
        }
        if bonds.len() > count
            && !self.is_cycloalkane_case(frag, count, &bonds)?
            && self.mol.frag_subtype(frag) != "hantzschWidman"
        {
            let unambiguous = if alternatives.len() >= count {
                let all: Vec<BondId> = bonds.iter().chain(&alternatives).copied().collect();
                self.mol.all_bonds_equivalent(&all) && count == 1
            } else {
                self.mol.all_bonds_equivalent(&bonds) && (count == 1 || count == bonds.len() - 1)
            };
            if !unambiguous {
                let name = self.group_name(frag);
                self.ambiguous(format!("Unsaturation of bonds of {name}"));
            }
        }
        for &bond in &bonds[..count] {
            self.mol.bond_mut(bond).order = order;
        }
        Ok(())
    }

    fn is_cycloalkane_case(&self, frag: FragId, count: usize, bonds: &[BondId]) -> Result<bool> {
        if count != 1 || !matches!(self.mol.frag_subtype(frag), "alkaneStem" | "heteroStem") {
            return Ok(false);
        }
        let bond = self.mol.bond(bonds[0]);
        let first = self.mol.first_atom(frag)?;
        Ok(self.mol.atom(bond.from).in_cycle
            && self.mol.atom(bond.to).in_cycle
            && (bond.from == first || bond.to == first))
    }

    fn unlocanted_heteroatoms(&mut self, frag: FragId, heteroatoms: &[NodeId]) -> Result<()> {
        // In order of first appearance.
        let mut wanted: Vec<((String, Option<String>), usize)> = Vec::new();
        for &h in heteroatoms {
            let tree = &self.mol.tree;
            let key = (
                tree.attr(h, "value").ok_or_else(missing)?.to_string(),
                tree.attr(h, "lambda").map(str::to_string),
            );
            match wanted.iter_mut().find(|(k, _)| *k == key) {
                Some((_, n)) => *n += 1,
                None => wanted.push((key, 1)),
            }
        }
        let atoms = self.mol.frag(frag).atoms.clone();
        for ((smiles, lambda), count) in wanted {
            let new = self.mol.heteroatom(&smiles)?;
            let (element, charge) = (self.mol.atom(new).element, self.mol.atom(new).charge);
            let candidates = self.replaceable_by(&atoms, element, charge);
            if candidates.len() < count {
                return Err(Error::new(
                    "Cannot find suitable atom for heteroatom replacement",
                ));
            }
            let cyclo = count == 1
                && matches!(self.mol.frag_subtype(frag), "alkaneStem" | "heteroStem")
                && self.mol.atom(self.mol.first_atom(frag)?).in_cycle
                && candidates[0] == self.mol.first_atom(frag)?;
            if candidates.len() > count
                && !cyclo
                && !(self.mol.all_atoms_equivalent(&candidates)
                    && (count == 1 || count == candidates.len() - 1))
            {
                let name = self.group_name(frag);
                self.ambiguous(format!("Heteroatom replacement on {name}"));
            }
            for &atom in &candidates[..count] {
                self.mol.replace_atom(atom, new, true)?;
                if let Some(lambda) = &lambda {
                    let lambda = lambda.parse().map_err(|_| Error::new("Invalid lambda"))?;
                    self.mol.atom_mut(atom).lambda = Some(lambda);
                }
            }
        }
        Ok(())
    }

    /// Atoms that a replacement term for `element` could apply to.
    fn replaceable_by(&self, atoms: &[AtomId], element: u8, charge: i32) -> Vec<AtomId> {
        let max = valency::possible_valencies(element, charge).and_then(|v| v.last().copied());
        let candidates: Vec<AtomId> = atoms
            .iter()
            .copied()
            .filter(|&a| {
                let atom = self.mol.atom(a);
                atom.kind != "suffix"
                    && !(element == atom.element && charge == atom.charge)
                    && (atom.element == CARBON
                        || element == CARBON
                        || (atom.element == OXYGEN
                            && matches!(element, SULFUR | SELENIUM | TELLURIUM)))
                    && max.is_none_or(|max| {
                        self.mol.incoming_valency(a)
                            + i32::from(atom.spare_valency)
                            + atom.out_valency
                            <= max
                    })
            })
            .collect();
        candidates
    }

    fn add_isotopic_hydrogen(&mut self, frag: FragId, to: AtomId, mass: u32) -> Result<()> {
        let hydrogen = self.mol.create_atom(HYDROGEN, frag)?;
        self.mol.atom_mut(hydrogen).isotope = Some(mass);
        self.mol.create_bond(to, hydrogen, 1)?;
        Ok(())
    }

    fn apply_isotopes(&mut self, frag: FragId, specs: &[NodeId], locanted: bool) -> Result<()> {
        for &spec in specs.iter().rev() {
            let isotope = parse_isotope(&self.mol.tree, spec)?;
            if isotope.locants.is_some() != locanted {
                continue;
            }
            if let Some(locants) = &isotope.locants {
                for locant in locants {
                    let atom = self.require(frag, locant)?;
                    if isotope.element == HYDROGEN {
                        self.add_isotopic_hydrogen(frag, atom, isotope.mass)?;
                    } else if self.mol.atom(atom).element == isotope.element {
                        self.mol.atom_mut(atom).isotope = Some(isotope.mass);
                    } else {
                        return Err(Error::new(format!(
                            "The atom at locant {locant} was not the isotope's element"
                        )));
                    }
                }
            } else if isotope.element == HYDROGEN {
                let atoms = self.mol.frag(frag).atoms.clone();
                let preferred = self.mol.frag(frag).default_in_atom;
                let targets = self
                    .mol
                    .atoms_for_substitution(&atoms, preferred, isotope.count, 1, true, false)
                    .ok_or_else(|| {
                        Error::new("Failed to find sufficient hydrogen atoms for isotope")
                    })?;
                if self.mol.is_substitution_ambiguous(&targets, isotope.count)
                    && !self.cas_isotope_case(frag, &targets, isotope.count)
                {
                    let name = self.group_name(frag);
                    self.ambiguous(format!("Position of hydrogen isotope on {name}"));
                }
                for &atom in targets.iter().take(isotope.count) {
                    self.add_isotopic_hydrogen(frag, atom, isotope.mass)?;
                }
            } else {
                let targets: Vec<AtomId> = self
                    .mol
                    .frag(frag)
                    .atoms
                    .iter()
                    .copied()
                    .filter(|&a| self.mol.atom(a).element == isotope.element)
                    .collect();
                if targets.len() < isotope.count {
                    return Err(Error::new(
                        "Failed to find sufficient atoms for isotope replacement",
                    ));
                }
                if self.mol.is_substitution_ambiguous(&targets, isotope.count) {
                    let name = self.group_name(frag);
                    self.ambiguous(format!("Position of isotope on {name}"));
                }
                for &atom in &targets[..isotope.count] {
                    self.mol.atom_mut(atom).isotope = Some(isotope.mass);
                }
            }
            self.mol.tree.detach(spec);
        }
        Ok(())
    }

    /// CAS names leave the position out where all are alike.
    fn cas_isotope_case(&self, frag: FragId, targets: &[AtomId], count: usize) -> bool {
        let atoms = &self.mol.frag(frag).atoms;
        if count != 1 || targets.first() != atoms.first() {
            return false;
        }
        let Some((&first, rest)) = atoms.split_first() else {
            return false;
        };
        let of = |a: AtomId| self.mol.atom(a);
        if let [other] = rest {
            return of(first).element == of(*other).element;
        }
        let valency = |a: AtomId| {
            self.mol
                .intra_neighbours(frag, a)
                .iter()
                .filter_map(|&n| self.mol.bond_between(a, n))
                .map(|b| self.mol.bond(b).order)
                .sum::<i32>()
        };
        of(first).in_cycle
            && rest.iter().all(|&a| {
                of(a).element == of(first).element
                    && valency(a) == valency(first)
                    && of(a).spare_valency == of(first).spare_valency
            })
    }
}
