//! Turning suffix elements into changes to their group (`SuffixApplier`).

use std::collections::HashSet;

use super::Error;
use super::build_state::BuildState;
use super::chem::{AtomId, FragId, Molecule};
use super::isotope::parse_isotope;
use super::suffix_rules::{Tag, has_specific_rules, suffix_rules, tag_attr};
use super::tree::NodeId;
use super::valency::{atomic_number, default_valency, possible_valencies};

type Result<T> = std::result::Result<T, Error>;

const HYDROGEN: u8 = 1;
const CARBON: u8 = 6;
const NITROGEN: u8 = 7;
const OXYGEN: u8 = 8;
/// The dummy atom suffix fragments are drawn from.
const R: u8 = 0;

pub(super) fn suffix_type(group_type: &str) -> &str {
    if has_specific_rules(group_type) {
        group_type
    } else {
        "standardGroup"
    }
}

impl Molecule {
    /// Length of the chain numbered 1, 2, 3 and so on.
    pub(crate) fn chain_length(&self, frag: FragId) -> usize {
        let mut length = 0;
        let mut previous = None;
        while let Some(next) = self.atom_by_locant(frag, &(length + 1).to_string()) {
            if previous.is_some_and(|p| self.bond_between(p, next).is_none()) {
                break;
            }
            length += 1;
            previous = Some(next);
        }
        length
    }

    fn suffix_text_attr(&self, suffix: NodeId, name: &str) -> Option<String> {
        self.tree.attr(suffix, name).map(str::to_string)
    }
}

/// One suffix of a group as its rules are carried out.
#[derive(Clone, Copy)]
struct SuffixSite<'a> {
    group: NodeId,
    frag: FragId,
    atoms: &'a [AtomId],
    rules_type: &'a str,
    value: &'a str,
    suffix: NodeId,
    /// Which of the `count` suffixes of this value it is.
    index: usize,
    count: usize,
}

/// What placing suffixes has to remember from one to the next.
#[derive(Default)]
struct Placed {
    candidates: Option<Vec<AtomId>>,
    to_merge: Vec<FragId>,
    detect_cycles: bool,
}

impl BuildState {
    fn suffix_value(&self, suffix: NodeId) -> String {
        self.mol
            .tree
            .attr(suffix, "value")
            .unwrap_or_default()
            .to_string()
    }

    /// Hydrogens a one atom parent has left once its suffixes are added.
    pub(crate) fn mononuclear_capacity_after_suffixes(
        &self,
        group: NodeId,
        suffixes: &[NodeId],
    ) -> Result<Option<i32>> {
        let mol = &self.mol;
        let frag = mol.group_frag(group)?;
        let [parent] = mol.frag(frag).atoms[..] else {
            return Ok(None);
        };
        let rules_type = suffix_type(mol.frag_type(frag));
        let mut reserved = 0;
        for &suffix in suffixes {
            if mol.tree.attr(suffix, "subType") == Some("cycleformer") {
                return Ok(None);
            }
            if mol.tree.attr(suffix, "suffixPrefix").is_some() {
                reserved += 1;
                continue;
            }
            let value = self.suffix_value(suffix);
            for rule in suffix_rules(rules_type, &value, mol.frag_subtype(frag))? {
                match rule.0 {
                    "addgroup" => {
                        let Ok(suffix_frag) = mol.group_frag(suffix) else {
                            return Ok(None);
                        };
                        reserved += mol.incoming_valency(mol.first_atom(suffix_frag)?);
                    }
                    "setOutAtom" => reserved += out_valency(rule)?,
                    "addSuffixPrefixIfNonePresentAndCyclic"
                    | "addFunctionalAtomsToHydroxyGroups"
                    | "chargeHydroxyGroups"
                    | "removeTerminalOxygen"
                    | "convertHydroxyGroupsToOutAtoms"
                    | "convertHydroxyGroupsToPositiveCharge" => {}
                    _ => return Ok(None),
                }
            }
        }
        Ok(Some(
            (mol.substitutable_hydrogens(parent) - reserved).max(0),
        ))
    }

    pub(crate) fn resolve_suffixes(&mut self, group: NodeId, suffixes: &[NodeId]) -> Result<()> {
        let frag = self.mol.group_frag(group)?;
        let atoms = self.mol.frag(frag).atoms.clone();
        let subtype = self.mol.frag_subtype(frag).to_string();
        let rules_type = suffix_type(self.mol.frag_type(frag)).to_string();
        if let Some(associated) = self.mol.suffix_frags.get_mut(&group) {
            associated.clear();
        }
        // Suffixes of one kind are placed together, undoing their multiplication.
        let mut by_value: Vec<(String, Vec<NodeId>)> = Vec::new();
        for &suffix in suffixes {
            let value = self.suffix_value(suffix);
            match by_value.iter_mut().find(|(v, _)| *v == value) {
                Some((_, list)) => list.push(suffix),
                None => by_value.push((value, vec![suffix])),
            }
            if let Ok(suffix_frag) = self.mol.group_frag(suffix) {
                self.apply_suffix_isotopes(suffix, suffix_frag)?;
            }
        }
        let mut placed = Placed::default();
        for (value, list) in &by_value {
            placed.candidates = None;
            let rules = suffix_rules(&rules_type, value, &subtype)?;
            for (index, &suffix) in list.iter().enumerate() {
                let mut suffix_frag: Option<FragId> = None;
                for rule in rules {
                    let site = SuffixSite {
                        group,
                        frag,
                        atoms: &atoms,
                        rules_type: &rules_type,
                        value,
                        suffix,
                        index,
                        count: list.len(),
                    };
                    self.apply_suffix_rule(&site, rule, &mut placed, &mut suffix_frag)?;
                }
                if let Some(added) = suffix_frag {
                    placed.to_merge.push(added);
                    self.mol.group_frags.remove(&suffix);
                }
            }
        }
        self.merge_suffix_frags(frag, &placed.to_merge)?;
        if placed.detect_cycles {
            self.mol.assign_cycles(frag)?;
        }
        Ok(())
    }
    fn apply_suffix_rule(
        &mut self,
        site: &SuffixSite,
        rule: &Tag,
        placed: &mut Placed,
        suffix_frag: &mut Option<FragId>,
    ) -> Result<()> {
        let SuffixSite {
            frag,
            atoms,
            rules_type,
            suffix,
            ..
        } = *site;
        match rule.0 {
            "addgroup" => self.add_suffix_group(site, rule, placed, suffix_frag)?,
            "changecharge" => {
                let charge = int_attr(rule, "charge")?;
                let protons = int_attr(rule, "protons")?;
                if self.mol.tree.attr(suffix, "suffixPrefix").is_none() {
                    match self.suffix_target(frag, suffix, rules_type)? {
                        Some(atom) => self.charge_atom(atom, charge, protons),
                        None => self.charge_somewhere(atoms, charge, protons)?,
                    }
                } else {
                    // A suffix-prefixed acylium.
                    let atom = self.suffix_side(*suffix_frag)?;
                    self.charge_atom(atom, charge, protons);
                }
            }
            "setOutAtom" => self.add_suffix_out_atom(site, rule, placed, *suffix_frag)?,
            "setAcidicElement" => {
                let mut acidic = HashSet::new();
                for element in acidic_elements(rule, &self.mol.tree.value(suffix))? {
                    self.make_acidic(suffix_frag.unwrap_or(frag), element, &mut acidic)?;
                }
            }
            _ => {}
        }
        Ok(())
    }
    fn add_suffix_group(
        &mut self,
        site: &SuffixSite,
        rule: &Tag,
        placed: &mut Placed,
        suffix_frag: &mut Option<FragId>,
    ) -> Result<()> {
        let SuffixSite {
            group,
            frag,
            atoms,
            rules_type,
            value,
            suffix,
            index,
            count,
        } = *site;
        if suffix_frag.is_some() {
            return Err(Error::new("Suffix may only have one addgroup rule"));
        }
        let added = self.mol.group_frag(suffix)?;
        *suffix_frag = Some(added);
        let dummy = self.mol.first_atom(added)?;
        if self.mol.atom(dummy).bonds.is_empty() {
            return Err(Error::new("Dummy atom in suffix should have a bond"));
        }
        if self.mol.tree.attr(suffix, "subType") == Some("cycleformer") {
            self.form_cycle(added, frag, suffix)?;
            placed.detect_cycles = true;
            return Ok(());
        }
        let order = self.mol.incoming_valency(dummy);
        let target = match self.suffix_target(frag, suffix, rules_type)? {
            Some(atom) => atom,
            None => {
                if placed.candidates.is_none() {
                    placed.candidates = Some(
                        self.suffix_candidates(group, frag, atoms, value, rule, count, order)?,
                    );
                }
                placed
                    .candidates
                    .as_ref()
                    .and_then(|c| c.get(index).copied())
                    .ok_or_else(|| Error::new("No atom for suffix"))?
            }
        };
        self.move_suffix_bonds(dummy, target, value)?;
        Ok(())
    }
    fn add_suffix_out_atom(
        &mut self,
        site: &SuffixSite,
        rule: &Tag,
        placed: &mut Placed,
        suffix_frag: Option<FragId>,
    ) -> Result<()> {
        let SuffixSite {
            frag,
            rules_type,
            suffix,
            ..
        } = *site;
        let valency = out_valency(rule)?;
        if self.mol.tree.attr(suffix, "suffixPrefix").is_none() {
            self.merge_suffix_frags(frag, &placed.to_merge)?;
            placed.to_merge.clear();
            match self.suffix_target(frag, suffix, rules_type)? {
                Some(atom) => self.mol.add_out_atom(frag, atom, valency, true),
                None => {
                    let first = self.mol.first_atom(frag)?;
                    self.mol.add_out_atom(frag, first, valency, false);
                }
            }
        } else if let Some(added) = suffix_frag {
            // As in oyl on a ring: the out atom is on the suffix.
            let atom = self.suffix_side(suffix_frag)?;
            self.mol.add_out_atom(added, atom, valency, true);
        } else {
            return Err(Error::new("setOutAtom found before addgroup"));
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn suffix_candidates(
        &mut self,
        group: NodeId,
        frag: FragId,
        atoms: &[AtomId],
        value: &str,
        rule: &Tag,
        required: usize,
        order: i32,
    ) -> Result<Vec<AtomId>> {
        let first = *atoms
            .first()
            .ok_or_else(|| Error::new("Fragment without atoms"))?;
        let mol = &self.mol;
        let mut candidates = mol
            .atoms_for_substitution(
                &mol.frag(frag).atoms,
                Some(first),
                required,
                order,
                true,
                false,
            )
            .ok_or_else(|| Error::new(format!("No suitable atom to attach {value} suffix")))?;
        if candidates.iter().any(|&a| mol.is_characteristic_atom(a)) {
            return Err(Error::new("No suitable atom found to attach suffix"));
        }
        if tag_attr(rule, "ketoneLocant") == Some("yes") && !mol.atom(first).in_cycle {
            let ketone: Vec<AtomId> = candidates
                .iter()
                .copied()
                .filter(|&a| {
                    let bonds = &mol.atom(a).bonds;
                    bonds.len() == 2
                        && bonds.iter().all(|&b| {
                            let bond = mol.bond(b);
                            bond.order == 1 && mol.atom(bond.other(a)).element == CARBON
                        })
                })
                .collect();
            if ketone.len() >= required {
                candidates = ketone;
            }
        }
        let chain = matches!(mol.frag_subtype(frag), "alkaneStem" | "heteroStem");
        let obvious = required == 1 && chain && candidates.first() == mol.frag(frag).atoms.first();
        if !obvious && mol.is_substitution_ambiguous(&candidates, required) {
            let name = mol.tree.value(group);
            self.ambiguous(format!("Addition of {value} suffix to: {name}"));
        }
        Ok(candidates)
    }

    /// Bond what the dummy atom was bonded to onto `target`.
    fn move_suffix_bonds(&mut self, dummy: AtomId, target: AtomId, value: &str) -> Result<()> {
        for bond in self.mol.atom(dummy).bonds.clone() {
            let other = self.mol.bond(bond).other(dummy);
            let order = self.mol.bond(bond).order;
            self.mol.create_bond(target, other, order)?;
            self.mol.remove_bond(bond);
            if self.mol.incoming_valency(target) > 2
                && matches!(value, "aldehyde" | "al" | "aldoxime")
            {
                // Formaldehyde is left substitutable.
                let carbaldehyde =
                    self.mol.atom(other).locants().first().map(String::as_str) == Some("X");
                let atom = if carbaldehyde { other } else { target };
                self.mol.atom_mut(atom).is_aldehyde = true;
            }
        }
        Ok(())
    }

    fn charge_atom(&mut self, atom: AtomId, charge: i32, protons: i32) {
        let atom = self.mol.atom_mut(atom);
        atom.charge += charge;
        atom.protons += protons;
    }

    /// The suffix's end of the one bond joining it to the group.
    fn suffix_side(&self, suffix_frag: Option<FragId>) -> Result<AtomId> {
        let frag = suffix_frag.ok_or_else(|| Error::new("changecharge found before addgroup"))?;
        match self.mol.frag(frag).inter_bonds.as_deref() {
            Some(&[bond]) => {
                let bond = self.mol.bond(bond);
                Ok(if self.mol.atom(bond.from).frag == frag {
                    bond.from
                } else {
                    bond.to
                })
            }
            _ => Err(Error::new("Wrong number of bonds between suffix and group")),
        }
    }

    fn merge_suffix_frags(&mut self, frag: FragId, suffix_frags: &[FragId]) -> Result<()> {
        for &suffix_frag in suffix_frags {
            let dummy = self.mol.first_atom(suffix_frag)?;
            self.mol.remove_atom_and_bonds(dummy);
            // Numeric locants must not clash with the parent's.
            let clashing: Vec<String> = self
                .mol
                .frag_locants(suffix_frag)
                .filter(|l| l.starts_with(|c: char| c.is_ascii_digit()))
                .filter(|l| self.mol.atom_by_locant(frag, l).is_some())
                .map(str::to_string)
                .collect();
            for locant in clashing {
                if let Some(atom) = self.mol.atom_by_locant(suffix_frag, &locant) {
                    self.mol.remove_locant(atom, &locant);
                }
            }
            self.mol.incorporate(suffix_frag, frag)?;
        }
        Ok(())
    }

    fn apply_suffix_isotopes(&mut self, suffix: NodeId, frag: FragId) -> Result<()> {
        if let Some(next) = self.mol.tree.next_sibling(suffix)
            && self.mol.tree.name(next) == "isotopeSpecification"
        {
            if self.mol.tree.attr(next, "type") != Some("boughtonSystem") {
                return Err(Error::new("Unexpected isotope specification after suffix"));
            }
            self.apply_isotope(frag, next, false)?;
        }
        let mut previous = self.mol.tree.previous_sibling(suffix);
        while let Some(element) = previous
            && self.mol.tree.name(element) == "isotopeSpecification"
            && self.mol.tree.attr(element, "type") == Some("iupacSystem")
        {
            previous = self.mol.tree.previous_sibling(element);
            self.apply_isotope(frag, element, true)?;
        }
        Ok(())
    }

    /// Unlocanted Boughton isotopes wait for the whole group unless
    /// `required`.
    fn apply_isotope(&mut self, frag: FragId, element: NodeId, required: bool) -> Result<()> {
        let isotope = parse_isotope(&self.mol.tree, element)?;
        if isotope.locants.is_some() && !required {
            return Ok(());
        }
        let targets = match &isotope.locants {
            Some(locants) => {
                let mut targets = Vec::new();
                for locant in locants {
                    let atom = self.mol.require_locant(frag, locant)?;
                    if isotope.element != HYDROGEN && self.mol.atom(atom).element != isotope.element
                    {
                        return Err(Error::new(format!(
                            "The atom at locant: {locant} was not of the isotope's element"
                        )));
                    }
                    targets.push(atom);
                }
                targets
            }
            None => {
                // All but the dummy atom.
                let atoms = self.mol.frag(frag).atoms.get(1..).unwrap_or_default();
                let found = if isotope.element == HYDROGEN {
                    self.mol
                        .atoms_for_substitution(atoms, None, isotope.count, 1, true, false)
                } else {
                    let same: Vec<AtomId> = atoms
                        .iter()
                        .copied()
                        .filter(|&a| self.mol.atom(a).element == isotope.element)
                        .collect();
                    Some(same)
                };
                let Some(found) = found.filter(|f| f.len() >= isotope.count) else {
                    if required {
                        return Err(Error::new("Failed to find atoms for isotope replacement"));
                    }
                    return Ok(());
                };
                if self.mol.is_substitution_ambiguous(&found, isotope.count) {
                    let name = self.mol.tree.value(self.mol.frag(frag).token);
                    self.ambiguous(format!("Position of isotope on {name}"));
                }
                found[..isotope.count].to_vec()
            }
        };
        for target in targets {
            if isotope.element == HYDROGEN {
                let hydrogen = self.mol.create_atom(HYDROGEN, frag)?;
                self.mol.atom_mut(hydrogen).isotope = Some(isotope.mass);
                self.mol.create_bond(target, hydrogen, 1)?;
            } else {
                self.mol.atom_mut(target).isotope = Some(isotope.mass);
            }
        }
        self.mol.tree.detach(element);
        Ok(())
    }

    /// A suffix such as lactone that joins two atoms of the group.
    fn form_cycle(&mut self, suffix_frag: FragId, frag: FragId, suffix: NodeId) -> Result<()> {
        let dummies: Vec<AtomId> = self
            .mol
            .frag(suffix_frag)
            .atoms
            .iter()
            .copied()
            .filter(|&a| self.mol.atom(a).element == R)
            .collect();
        let [first, second] = dummies[..] else {
            return Err(Error::new(
                "Incorrect number of R atoms associated with cyclic suffix",
            ));
        };
        if self.mol.atom(first).bonds.is_empty() || self.mol.atom(second).bonds.is_empty() {
            return Err(Error::new("Dummy atoms in suffix should have a bond"));
        }
        let (a, mut b) = self.cycle_ends(frag, suffix)?;
        if a == b {
            return Err(Error::new(
                "Cycle forming suffix attempted to use the same atom twice",
            ));
        }
        if self.mol.frag_type(frag) == "carbohydrate" {
            self.mol.remove_terminal_oxygen(a, 2)?;
            self.mol.remove_terminal_oxygen(a, 1)?;
            let hydroxy = self.mol.hydroxy_like_atoms(&self.mol.neighbours(b), OXYGEN);
            let [hydroxy] = hydroxy[..] else {
                return Err(Error::new(
                    "The second locant of a carbohydrate lactone should point to a carbon with \
                     a hydroxyl group",
                ));
            };
            self.mol.remove_terminal_atom(hydroxy)?;
        } else if self.mol.atom(b).element == OXYGEN
            && let [neighbour] = self.mol.neighbours(b)[..]
            && let [other] = self.mol.neighbours(second)[..]
            && self.mol.atom(other).element == OXYGEN
        {
            // Lactone and the like formally replace the hydroxy group.
            self.mol.remove_atom_and_bonds(b);
            b = neighbour;
        }
        for (parent, dummy) in [(a, first), (b, second)] {
            for bond in self.mol.atom(dummy).bonds.clone() {
                let other = self.mol.bond(bond).other(dummy);
                let order = self.mol.bond(bond).order;
                self.mol.create_bond(parent, other, order)?;
                self.mol.remove_bond(bond);
            }
        }
        self.mol.remove_atom_and_bonds(second);
        Ok(())
    }

    fn cycle_ends(&self, frag: FragId, suffix: NodeId) -> Result<(AtomId, AtomId)> {
        let mol = &self.mol;
        if let Some(locant) = mol.suffix_text_attr(suffix, "locant") {
            let locants: Vec<&str> = locant.split(',').collect();
            return match locants[..] {
                [a, b] => Ok((mol.require_locant(frag, a)?, mol.require_locant(frag, b)?)),
                [b] => Ok((mol.require_locant(frag, "1")?, mol.require_locant(frag, b)?)),
                _ => Err(Error::new(
                    "Incorrect number of locants for cycle forming suffix",
                )),
            };
        }
        if let Some(ids) = mol.suffix_text_attr(suffix, "locantID") {
            let ids: Vec<&str> = ids.split(',').collect();
            let [a, b] = ids[..] else {
                return Err(Error::new("A cyclic suffix should have exactly 2 locants"));
            };
            return Ok((self.atom_with_id(frag, a)?, self.atom_with_id(frag, b)?));
        }
        let chain = mol.chain_length(frag);
        if chain > 1 && chain == mol.frag(frag).atoms.len() {
            return Ok((
                mol.require_locant(frag, "1")?,
                mol.require_locant(frag, &chain.to_string())?,
            ));
        }
        if let [hydroxy] = mol.hydroxy_groups(frag)?[..]
            && let Some(one) = mol.atom_by_locant(frag, "1")
        {
            return Ok((one, hydroxy));
        }
        Err(Error::new("cycle forming suffix should be locanted!"))
    }

    pub(crate) fn atom_with_id(&self, frag: FragId, id: &str) -> Result<AtomId> {
        id.parse()
            .ok()
            .map(AtomId)
            .filter(|a| self.mol.frag(frag).atoms.contains(a))
            .ok_or_else(|| Error::new(format!("Couldn't find atom with id {id}")))
    }

    fn suffix_target(
        &self,
        frag: FragId,
        suffix: NodeId,
        rules_type: &str,
    ) -> Result<Option<AtomId>> {
        let tree = &self.mol.tree;
        if let Some(locant) = tree.attr(suffix, "locant") {
            return self.mol.require_locant(frag, locant).map(Some);
        }
        if let Some(id) = tree
            .attr(suffix, "locantID")
            .or_else(|| tree.attr(suffix, "defaultLocantID"))
        {
            return self.atom_with_id(frag, id).map(Some);
        }
        // Acids such as sulfonyl have an explicit out atom.
        if matches!(
            rules_type,
            "acidStem" | "nonCarboxylicAcid" | "chalcogenAcidStem"
        ) {
            return self.mol.first_atom(frag).map(Some);
        }
        Ok(None)
    }

    /// Give a charge suffix without a locant to the likeliest atom.
    fn charge_somewhere(&mut self, atoms: &[AtomId], charge: i32, protons: i32) -> Result<()> {
        let mol = &self.mol;
        // Nitrogen, other heteroatoms, carbon, then already charged atoms.
        let mut ranked: [Vec<AtomId>; 4] = Default::default();
        for &id in atoms {
            let a = mol.atom(id);
            let Some(stable) = possible_valencies(a.element, a.charge + charge) else {
                continue;
            };
            let base = a
                .lambda
                .or_else(|| default_valency(a.element))
                .ok_or_else(|| Error::new("Atom without a default valency"))?;
            if !stable.contains(&(base + a.protons + protons)) {
                continue;
            }
            if protons < 0 {
                let mut hydrogens = mol.substitutable_hydrogens(id);
                if a.spare_valency && !mol.frag(a.frag).indicated_hydrogen.contains(&id) {
                    hydrogens -= 1;
                }
                if hydrogens < 1 {
                    continue;
                }
            }
            let rank = match (a.charge, a.element) {
                (0, NITROGEN) => 0,
                (0, CARBON) => 2,
                (0, _) => 1,
                _ => 3,
            };
            ranked[rank].push(id);
        }
        let first = *atoms
            .first()
            .ok_or_else(|| Error::new("No atoms to add charge suffix to"))?;
        let choices = match ranked.iter().position(|r| !r.is_empty()) {
            Some(0)
                if mol.frag_type(mol.atom(first).frag) == "aminoAcid"
                    && ranked[0].contains(&first) =>
            {
                vec![first]
            }
            Some(rank) => std::mem::take(&mut ranked[rank]),
            None => atoms.to_vec(),
        };
        let chosen = choices[0];
        if !mol.all_atoms_equivalent(&choices) {
            let name = mol.tree.value(mol.frag(mol.atom(chosen).frag).token);
            self.ambiguous(format!("Addition of charge suffix to: {name}"));
        }
        self.charge_atom(chosen, charge, protons);
        Ok(())
    }

    /// Swap atoms of an acid group so that the named element carries the
    /// hydrogen.
    fn make_acidic(
        &mut self,
        frag: FragId,
        element: u8,
        acidic: &mut HashSet<AtomId>,
    ) -> Result<()> {
        let functional = self.mol.frag(frag).functional_atoms.clone();
        for &atom in &functional {
            if self.mol.atom(atom).element == element && acidic.insert(atom) {
                self.leave_ambiguous_group(atom, atom);
                return Ok(());
            }
        }
        for &atom in &functional {
            if acidic.contains(&atom) {
                continue;
            }
            let Some(group) = self.mol.atom(atom).ambiguous_elements.clone() else {
                continue;
            };
            let Some(&other) = group.iter().find(|&&a| self.mol.atom(a).element == element) else {
                continue;
            };
            if other != atom {
                let ours = self.mol.atom(atom).locants().to_vec();
                let theirs = self.mol.atom(other).locants().to_vec();
                self.mol.clear_locants(atom);
                self.mol.clear_locants(other);
                for locant in ours {
                    self.mol.add_locant(other, locant);
                }
                for locant in theirs {
                    self.mol.add_locant(atom, locant);
                }
                let previous = self.mol.atom(other).element;
                self.mol.atom_mut(other).element = self.mol.atom(atom).element;
                self.mol.atom_mut(atom).element = previous;
                self.leave_ambiguous_group(atom, other);
            }
            self.leave_ambiguous_group(atom, atom);
            acidic.insert(atom);
            return Ok(());
        }
        Err(Error::new("Unable to find potential acidic atom"))
    }

    /// Take `leaving` out of the set `member` shares with other atoms.
    fn leave_ambiguous_group(&mut self, member: AtomId, leaving: AtomId) {
        let Some(mut group) = self.mol.atom(member).ambiguous_elements.clone() else {
            return;
        };
        let members = group.clone();
        group.retain(|&a| a != leaving);
        for id in members {
            self.mol.atom_mut(id).ambiguous_elements = Some(group.clone());
        }
    }
}

fn int_attr(rule: &Tag, name: &str) -> Result<i32> {
    tag_attr(rule, name)
        .and_then(|v| v.parse().ok())
        .ok_or_else(|| Error::new("Malformed suffix rule"))
}

fn out_valency(rule: &Tag) -> Result<i32> {
    match tag_attr(rule, "outValency") {
        Some(_) => int_attr(rule, "outValency"),
        None => Ok(1),
    }
}

/// The element the rule names, or those listed in a suffix such as
/// `thioic S,O-acid`.
fn acidic_elements(rule: &Tag, suffix_text: &str) -> Result<Vec<u8>> {
    let unknown = || Error::new("Unknown acidic element");
    if let Some(element) = tag_attr(rule, "element") {
        return Ok(vec![atomic_number(element).ok_or_else(unknown)?]);
    }
    let start = suffix_text.find(' ').map_or(0, |i| i + 1);
    let list = suffix_text
        .rfind('-')
        .and_then(|end| suffix_text.get(start..end))
        .ok_or_else(unknown)?;
    list.split(',')
        .map(|symbol| {
            let mut chars = symbol.chars();
            let capitalised: String = chars
                .next()
                .map(|c| c.to_ascii_uppercase())
                .into_iter()
                .chain(chars)
                .collect();
            atomic_number(&capitalised).ok_or_else(unknown)
        })
        .collect()
}
