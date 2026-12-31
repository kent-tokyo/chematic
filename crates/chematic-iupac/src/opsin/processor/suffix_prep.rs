//! Multipliers, conjunctive nomenclature, locants on adjacent features and the
//! preparation of suffix fragments before they are applied.

use super::super::Error;
use super::super::build_state::BuildState;
use super::super::chem::{AtomId, FragId};
use super::super::suffix_rules::{Tag, has_specific_rules, suffix_rules, tag_attr};
use super::super::tree::NodeId;

type Result<T> = std::result::Result<T, Error>;

const OXYGEN: u8 = 8;
/// More copies than any name needs.
const MAX_MULTIPLIER: usize = 1000;
const CONJUNCTIVE_POSITIONS: [&str; 7] =
    ["alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta"];

fn bug(message: impl Into<String>) -> Error {
    Error::new(message)
}

impl BuildState {
    pub(crate) fn multiplier_value(&self, element: NodeId) -> Result<usize> {
        self.mol
            .tree
            .attr(element, "value")
            .and_then(|v| v.parse().ok())
            .filter(|&n| n <= MAX_MULTIPLIER)
            .ok_or_else(|| bug("Malformed multiplier"))
    }

    pub(crate) fn process_multipliers(&mut self, sub: NodeId) -> Result<()> {
        for multiplier in self.mol.tree.children_named(sub, "multiplier") {
            let tree = &self.mol.tree;
            let previous = tree.previous_sibling(multiplier);
            let locants: Option<Vec<String>> = previous.and_then(|p| {
                let value = tree.value(p);
                match tree.name(p) {
                    "locant" => Some(value.split(',').map(str::to_string).collect()),
                    "colonOrSemiColonDelimitedLocant" => Some(
                        value
                            .strip_suffix('-')
                            .unwrap_or(&value)
                            .split(':')
                            .map(str::to_string)
                            .collect(),
                    ),
                    _ => None,
                }
            });
            let feature = tree
                .next_sibling(multiplier)
                .ok_or_else(|| bug("Nothing to multiply"))?;
            let name = tree.name(feature);
            if !(matches!(
                name,
                "unsaturator" | "suffix" | "subtractivePrefix" | "hydro"
            ) || (name == "heteroatom" && tree.attr(multiplier, "type") != Some("group")))
            {
                continue;
            }
            let count = self.multiplier_value(multiplier)?;
            let locants = locants.filter(|l| l.len() == count);
            if count > 1 {
                self.mol.tree.add_attr(feature, "multiplied", "multiplied");
            }
            for i in (1..count).rev() {
                let copy = self.mol.tree.deep_copy(feature);
                if let Some(locants) = &locants {
                    self.mol.tree.add_attr(copy, "locant", locants[i].clone());
                }
                self.mol.tree.insert_after(feature, copy);
            }
            self.mol.tree.detach(multiplier);
            if let Some(locants) = &locants {
                self.mol
                    .tree
                    .add_attr(feature, "locant", locants[0].clone());
                if let Some(previous) = previous {
                    self.mol.tree.detach(previous);
                }
            }
        }
        Ok(())
    }

    /// The methanol of benzenemethanol becomes a suffix-like group.
    pub(crate) fn detect_conjunctive_suffixes(
        &mut self,
        sub: NodeId,
        all_groups: &mut Vec<NodeId>,
    ) -> Result<()> {
        let groups = self.mol.tree.children_named(sub, "group");
        if groups.len() < 2 {
            return Ok(());
        }
        let is_ring = |g: &NodeId| self.mol.tree.attr(*g, "type") == Some("ring");
        let trailing = groups.iter().rev().take_while(|g| !is_ring(g)).count();
        if trailing == 0 {
            return Ok(());
        }
        if trailing == groups.len() {
            return Err(bug(
                "Unable to find ring associated with conjunctive suffix",
            ));
        }
        if trailing != 1 {
            return Err(bug("Expected two groups in conjunctive nomenclature"));
        }
        let primary = groups[groups.len() - 1];
        let frag = self.mol.group_frag(primary)?;
        let atoms = self.mol.frag(frag).atoms.clone();
        for &atom in &atoms {
            self.mol.clear_locants(atom);
        }
        let mut suffixes = Vec::new();
        let mut next = self.mol.tree.next_sibling(primary);
        while let Some(element) = next {
            if self.mol.tree.name(element) == "suffix" {
                suffixes.push(element);
            }
            next = self.mol.tree.next_sibling(element);
        }
        self.preliminary_suffixes(primary, &mut suffixes)?;
        self.resolve_suffixes(primary, &suffixes)?;
        for suffix in suffixes {
            self.mol.tree.detach(suffix);
        }
        self.mol.tree.set_name(primary, "conjunctiveSuffixGroup");
        all_groups.retain(|&g| g != primary);
        let multiplier = self.mol.tree.previous_sibling(primary);
        let first = *atoms.first().ok_or_else(|| bug("Fragment without atoms"))?;
        let skip = usize::from(self.mol.incoming_valency(first) >= 3);
        for (&atom, letter) in atoms.iter().skip(skip).zip(CONJUNCTIVE_POSITIONS) {
            self.mol.add_locant(atom, letter);
        }
        let multiplier = multiplier.ok_or_else(|| bug("Nothing before conjunctive group"))?;
        if self.mol.tree.name(multiplier) != "multiplier" {
            return Ok(());
        }
        let count = self.multiplier_value(multiplier)?;
        let mut copies = vec![primary];
        for primes in 1..count {
            let element = self.mol.tree.deep_copy(primary);
            let copy = self.mol.copy_fragment(frag, primes)?;
            self.mol.frag_mut(copy).token = element;
            self.mol.group_frags.insert(element, copy);
            copies.push(element);
            self.mol.tree.insert_after(primary, element);
        }
        let locant = self.mol.tree.previous_sibling(multiplier);
        self.mol.tree.detach(multiplier);
        if let Some(locant) = locant
            && self.mol.tree.name(locant) == "locant"
        {
            let values: Vec<String> = self
                .mol
                .tree
                .value(locant)
                .split(',')
                .map(str::to_string)
                .collect();
            if values.len() != count {
                return Err(bug(
                    "mismatch between number of locants and multiplier in conjunctive nomenclature",
                ));
            }
            for (element, value) in copies.into_iter().zip(values) {
                self.mol.tree.add_attr(element, "locant", value);
            }
            self.mol.tree.detach(locant);
        }
        Ok(())
    }

    pub(crate) fn match_locants_to_direct_features(&mut self, sub: NodeId) -> Result<()> {
        let mut locants = self.mol.tree.children_named(sub, "locant");
        for group in self.mol.tree.children_named(sub, "group") {
            if self.mol.tree.attr(group, "subType") != Some("hantzschWidman") {
                continue;
            }
            if self.mol.tree.attr(group, "addBond").is_some()
                && self.mol.tree.first_child_named(sub, "delta").is_none()
            {
                // The position of the double bond of a partially unsaturated
                // ring.
                let delta = self.mol.tree.create("delta", "");
                let before = self
                    .mol
                    .tree
                    .previous_sibling_ignoring(group, &["heteroatom", "multiplier"]);
                match before {
                    Some(locant)
                        if self.mol.tree.name(locant) == "locant"
                            && !self.mol.tree.value(locant).contains(',') =>
                    {
                        let value = self.mol.tree.value(locant);
                        self.mol.tree.set_value(delta, value);
                        self.mol.tree.insert_before(locant, delta);
                        self.mol.tree.detach(locant);
                        locants.retain(|&l| l != locant);
                    }
                    _ => self.mol.tree.insert_child(sub, 0, delta),
                }
            }
            if locants.is_empty() {
                continue;
            }
            let tree = &self.mol.tree;
            let children = tree.children(sub);
            let end = children.iter().position(|&c| c == group).unwrap_or(0);
            let mut before_system = None;
            let mut heteroatoms = Vec::new();
            for &child in children[..end].iter().rev() {
                match tree.name(child) {
                    "locant" => {
                        before_system = Some(child);
                        break;
                    }
                    "heteroatom" => {
                        heteroatoms.push(child);
                        // Already assigned when multipliers were processed.
                        if tree.attr(child, "locant").is_some() {
                            break;
                        }
                    }
                    _ => break,
                }
            }
            heteroatoms.reverse();
            if let Some(locant) = before_system {
                let values: Vec<String> =
                    tree.value(locant).split(',').map(str::to_string).collect();
                let frag = self.mol.group_frag(group)?;
                if values.len() == 1 && self.mol.frag(frag).atoms.len() <= 10 {
                    locants.retain(|&l| l != locant);
                } else if values.len() == heteroatoms.len() {
                    for (&heteroatom, value) in heteroatoms.iter().zip(values) {
                        self.mol.tree.add_attr(heteroatom, "locant", value);
                    }
                    self.mol.tree.detach(locant);
                    locants.retain(|&l| l != locant);
                } else if heteroatoms.len() > 1 {
                    return Err(bug(
                        "Mismatch between number of locants and Hantzsch-Widman heteroatoms",
                    ));
                }
            }
        }
        self.assign_single_locants(&locants);
        Ok(())
    }

    fn assign_single_locants(&mut self, locants: &[NodeId]) {
        for &locant in locants {
            let tree = &mut self.mol.tree;
            let value = tree.value(locant);
            let Some(mut referent) = tree.next_sibling(locant) else {
                continue;
            };
            if value.contains(',') {
                continue;
            }
            if tree.name(referent) == "isotopeSpecification" {
                match tree.next_sibling(referent) {
                    Some(next) => referent = next,
                    None => return,
                }
            }
            let name = tree.name(referent);
            if tree.attr(referent, "locant").is_none()
                && tree.attr(referent, "multiplied").is_none()
                && (matches!(
                    name,
                    "unsaturator"
                        | "suffix"
                        | "heteroatom"
                        | "conjunctiveSuffixGroup"
                        | "subtractivePrefix"
                ) || (name == "hydro" && !tree.value(referent).starts_with("per")))
            {
                tree.add_attr(referent, "locant", value);
                tree.detach(locant);
            }
        }
    }

    pub(crate) fn next_non_charge_suffix(&self, element: NodeId) -> Option<NodeId> {
        let tree = &self.mol.tree;
        let mut next = tree.next_sibling(element);
        while let Some(n) = next {
            if tree.name(n) == "suffix" && tree.attr(n, "type") != Some("charge") {
                return Some(n);
            }
            next = tree.next_sibling(n);
        }
        None
    }

    fn string_attr(&self, element: NodeId, name: &str) -> Option<String> {
        self.mol.tree.attr(element, name).map(str::to_string)
    }

    pub(crate) fn preliminary_suffixes(
        &mut self,
        group: NodeId,
        suffixes: &mut Vec<NodeId>,
    ) -> Result<()> {
        let frag = self.mol.group_frag(group)?;
        if self.mol.tree.attr(group, "suffixAppliesTo").is_some() {
            // Usually a trivial polyacid or an amino acid.
            self.suffix_applies_to(group, suffixes, frag)?;
        } else if let Some(&suffix) = suffixes
            .iter()
            .find(|&&s| self.mol.tree.attr(s, "additionalValue").is_some())
        {
            return Err(bug(format!(
                "suffix: {} used on an inappropriate group",
                self.mol.tree.value(suffix)
            )));
        }
        self.default_suffix_locants(group, frag)?;
        let mut suffix_frags = self.add_suffix_fragments(suffixes, frag)?;
        self.mol.suffix_frags.insert(group, suffix_frags.clone());
        let mut resolved = false;
        // Sulfonoate and the like must be one fragment for infixes.
        if self.mol.tree.attr(group, "type") == Some("chalcogenAcidStem") {
            self.resolve_suffixes(group, suffixes)?;
            resolved = true;
        }
        self.add_suffix_prefixes(suffixes)?;
        self.replace_by_infixes(suffixes, &mut suffix_frags)?;
        if let Some(associated) = self.mol.suffix_frags.get_mut(&group)
            && !resolved
        {
            *associated = suffix_frags;
        }
        self.remove_hydroxy_groups(suffixes, frag)?;
        // Oxalic acid is replaced as a non carboxylic acid would be.
        if self.mol.tree.value(group) == "oxal" {
            self.resolve_suffixes(group, suffixes)?;
            self.mol.tree.set_attr(group, "type", "nonCarboxylicAcid");
            resolved = true;
        }
        if resolved {
            while let Some(suffix) = suffixes.pop() {
                self.mol.tree.detach(suffix);
            }
        }
        if let Some(number) = self.string_attr(group, "numberOfFunctionalAtomsToRemove") {
            let number: usize = number.parse().map_err(|_| bug("Malformed count"))?;
            if number > self.mol.frag(frag).functional_atoms.len() {
                return Err(bug(
                    "Too many hydrogen for the number of positions on non carboxylic acid",
                ));
            }
            for atom in self
                .mol
                .frag_mut(frag)
                .functional_atoms
                .drain(..number)
                .collect::<Vec<_>>()
            {
                let atom = self.mol.atom_mut(atom);
                atom.charge = 0;
                atom.protons = 0;
            }
        }
        Ok(())
    }

    fn default_suffix_locants(&mut self, group: NodeId, frag: FragId) -> Result<()> {
        let Some(defaults) = self.string_attr(group, "suffixAppliesToByDefault") else {
            return Ok(());
        };
        let mut suffixes = Vec::new();
        let mut next = self.next_non_charge_suffix(group);
        while let Some(suffix) = next {
            suffixes.push(suffix);
            next = self.next_non_charge_suffix(suffix);
        }
        let instructions: Vec<&str> = defaults.split(',').collect();
        if suffixes.is_empty() || instructions.len() != suffixes.len() {
            return Ok(());
        }
        for (suffix, offset) in suffixes.into_iter().zip(instructions) {
            let id = self.nth_id(frag, offset)?;
            self.mol.tree.add_attr(suffix, "defaultLocantID", id);
        }
        Ok(())
    }

    /// The id of the atom `offset` places after the fragment's first.
    fn nth_id(&self, frag: FragId, offset: &str) -> Result<String> {
        let first = self.mol.first_atom(frag)?;
        offset
            .parse::<u32>()
            .ok()
            .and_then(|n| first.0.checked_add(n)?.checked_sub(1))
            .map(|id| id.to_string())
            .ok_or_else(|| bug("Malformed atom reference"))
    }

    fn suffix_applies_to(
        &mut self,
        group: NodeId,
        suffixes: &mut Vec<NodeId>,
        frag: FragId,
    ) -> Result<()> {
        let acid = self.mol.tree.attr(group, "type") == Some("acidStem");
        let Some(suffix) = self.next_non_charge_suffix(group) else {
            if acid {
                return Err(bug("No suffix where suffix was expected"));
            }
            return Ok(());
        };
        if suffixes.len() > 1 && acid {
            return Err(bug("More than one suffix detected on trivial polyAcid"));
        }
        let applies = self
            .string_attr(group, "suffixAppliesTo")
            .unwrap_or_default();
        let offsets: Vec<&str> = applies.split(',').collect();
        let inappropriate = |tree: &super::super::tree::Tree| {
            bug(format!(
                "suffix: {} used on an inappropriate group",
                tree.value(suffix)
            ))
        };
        if self.mol.tree.attr(suffix, "subType") == Some("cycleformer") {
            let [a, b] = offsets[..] else {
                return Err(inappropriate(&self.mol.tree));
            };
            let ids = format!("{},{}", self.nth_id(frag, a)?, self.nth_id(frag, b)?);
            self.mol.tree.add_attr(suffix, "locantID", ids);
            return Ok(());
        }
        // amic, aldehydic, anilic and amoyl differ between the two ends.
        let additional = self.string_attr(suffix, "additionalValue");
        if additional.is_some() && offsets.len() < 2 {
            return Err(inappropriate(&self.mol.tree));
        }
        if self.mol.tree.attr(suffix, "locant").is_none() {
            let id = self.nth_id(frag, offsets[0])?;
            self.mol.tree.add_attr(suffix, "locantID", id);
        }
        for offset in &offsets[1..] {
            let new = self.mol.tree.create("suffix", "");
            match &additional {
                None => {
                    for name in ["value", "type", "subType"] {
                        if let Some(value) = self.string_attr(suffix, name) {
                            self.mol.tree.add_attr(new, name, value);
                        }
                    }
                    // Infixes affecting double bonds are cloned.
                    if let Some(infix) = self.string_attr(suffix, "infix")
                        && infix.starts_with('=')
                    {
                        self.mol.tree.add_attr(new, "infix", infix);
                    }
                }
                Some(value) => {
                    self.mol.tree.add_attr(new, "value", value.clone());
                    self.mol.tree.add_attr(new, "type", "root");
                }
            }
            let id = self.nth_id(frag, offset)?;
            self.mol.tree.add_attr(new, "locantID", id);
            self.mol.tree.insert_after(suffix, new);
            suffixes.push(new);
        }
        Ok(())
    }

    pub(super) fn rules_for(&self, suffix: NodeId, frag: FragId) -> Result<&'static [Tag]> {
        let group_type = self.mol.frag_type(frag);
        let rules_type = if has_specific_rules(group_type) {
            group_type
        } else {
            "standardGroup"
        };
        let value = self.mol.tree.attr(suffix, "value").unwrap_or_default();
        suffix_rules(rules_type, value, self.mol.frag_subtype(frag))
    }

    /// Build the fragment each suffix adds, and apply the rules that change
    /// the group itself.
    fn add_suffix_fragments(&mut self, suffixes: &[NodeId], frag: FragId) -> Result<Vec<FragId>> {
        let mut built = Vec::new();
        for &suffix in suffixes {
            let locant = self.string_attr(suffix, "locant");
            let locant_id = self.string_attr(suffix, "locantID");
            let likely = if let Some(locant) = locant.filter(|l| !l.contains(',')) {
                self.mol.atom_by_locant(frag, &locant)
            } else if let Some(id) = locant_id.filter(|l| !l.contains(',')) {
                Some(self.atom_with_id(frag, &id)?)
            } else {
                None
            };
            let likely = match likely {
                Some(atom) => atom,
                None => self.mol.first_atom(frag)?,
            };
            let cyclic = self.mol.atom(likely).in_cycle;
            let mut suffix_frag = None;
            for rule in self.rules_for(suffix, frag)? {
                let no_fragment = |name: &str| {
                    if suffix_frag.is_some() {
                        Err(bug(format!("{name} is not compatible with addgroup")))
                    } else {
                        Ok(())
                    }
                };
                match rule.0 {
                    "addgroup" => suffix_frag = Some(self.suffix_group(rule)?),
                    "addSuffixPrefixIfNonePresentAndCyclic" => {
                        if cyclic && self.mol.tree.attr(suffix, "suffixPrefix").is_none() {
                            let smiles = tag_attr(rule, "SMILES").unwrap_or_default();
                            self.mol.tree.add_attr(suffix, "suffixPrefix", smiles);
                        }
                    }
                    "addFunctionalAtomsToHydroxyGroups" => {
                        no_fragment(rule.0)?;
                        self.add_functional_hydroxy(likely);
                    }
                    "chargeHydroxyGroups" => {
                        no_fragment(rule.0)?;
                        self.charge_hydroxy(likely);
                    }
                    "removeTerminalOxygen" => {
                        no_fragment(rule.0)?;
                        let order = tag_attr(rule, "order")
                            .and_then(|v| v.parse().ok())
                            .ok_or_else(|| bug("Malformed suffix rule"))?;
                        self.mol.remove_terminal_oxygen(likely, order)?;
                    }
                    _ => {}
                }
            }
            if let Some(added) = suffix_frag {
                built.push(added);
                self.mol.group_frags.insert(suffix, added);
            }
        }
        Ok(built)
    }

    /// The fragment an `addgroup` rule describes.
    fn suffix_group(&mut self, rule: &Tag) -> Result<FragId> {
        let labels = tag_attr(rule, "labels").unwrap_or("none");
        let token = self.mol.detached_token("suffix", "");
        let smiles = tag_attr(rule, "SMILES").ok_or_else(|| bug("Malformed suffix rule"))?;
        let frag = self.mol.build_smiles(smiles, token, labels)?;
        let atoms = self.mol.frag(frag).atoms.clone();
        let atom_at = |id: &str| {
            id.parse::<usize>()
                .ok()
                .and_then(|n| atoms.get(n.checked_sub(1)?).copied())
                .ok_or_else(|| bug("Suffix rule refers to an atom outside its fragment"))
        };
        if let Some(ids) = tag_attr(rule, "functionalIDs") {
            for id in ids.split(',') {
                let atom = atom_at(id)?;
                self.mol.frag_mut(frag).functional_atoms.push(atom);
            }
        }
        if let Some(ids) = tag_attr(rule, "outIDs") {
            for id in ids.split(',') {
                let atom = atom_at(id)?;
                self.mol.add_out_atom(frag, atom, 1, true);
            }
        }
        Ok(frag)
    }

    /// Singly bonded, uncharged, terminal oxygens next to `atom`.
    fn single_bonded_hydroxy(&self, atom: AtomId) -> Vec<AtomId> {
        self.mol
            .atom(atom)
            .bonds
            .iter()
            .filter_map(|&b| {
                let bond = self.mol.bond(b);
                let other = bond.other(atom);
                let a = self.mol.atom(other);
                (a.element == OXYGEN && a.charge == 0 && a.bonds.len() == 1 && bond.order == 1)
                    .then_some(other)
            })
            .collect()
    }

    fn add_functional_hydroxy(&mut self, atom: AtomId) {
        for oxygen in self.single_bonded_hydroxy(atom) {
            let frag = self.mol.atom(oxygen).frag;
            self.mol.frag_mut(frag).functional_atoms.push(oxygen);
        }
    }

    fn charge_hydroxy(&mut self, atom: AtomId) {
        for oxygen in self.single_bonded_hydroxy(atom) {
            let oxygen = self.mol.atom_mut(oxygen);
            oxygen.charge -= 1;
            oxygen.protons -= 1;
        }
    }

    /// Hydroxy groups that become attachment points or cations.
    fn remove_hydroxy_groups(&mut self, suffixes: &[NodeId], frag: FragId) -> Result<()> {
        for &suffix in suffixes {
            for rule in self.rules_for(suffix, frag)? {
                let to_out_atom = match rule.0 {
                    "convertHydroxyGroupsToOutAtoms" => true,
                    "convertHydroxyGroupsToPositiveCharge" => false,
                    _ => continue,
                };
                for atom in self.mol.frag(frag).atoms.clone() {
                    let a = self.mol.atom(atom);
                    if a.element != OXYGEN || a.charge != 0 || a.out_valency != 0 {
                        continue;
                    }
                    let &[bond] = &a.bonds[..] else { continue };
                    if self.mol.bond(bond).order != 1 {
                        continue;
                    }
                    let adjacent = self.mol.bond(bond).other(atom);
                    if self.mol.atom(adjacent).element == OXYGEN {
                        continue;
                    }
                    self.mol.remove_atom_and_bonds(atom);
                    if to_out_atom {
                        self.mol.add_out_atom(frag, adjacent, 1, true);
                    } else {
                        let adjacent = self.mol.atom_mut(adjacent);
                        adjacent.charge += 1;
                        adjacent.protons -= 1;
                    }
                }
            }
        }
        Ok(())
    }

    /// The carbo of carboxamide on a ring.
    fn add_suffix_prefixes(&mut self, suffixes: &[NodeId]) -> Result<()> {
        for &suffix in suffixes {
            let Some(smiles) = self.string_attr(suffix, "suffixPrefix") else {
                continue;
            };
            let token = self.mol.detached_token("suffix", "");
            let prefix = self.mol.build_smiles(&smiles, token, "none")?;
            let first = self.mol.first_atom(prefix)?;
            self.add_functional_hydroxy(first);
            let text = self.mol.tree.value(suffix);
            if text.ends_with("ate") || text.ends_with("at") {
                self.charge_hydroxy(first);
            }
            // Keeps the atom from being given a locant.
            self.mol.add_locant(first, "X");
            let suffix_frag = self.mol.group_frag(suffix)?;
            self.mol.incorporate(prefix, suffix_frag)?;
            let dummy = self.mol.first_atom(suffix_frag)?;
            for bond in self.mol.atom(dummy).bonds.clone() {
                let neighbour = self.mol.bond(bond).other(dummy);
                let order = self.mol.bond(bond).order;
                self.mol.remove_bond(bond);
                self.mol.create_bond(neighbour, first, order)?;
            }
            self.mol.create_bond(first, dummy, 1)?;
        }
        Ok(())
    }
}
