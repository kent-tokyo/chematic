//! Building the fragment of each group element.

use super::super::Error;
use super::super::build_state::BuildState;
use super::super::chem::{AtomId, FragId};
use super::super::suffix_rules::{has_specific_rules, suffix_rules, tag_attr};
use super::super::tree::NodeId;

type Result<T> = std::result::Result<T, Error>;

const CARBON: u8 = 6;
const R: u8 = 0;
const TRADITIONAL_POSITIONS: [&str; 6] = ["alpha", "beta", "gamma", "delta", "epsilon", "zeta"];

/// `default id 2` and friends: where an addition goes on the parent.
#[derive(Debug, Clone, PartialEq, Eq)]
enum Reference {
    Id(String),
    Locant(String),
}

struct Addition<T> {
    what: T,
    at: Reference,
    /// The name did not say where, so the table's default is used.
    assumed: bool,
}

fn malformed() -> Error {
    Error::new("malformed addition to a group")
}

fn reference(kind: &str, value: &str) -> Result<(Reference, bool)> {
    let kind = kind.to_ascii_lowercase();
    let kind = kind.as_str();
    Ok(match kind {
        "id" => (Reference::Id(value.to_string()), false),
        "locant" => (Reference::Locant(value.to_string()), false),
        "defaultid" => (Reference::Id(value.to_string()), true),
        "defaultlocant" => (Reference::Locant(value.to_string()), true),
        _ => return Err(malformed()),
    })
}

impl BuildState {
    fn attr(&self, element: NodeId, name: &str) -> Option<String> {
        self.mol.tree.attr(element, name).map(str::to_string)
    }

    pub(crate) fn resolve_group(&mut self, group: NodeId) -> Result<FragId> {
        let smiles = self.attr(group, "value").unwrap_or_default();
        let labels = self.attr(group, "labels").unwrap_or_else(|| "none".into());
        let frag = self.mol.build_smiles(&smiles, group, &labels)?;
        self.mol.group_frags.insert(group, frag);
        self.apply_additions(group, frag)?;
        if let Some(locant) = self.attr(group, "defaultInLocant") {
            self.mol.frag_mut(frag).default_in_atom = Some(self.mol.require_locant(frag, &locant)?);
        } else if let Some(id) = self.attr(group, "defaultInID") {
            self.mol.frag_mut(frag).default_in_atom = Some(self.nth_atom(frag, &id)?);
        }
        if let Some(ids) = self.attr(group, "functionalIDs") {
            for id in ids.split(',') {
                let atom = self.nth_atom(frag, id)?;
                self.mol.frag_mut(frag).functional_atoms.push(atom);
            }
        }
        self.number_traditionally(group, frag)?;
        self.label_homology_groups(group, frag)?;
        if self.mol.tree.attr(group, "type") == Some("elementaryAtom") {
            for atom in self.mol.frag(frag).atoms.clone() {
                self.mol.atom_mut(atom).implicit_hydrogen_allowed = false;
            }
        }
        Ok(frag)
    }

    /// The atom `id` places after the fragment's first, counting from 1.
    fn nth_atom(&self, frag: FragId, id: &str) -> Result<AtomId> {
        let offset: u32 = id.parse().map_err(|_| malformed())?;
        let first = self.mol.first_atom(frag)?;
        let number = first
            .0
            .checked_add(offset)
            .and_then(|n| n.checked_sub(1))
            .ok_or_else(malformed)?;
        self.atom_with_id(frag, &number.to_string())
    }

    fn referenced_atom(&self, frag: FragId, group: NodeId, at: &Reference) -> Result<AtomId> {
        match at {
            Reference::Id(id) => self.nth_atom(frag, id),
            Reference::Locant(locant) if locant == "required" => Err(Error::new(format!(
                "{} requires an allowed locant",
                self.mol.tree.value(group)
            ))),
            Reference::Locant(locant) => self.mol.require_locant(frag, locant),
        }
    }

    /// The locants written in front of a group that may take the place of the
    /// defaults, with the element holding them.
    fn front_locants(&self, group: NodeId) -> Result<Option<(NodeId, Vec<String>, bool)>> {
        let tree = &self.mol.tree;
        let Some(previous) = tree.previous_sibling(group) else {
            return Ok(None);
        };
        if tree.name(previous) != "locant" {
            return Ok(None);
        }
        let locants: Vec<String> = tree
            .value(previous)
            .split(',')
            .map(str::to_string)
            .collect();
        let allowed = tree
            .attr(group, "frontLocantsExpected")
            .ok_or_else(|| Error::new("Group does not expect front locants"))?;
        let acceptable = locants.iter().all(|l| allowed.split(',').any(|a| a == l));
        Ok(Some((previous, locants, acceptable)))
    }

    fn use_front_locants(&mut self, group: NodeId, element: NodeId) {
        self.mol.tree.remove_attr(group, "frontLocantsExpected");
        self.mol.tree.detach(element);
    }

    /// Xylene-like nomenclature: groups, heteroatoms and bond orders the
    /// group's name implies.
    fn apply_additions(&mut self, group: NodeId, parent: FragId) -> Result<()> {
        let mut ambiguous = false;
        if let Some(information) = self.attr(group, "addGroup") {
            ambiguous |= self.add_groups(group, parent, &information)?;
        }
        if let Some(information) = self.attr(group, "addHeteroAtom") {
            ambiguous |= self.add_heteroatoms(group, parent, &information)?;
        }
        if let Some(information) = self.attr(group, "addBond")
            && self.mol.tree.attr(group, "subType") != Some("hantzschWidman")
        {
            ambiguous |= self.add_bonds(group, parent, &information)?;
        }
        if ambiguous {
            let name = self.mol.tree.value(group);
            self.ambiguous(format!("{name} describes multiple structures"));
        }
        Ok(())
    }

    fn add_groups(&mut self, group: NodeId, parent: FragId, information: &str) -> Result<bool> {
        let mut additions = Vec::new();
        for entry in information.split(';') {
            let parts: Vec<&str> = entry.split(' ').collect();
            let (smiles, kind, value, labels) = match parts[..] {
                [s, k, v] => (s, k, v, "none"),
                [s, k, v, l] => (s, k, v, l),
                _ => return Err(malformed()),
            };
            let (at, assumed) = reference(kind, value)?;
            let what = self.mol.build_smiles(smiles, group, labels)?;
            additions.push(Addition { what, at, assumed });
        }
        if let Some((element, mut locants, acceptable)) = self.front_locants(group)?
            && (locants.len() == additions.len() || locants.len() + 1 == additions.len())
            && acceptable
        {
            let mut assign = true;
            if locants.len() != additions.len() {
                // The implicit one must be position 1.
                let atom = match &additions[0].at {
                    Reference::Locant(l) => self.mol.require_locant(parent, l)?,
                    Reference::Id(id) => self.nth_atom(parent, id)?,
                };
                assign = self.mol.atom(atom).locants().first().map(String::as_str) == Some("1");
            }
            if assign {
                for addition in additions.iter_mut().rev() {
                    let Some(locant) = locants.pop() else { break };
                    addition.at = Reference::Locant(locant);
                    addition.assumed = false;
                }
                self.use_front_locants(group, element);
            }
        }
        let mut ambiguous = false;
        for addition in additions {
            ambiguous |= addition.assumed;
            let child = addition.what;
            let target = self.referenced_atom(parent, group, &addition.at)?;
            let (from, order) = match self.mol.frag(child).out_atoms.len() {
                0 => {
                    let from = match self.mol.frag(child).default_in_atom {
                        Some(atom) => atom,
                        None => self.mol.first_atom(child)?,
                    };
                    (from, 1)
                }
                1 => {
                    let out = &self.mol.frag(child).out_atoms[0];
                    let found = (out.atom, out.valency);
                    self.mol.remove_out_atom(child, 0);
                    found
                }
                _ => return Err(Error::new("too many outAtoms on group to be added")),
            };
            self.mol
                .incorporate_bonded(child, from, parent, target, order)?;
        }
        Ok(ambiguous)
    }

    fn add_heteroatoms(
        &mut self,
        group: NodeId,
        parent: FragId,
        information: &str,
    ) -> Result<bool> {
        let mut additions = Vec::new();
        for entry in information.split(';') {
            let parts: Vec<&str> = entry.split(' ').collect();
            let [smiles, kind, value] = parts[..] else {
                return Err(malformed());
            };
            let (at, assumed) = reference(kind, value)?;
            additions.push(Addition {
                what: smiles,
                at,
                assumed,
            });
        }
        if let Some((element, locants, acceptable)) = self.front_locants(group)?
            && locants.len() == additions.len()
            && acceptable
        {
            for (addition, locant) in additions.iter_mut().zip(locants) {
                addition.at = Reference::Locant(locant);
                addition.assumed = false;
            }
            self.use_front_locants(group, element);
        }
        let mut ambiguous = false;
        for addition in additions {
            ambiguous |= addition.assumed;
            let target = self.referenced_atom(parent, group, &addition.at)?;
            self.mol.replace_atom_with_smiles(target, addition.what)?;
        }
        Ok(ambiguous)
    }

    fn add_bonds(&mut self, group: NodeId, parent: FragId, information: &str) -> Result<bool> {
        let mut additions = Vec::new();
        for entry in information.split(';') {
            let parts: Vec<&str> = entry.split(' ').collect();
            let [order, kind, value] = parts[..] else {
                return Err(malformed());
            };
            let order: i32 = order.parse().map_err(|_| malformed())?;
            let (at, assumed) = reference(kind, value)?;
            additions.push(Addition {
                what: order,
                at,
                assumed,
            });
        }
        let mut locanted = false;
        if let Some((element, locants, acceptable)) = self.front_locants(group)?
            && locants.len() == additions.len()
            && acceptable
        {
            for (addition, locant) in additions.iter_mut().zip(locants) {
                addition.at = Reference::Locant(locant);
                addition.assumed = false;
            }
            self.use_front_locants(group, element);
            locanted = true;
        }
        let mut ambiguous = false;
        for addition in additions {
            ambiguous |= addition.assumed;
            let target = self.referenced_atom(parent, group, &addition.at)?;
            let bond = self.mol.unsaturate(target, addition.what, parent)?;
            let (from, to, order) = {
                let b = self.mol.bond(bond);
                (b.from, b.to, b.order)
            };
            if !locanted
                && order == 2
                && self.mol.frag(parent).atoms.len() == 5
                && self.mol.atom(from).in_cycle
                && self.mol.atom(to).in_cycle
            {
                self.mol.bond_mut(bond).order = 1;
                self.mol.atom_mut(from).spare_valency = true;
                self.mol.atom_mut(to).spare_valency = true;
            }
        }
        Ok(ambiguous)
    }

    fn carbon_neighbours(&self, atom: AtomId, except: Option<AtomId>) -> Vec<AtomId> {
        let mut found = self.mol.neighbours(atom);
        found.retain(|&a| Some(a) != except && self.mol.atom(a).element == CARBON);
        found
    }

    /// Greek letter locants on acid stems and alkyl chains.
    fn number_traditionally(&mut self, group: NodeId, frag: FragId) -> Result<()> {
        match self.mol.tree.attr(group, "type") {
            Some("acidStem") => {
                let mut start = self.mol.first_atom(frag)?;
                if let Some(applies_to) = self.attr(group, "suffixAppliesTo") {
                    if applies_to.split(',').count() != 1 {
                        return Ok(());
                    }
                    let index: usize = applies_to.parse().map_err(|_| malformed())?;
                    start = *index
                        .checked_sub(1)
                        .and_then(|i| self.mol.frag(frag).atoms.get(i))
                        .ok_or_else(malformed)?;
                }
                let mut previous = start;
                let mut neighbours = self.carbon_neighbours(start, None);
                for position in TRADITIONAL_POSITIONS {
                    let &[next] = &neighbours[..] else { break };
                    if self.mol.atom(next).in_cycle {
                        break;
                    }
                    if !self.mol.atom_has_locant(next, position) {
                        self.mol.add_locant(next, position);
                    }
                    neighbours = self.carbon_neighbours(next, Some(previous));
                    previous = next;
                }
            }
            Some("chain") if self.mol.tree.attr(group, "subType") == Some("alkaneStem") => {
                let atoms = self.mol.frag(frag).atoms.clone();
                if atoms.len() == 1 {
                    return Ok(());
                }
                // A terminal suffix takes position 1, shifting the letters.
                let mut shifted = false;
                if let Some(suffix) = self.mol.tree.next_sibling_named(group, "suffix")
                    && self.mol.tree.attr(suffix, "suffixPrefix").is_none()
                {
                    shifted = match self.mol.tree.attr(suffix, "subType") {
                        Some("terminal") => true,
                        Some("cycleformer") => self.places_acid_group_on_attachment(suffix, frag),
                        _ => false,
                    };
                }
                for atom in atoms {
                    let a = self.mol.atom(atom);
                    let number = match a.locants().first().map(String::as_bytes) {
                        Some(&[digit @ b'0'..=b'9']) if !a.in_cycle => usize::from(digit - b'0'),
                        _ => continue,
                    };
                    let index = if shifted {
                        number.checked_sub(2)
                    } else {
                        number.checked_sub(1)
                    };
                    let limit = if shifted { 7 } else { 6 };
                    if number <= limit
                        && let Some(&letter) = index.and_then(|i| TRADITIONAL_POSITIONS.get(i))
                    {
                        self.mol.add_locant(atom, letter);
                    }
                }
            }
            _ => {}
        }
        Ok(())
    }

    fn places_acid_group_on_attachment(&mut self, suffix: NodeId, frag: FragId) -> bool {
        let group_type = self.mol.frag_type(frag);
        let rules_type = if has_specific_rules(group_type) {
            group_type.to_string()
        } else {
            "standardGroup".to_string()
        };
        let value = self.mol.tree.value(suffix);
        let Ok(rules) = suffix_rules(&rules_type, &value, self.mol.frag_subtype(frag)) else {
            return false;
        };
        let Some(smiles) = rules
            .iter()
            .find(|r| r.0 == "addgroup")
            .and_then(|r| tag_attr(r, "SMILES"))
        else {
            return false;
        };
        let token = self.mol.detached_token("suffix", "");
        let Ok(added) = self.mol.build_smiles(smiles, token, "none") else {
            return false;
        };
        let places = self.mol.first_atom(added).is_ok_and(|first| {
            self.mol.atom(first).bonds.iter().any(|&b| {
                let bond = self.mol.bond(b);
                bond.order > 1 && self.mol.atom(bond.other(first)).element != CARBON
            })
        });
        self.mol.remove_fragment(added).is_ok() && places
    }

    fn label_homology_groups(&mut self, group: NodeId, frag: FragId) -> Result<()> {
        let Some(labels) = self.attr(group, "homology") else {
            return Ok(());
        };
        let atoms: Vec<AtomId> = self
            .mol
            .frag(frag)
            .atoms
            .iter()
            .copied()
            .filter(|&a| self.mol.atom(a).element == R)
            .collect();
        let labels: Vec<&str> = labels.split(';').collect();
        if atoms.len() != labels.len() {
            return Err(Error::new("Homology atoms and labels do not match"));
        }
        for (atom, label) in atoms.into_iter().zip(labels) {
            self.mol.atom_mut(atom).homology_group = Some(label.to_string());
        }
        Ok(())
    }

    /// `mercury(2+)` and `mercury(II)`.
    pub(crate) fn apply_charge_and_oxidation_number(
        &mut self,
        group: NodeId,
        frag: FragId,
    ) -> Result<()> {
        if self.mol.tree.attr(group, "subType") == Some("ousIcAtom") {
            let states = self
                .attr(group, "commonOxidationStatesAndMax")
                .ok_or_else(|| Error::new("Missing oxidation states"))?;
            let number = states
                .split(':')
                .next()
                .and_then(|s| s.parse().ok())
                .ok_or_else(|| Error::new("Malformed oxidation states"))?;
            let first = self.mol.first_atom(frag)?;
            self.mol.atom_mut(first).oxidation_number = Some(number);
        }
        let Some(next) = self.mol.tree.next_sibling(group) else {
            return Ok(());
        };
        let name = self.mol.tree.name(next);
        if matches!(name, "chargeSpecifier" | "oxidationNumberSpecifier") {
            let value = self
                .attr(next, "value")
                .and_then(|v| v.parse().ok())
                .ok_or_else(|| Error::new("Malformed charge or oxidation number"))?;
            let first = self.mol.first_atom(frag)?;
            if name == "chargeSpecifier" {
                self.mol.atom_mut(first).charge = value;
            } else {
                self.mol.atom_mut(first).oxidation_number = Some(value);
            }
            self.mol.tree.detach(next);
        }
        Ok(())
    }
}
