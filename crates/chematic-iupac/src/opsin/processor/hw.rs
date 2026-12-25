//! Hantzsch-Widman rings, a few irregular trivial names and element symbol
//! locants.

use super::super::Error;
use super::super::build_state::BuildState;
use super::super::chem::{AtomId, FragId};
use super::super::tree::NodeId;
use super::super::valency::atomic_number;

type Result<T> = std::result::Result<T, Error>;

const CARBON: u8 = 6;
const NITROGEN: u8 = 7;
const OXYGEN: u8 = 8;
const SULFUR: u8 = 16;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Instruction {
    Blocked,
    NotIcAcid,
    NotNothingOrOlate,
    AsStandaloneRing,
    Saturated,
    None,
}

/// Names whose heteroatom positions are not the ones the rules would give, or
/// that usually mean something else. Elements are atomic numbers in order.
#[rustfmt::skip]
const SPECIAL_RINGS: &[(&str, Instruction, &[u8])] = {
    use Instruction::*;
    &[
        ("oxin", Blocked, &[]),
        ("azin", Blocked, &[]),
        ("selenin", NotIcAcid, &[34, 6, 6, 6, 6, 6]),
        ("tellurin", NotIcAcid, &[52, 6, 6, 6, 6, 6]),
        ("thiol", NotNothingOrOlate, &[16, 6, 6, 6, 6]),
        ("selenol", NotNothingOrOlate, &[34, 6, 6, 6, 6]),
        ("tellurol", NotNothingOrOlate, &[52, 6, 6, 6, 6]),
        ("oxazol", None, &[8, 6, 7, 6, 6]),
        ("thiazol", None, &[16, 6, 7, 6, 6]),
        ("selenazol", None, &[34, 6, 7, 6, 6]),
        ("tellurazol", None, &[52, 6, 7, 6, 6]),
        ("oxazolidin", None, &[8, 6, 7, 6, 6]),
        ("thiazolidin", None, &[16, 6, 7, 6, 6]),
        ("selenazolidin", None, &[34, 6, 7, 6, 6]),
        ("tellurazolidin", None, &[52, 6, 7, 6, 6]),
        ("oxazolid", None, &[8, 6, 7, 6, 6]),
        ("thiazolid", None, &[16, 6, 7, 6, 6]),
        ("selenazolid", None, &[34, 6, 7, 6, 6]),
        ("tellurazolid", None, &[52, 6, 7, 6, 6]),
        ("oxazolin", None, &[8, 6, 7, 6, 6]),
        ("thiazolin", None, &[16, 6, 7, 6, 6]),
        ("selenazolin", None, &[34, 6, 7, 6, 6]),
        ("tellurazolin", None, &[52, 6, 7, 6, 6]),
        ("azazazin", AsStandaloneRing, &[7, 6, 7, 6, 7, 6]),
        ("oxoxolan", None, &[8, 6, 8, 6, 6]),
        ("oxoxol", None, &[8, 6, 8, 6, 6]),
        ("oxoxan", None, &[8, 6, 6, 8, 6, 6]),
        ("oxoxin", None, &[8, 6, 6, 8, 6, 6]),
        ("oxoxoxan", AsStandaloneRing, &[8, 6, 8, 6, 8, 6]),
        ("boroxin", Saturated, &[8, 5, 8, 5, 8, 5]),
        ("borazin", Saturated, &[7, 5, 7, 5, 7, 5]),
        ("borthiin", Saturated, &[16, 5, 16, 5, 16, 5]),
    ]
};

impl BuildState {
    /// The first element symbol written in a heteroatom's value.
    fn heteroatom_element(&self, heteroatom: NodeId) -> Result<u8> {
        let value = self.mol.tree.attr(heteroatom, "value").unwrap_or_default();
        let bytes = value.as_bytes();
        bytes
            .iter()
            .position(u8::is_ascii_uppercase)
            .and_then(|start| {
                let end = match bytes.get(start + 1) {
                    Some(c) if c.is_ascii_lowercase() => start + 2,
                    _ => start + 1,
                };
                atomic_number(&value[start..end])
            })
            .ok_or_else(|| Error::new("Failed to extract element from Hantzsch-Widman heteroatom"))
    }

    fn set_heteroatom(&mut self, atom: AtomId, heteroatom: NodeId) -> Result<()> {
        self.mol.atom_mut(atom).element = self.heteroatom_element(heteroatom)?;
        if let Some(lambda) = self.mol.tree.attr(heteroatom, "lambda") {
            let lambda = lambda
                .parse()
                .map_err(|_| Error::new("Malformed lambda value"))?;
            self.mol.atom_mut(atom).lambda = Some(lambda);
        }
        self.mol.tree.detach(heteroatom);
        Ok(())
    }

    pub(crate) fn process_hantzsch_widman(&mut self, sub: NodeId) -> Result<()> {
        for group in self.mol.tree.children_named(sub, "group") {
            if self.mol.tree.attr(group, "subType") != Some("hantzschWidman") {
                continue;
            }
            self.process_hw_ring(sub, group)?;
        }
        Ok(())
    }

    fn process_hw_ring(&mut self, sub: NodeId, group: NodeId) -> Result<()> {
        let ring = self.mol.group_frag(group)?;
        let atoms = self.mol.frag(ring).atoms.clone();
        let mut heteroatoms = Vec::new();
        let mut previous = self.mol.tree.previous_sibling(group);
        while let Some(element) = previous
            && self.mol.tree.name(element) == "heteroatom"
        {
            heteroatoms.push(element);
            previous = self.mol.tree.previous_sibling(element);
        }
        heteroatoms.reverse();
        let no_locants = heteroatoms
            .iter()
            .all(|&h| self.mol.tree.attr(h, "locant").is_none());
        self.check_blocked_hw(group, &atoms, &heteroatoms)?;
        let mut name = String::new();
        for &heteroatom in &heteroatoms {
            let value = self.mol.tree.value(heteroatom);
            name.push_str(value.strip_suffix('a').unwrap_or(&value));
        }
        name.push_str(&self.mol.tree.value(group));
        self.mol.tree.set_value(group, name.clone());
        if no_locants
            && !heteroatoms.is_empty()
            && let Some(&(_, instruction, elements)) =
                SPECIAL_RINGS.iter().find(|(n, ..)| *n == name)
            && self.special_ring_applies(group, &name, instruction, &atoms)?
        {
            for (i, &element) in elements.iter().enumerate() {
                let atom = self.mol.require_locant(ring, &(i + 1).to_string())?;
                self.mol.atom_mut(atom).element = element;
            }
            for &heteroatom in &heteroatoms {
                self.mol.tree.detach(heteroatom);
            }
            heteroatoms.clear();
        }
        let mut unplaced = Vec::new();
        for heteroatom in heteroatoms {
            let Some(locant) = self.mol.tree.attr(heteroatom, "locant") else {
                unplaced.push(heteroatom);
                continue;
            };
            let locant = locant.to_string();
            let atom = self.mol.require_locant(ring, &locant)?;
            if self.mol.atom(atom).element != CARBON {
                return Err(Error::new(
                    "Duplicate locants present in Hantzsch-Widman system",
                ));
            }
            self.set_heteroatom(atom, heteroatom)?;
        }
        self.apply_deltas(sub, group, ring)?;
        if !unplaced.is_empty() {
            self.place_heteroatoms(group, &name, &atoms, &unplaced)?;
        }
        if name == "thithiazol" {
            self.charge_thiazole_sulfur(group, &atoms)?;
        }
        Ok(())
    }
    fn check_blocked_hw(
        &mut self,
        group: NodeId,
        atoms: &[AtomId],
        heteroatoms: &[NodeId],
    ) -> Result<()> {
        if atoms.len() == 6 && self.mol.tree.value(group) == "an" {
            let mut nitrogen = false;
            let mut group_14 = false;
            for &heteroatom in heteroatoms {
                let element = self.heteroatom_element(heteroatom)?;
                nitrogen |= element == NITROGEN;
                // Si, Ge, Sn, Pb
                group_14 |= matches!(element, 14 | 32 | 50 | 82);
            }
            let saturated = atoms.iter().all(|&a| !self.mol.atom(a).spare_valency);
            if saturated && !nitrogen && group_14 {
                return Err(Error::new("Blocked Hantzsch-Widman system"));
            }
        }
        Ok(())
    }
    fn apply_deltas(&mut self, sub: NodeId, group: NodeId, ring: FragId) -> Result<()> {
        for delta in self.mol.tree.children_named(sub, "delta") {
            let locant = self.mol.tree.value(delta);
            if locant.is_empty() {
                let unsaturator = self.mol.tree.create("unsaturator", "");
                self.mol.tree.set_attr(unsaturator, "value", "2");
                self.mol.tree.insert_after(group, unsaturator);
            } else {
                let atom = self.mol.require_locant(ring, &locant)?;
                self.mol.unsaturate(atom, 2, ring)?;
            }
            self.mol.tree.detach(delta);
        }
        Ok(())
    }
    fn charge_thiazole_sulfur(&mut self, group: NodeId, atoms: &[AtomId]) -> Result<()> {
        if let Some(suffix) = self.mol.tree.next_sibling(group)
            && self.mol.tree.attr(suffix, "type") == Some("charge")
            && self.mol.tree.attr(suffix, "locant").is_none()
        {
            let locant = atoms
                .iter()
                .find(|&&a| self.mol.atom(a).element == SULFUR)
                .and_then(|&a| self.mol.atom(a).locants().first().cloned())
                .ok_or_else(|| Error::new("No sulfur to charge"))?;
            self.mol.tree.add_attr(suffix, "locant", locant);
        }
        Ok(())
    }

    /// Whether to take the positions from the special ring table.
    fn special_ring_applies(
        &mut self,
        group: NodeId,
        name: &str,
        instruction: Instruction,
        atoms: &[AtomId],
    ) -> Result<bool> {
        let tree = &self.mol.tree;
        let followed_by_token = tree.attr(group, "subsequentUnsemanticToken").is_some();
        let next = tree.next_sibling(group);
        let plain_suffix = |value: &str| {
            next.is_some_and(|n| {
                tree.name(n) == "suffix"
                    && tree.attr(n, "locant").is_none()
                    && tree.attr(n, "value") == Some(value)
            })
        };
        match instruction {
            Instruction::Blocked => {
                return Err(Error::new("Blocked Hantzsch-Widman system"));
            }
            Instruction::Saturated => {
                for &atom in atoms {
                    self.mol.atom_mut(atom).spare_valency = false;
                }
            }
            Instruction::NotIcAcid => {
                if !followed_by_token && plain_suffix("ic") {
                    return Err(Error::new(format!(
                        "{name}ic appears to be a generic class name, not a Hantzsch-Widman ring"
                    )));
                }
            }
            Instruction::NotNothingOrOlate => {
                if !followed_by_token && (next.is_none() || plain_suffix("ate")) {
                    return Err(Error::new(format!(
                        "{name} has the syntax for a Hantzsch-Widman ring but probably does not \
                         mean that in this context"
                    )));
                }
            }
            Instruction::AsStandaloneRing => {
                let alone = tree
                    .parent(group)
                    .is_none_or(|p| tree.children_named(p, "group").len() <= 1);
                return Ok(alone);
            }
            Instruction::None => {}
        }
        Ok(true)
    }

    /// Heteroatoms without locants take the first carbons.
    fn place_heteroatoms(
        &mut self,
        group: NodeId,
        name: &str,
        atoms: &[AtomId],
        heteroatoms: &[NodeId],
    ) -> Result<()> {
        let carbons: Vec<AtomId> = atoms
            .iter()
            .copied()
            .filter(|&a| self.mol.atom(a).element == CARBON)
            .collect();
        let count = heteroatoms.len();
        if count > 1 && count + 1 < carbons.len() {
            let tree = &self.mol.tree;
            let benzo = tree
                .previous_sibling_named(group, "group")
                .is_some_and(|g| matches!(tree.value(g).as_str(), "benz" | "benzo"));
            if !benzo && tree.attr(group, "subsequentUnsemanticToken") != Some("o") {
                self.ambiguous(format!(
                    "Heteroatom positioning in the Hantzsch-Widman name {name}"
                ));
            }
        }
        if count > carbons.len() {
            return Err(Error::new(format!(
                "{count} heteroatoms were specified for a Hantzsch-Widman ring with only {} atoms",
                carbons.len()
            )));
        }
        for (&heteroatom, atom) in heteroatoms.iter().zip(carbons) {
            self.set_heteroatom(atom, heteroatom)?;
        }
        Ok(())
    }

    pub(crate) fn assign_element_symbol_locants(&mut self, sub: NodeId) -> Result<()> {
        let groups = self.mol.tree.children_named(sub, "group");
        let Some((&last, others)) = groups.split_last() else {
            return Err(Error::new("Substituent without a group"));
        };
        let mut suffix_frags: Vec<FragId> = self
            .mol
            .suffix_frags
            .get(&last)
            .cloned()
            .ok_or_else(|| Error::new("Group whose suffixes were not prepared"))?;
        let frag = self.mol.group_frag(last)?;
        for group in self.mol.tree.children_named(sub, "conjunctiveSuffixGroup") {
            suffix_frags.push(self.mol.group_frag(group)?);
        }
        self.mol.assign_element_locants(frag, &suffix_frags)?;
        for &group in others.iter().rev() {
            let frag = self.mol.group_frag(group)?;
            self.mol.assign_element_locants(frag, &[])?;
        }
        Ok(())
    }

    /// Remove the hydroxy-like atom of `element` next to the atom at `locant`.
    pub(crate) fn apply_subtractive_prefix(
        &mut self,
        frag: FragId,
        element: u8,
        locant: &str,
    ) -> Result<()> {
        let atom = self.mol.require_locant(frag, locant)?;
        let neighbours = self.mol.neighbours(atom);
        let Some(&remove) = self.mol.hydroxy_like_atoms(&neighbours, element).first() else {
            return Err(Error::new(format!(
                "Unable to find terminal atom at locant {locant} for subtractive nomenclature"
            )));
        };
        // As when deoxy removes the anomeric OH of an aminoglycoside.
        if self.mol.is_functional_atom(remove) {
            let functional = &mut self.mol.frag_mut(frag).functional_atoms;
            if let Some(i) = functional.iter().position(|&a| a == remove) {
                functional.remove(i);
            }
            if let Some(&next) = self.mol.neighbours(remove).first() {
                self.mol.frag_mut(frag).functional_atoms.push(next);
            }
        }
        self.mol.remove_terminal_atom(remove)
    }

    pub(crate) fn handle_processor_group_irregularities(
        &mut self,
        groups: &[NodeId],
    ) -> Result<()> {
        for &group in groups {
            match self.mol.tree.value(group).as_str() {
                "porphyrin" | "porphin" => self.porphyrin_hydrogen(group)?,
                value @ ("xanthate" | "xanthat" | "xanthic acid" | "xanthicacid") => {
                    self.check_xanthate(group, value)?
                }
                "adenosin" | "cytidin" | "guanosin" | "inosin" | "uridin" | "xanthosin" => {
                    self.deoxy_nucleoside(group)?
                }
                "imidazol" => self.imidazolium(group)?,
                _ => {}
            }
            self.set_joining_atom(group)?;
        }
        Ok(())
    }

    fn porphyrin_hydrogen(&mut self, group: NodeId) -> Result<()> {
        let tree = &self.mol.tree;
        let explicit = tree.parent(group).is_some_and(|parent| {
            tree.children(parent).iter().any(|&c| {
                matches!(tree.name(c), "indicatedHydrogen" | "hydro")
                    && matches!(tree.attr(c, "locant"), Some("21" | "22" | "23" | "24"))
            })
        });
        if !explicit {
            let frag = self.mol.group_frag(group)?;
            for locant in ["21", "23"] {
                let atom = self.mol.require_locant(frag, locant)?;
                self.mol.atom_mut(atom).spare_valency = false;
            }
        }
        Ok(())
    }

    fn check_xanthate(&self, group: NodeId, value: &str) -> Result<()> {
        let tree = &self.mol.tree;
        let mut rule = tree.parent(group);
        while let Some(r) = rule
            && tree.name(r) != "wordRule"
        {
            rule = tree.parent(r);
        }
        let rule = rule.ok_or_else(|| Error::new("Cannot find enclosing wordRule"))?;
        if tree.attr(rule, "wordRule") == Some("simple")
            && tree.descendants_named(rule, "substituent").is_empty()
        {
            return Err(Error::new(format!(
                "{value} describes a class of compounds rather than a particular compound"
            )));
        }
        Ok(())
    }

    /// `deoxyadenosine` means the 2' position.
    fn deoxy_nucleoside(&mut self, group: NodeId) -> Result<()> {
        let tree = &self.mol.tree;
        let Some(previous) = tree.previous_sibling(group) else {
            return Ok(());
        };
        if tree.name(previous) == "subtractivePrefix"
            && tree.attr(previous, "type") == Some("deoxy")
            && tree.attr(previous, "value") == Some("O")
            && tree.attr(previous, "locant").is_none()
            && tree
                .previous_token(previous)
                .is_none_or(|p| tree.name(p) != "subtractivePrefix")
        {
            let frag = self.mol.group_frag(group)?;
            self.apply_subtractive_prefix(frag, OXYGEN, "2'")?;
            self.mol.tree.detach(previous);
        }
        Ok(())
    }

    fn imidazolium(&mut self, group: NodeId) -> Result<()> {
        if let Some(next) = self.mol.tree.next_sibling(group)
            && self.mol.tree.name(next) == "suffix"
            && self.mol.tree.value(next) == "ium"
        {
            let frag = self.mol.group_frag(group)?;
            if let Some(atom) = self.mol.atom_by_locant(frag, "3") {
                self.mol
                    .tree
                    .add_attr(next, "defaultLocantID", atom.0.to_string());
            }
        }
        Ok(())
    }

    /// Chains such as ethylene are joined end to end.
    fn set_joining_atom(&mut self, group: NodeId) -> Result<()> {
        let tree = &self.mol.tree;
        if tree.attr(group, "usableAsAJoiner") != Some("yes")
            || tree.attr(group, "defaultInID").is_some()
            || tree.attr(group, "defaultInLocant").is_some()
        {
            return Ok(());
        }
        let frag = self.mol.group_frag(group)?;
        let length = self.mol.chain_length(frag);
        if length <= 1 {
            return Ok(());
        }
        let alkane = |g: NodeId| {
            tree.attr(g, "type") == Some("chain") && tree.attr(g, "subType") == Some("alkaneStem")
        };
        let mut parent = tree
            .parent(group)
            .ok_or_else(|| Error::new("Group without a parent"))?;
        // methylethyl makes more sense as prop-2-yl than as propyl.
        if alkane(group)
            && let Some(previous) = tree.previous_sibling(parent)
            && let &[previous_group] = &tree.children_named(previous, "group")[..]
            && alkane(previous_group)
        {
            let branching = tree
                .next_sibling_named(previous_group, "suffix")
                .and_then(|s| self.mol.group_frags.get(&s))
                .is_some_and(|&f| !self.mol.frag(f).out_atoms.is_empty());
            if !branching {
                return Ok(());
            }
        }
        while tree.name(parent) == "bracket" {
            parent = tree
                .parent(parent)
                .ok_or_else(|| Error::new("Bracket without a parent"))?;
        }
        if tree.name(parent) != "root" {
            self.mol
                .tree
                .add_attr(group, "defaultInID", length.to_string());
            self.mol.frag_mut(frag).default_in_atom =
                Some(self.mol.require_locant(frag, &length.to_string())?);
        }
        Ok(())
    }
}
