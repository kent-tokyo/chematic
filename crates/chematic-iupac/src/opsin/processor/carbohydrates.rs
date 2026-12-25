//! D/L prefixes and the ring forms of carbohydrates.

use super::super::Error;
use super::super::build_state::BuildState;
use super::super::chem::{AtomId, AtomParity, FragId, StereoGroup, StereoGroupType};
use super::super::tree::NodeId;

type Result<T> = std::result::Result<T, Error>;

const CARBON: u8 = 6;
const OXYGEN: u8 = 8;

/// Whether two neighbour orders with their parities describe the same
/// configuration.
pub(crate) fn same_configuration(
    a: [AtomId; 4],
    parity_a: i32,
    b: [AtomId; 4],
    parity_b: i32,
) -> bool {
    let odd = |refs: [AtomId; 4]| {
        let mut inversions = 0;
        for i in 0..4 {
            inversions += refs[i + 1..].iter().filter(|r| r.0 < refs[i].0).count();
        }
        inversions % 2 == 1
    };
    let flipped = parity_a.signum() * parity_b.signum() < 0;
    (odd(a) ^ flipped) == odd(b)
}

fn bug(message: &str) -> Error {
    Error::new(message)
}

/// A carbohydrate stem while the elements after it are acted on.
#[derive(Clone, Copy)]
struct Stem {
    group: NodeId,
    frag: FragId,
    /// The atom of the carbonyl group, which becomes the anomeric centre.
    carbonyl: AtomId,
    aldose: bool,
    cyclised: bool,
}

impl BuildState {
    fn atoms_with_parity(&self, frag: FragId) -> Vec<AtomId> {
        self.mol
            .frag(frag)
            .atoms
            .iter()
            .copied()
            .filter(|&a| self.mol.atom(a).parity.is_some())
            .collect()
    }

    fn set_stereo_group(&mut self, atom: AtomId, group: StereoGroup, invert: bool) {
        if let Some(parity) = self.mol.atom_mut(atom).parity.as_mut() {
            if invert {
                parity.parity = -parity.parity;
            }
            parity.group = group;
        }
    }

    fn invert_parity(&mut self, atom: AtomId) {
        if let Some(parity) = self.mol.atom_mut(atom).parity.as_mut() {
            parity.parity = -parity.parity;
        }
    }

    fn next_racemic_group(&mut self) -> StereoGroup {
        self.racemic_groups += 1;
        StereoGroup {
            kind: StereoGroupType::Racemic,
            number: self.racemic_groups,
        }
    }

    pub(crate) fn apply_dl_prefixes(&mut self, sub: NodeId) -> Result<()> {
        for stereo in self.mol.tree.children_named(sub, "stereoChemistry") {
            if self.mol.tree.attr(stereo, "type") != Some("dlStereochemistry") {
                continue;
            }
            let value = self
                .mol
                .tree
                .attr(stereo, "value")
                .unwrap_or_default()
                .to_string();
            let Some(mut target) = self.mol.tree.next_sibling(stereo) else {
                continue;
            };
            if self.mol.tree.attr(target, "type") == Some("opticalRotation") {
                let Some(next) = self.mol.tree.next_sibling(target) else {
                    continue;
                };
                target = next;
            }
            match self.mol.tree.attr(target, "type") {
                Some("aminoAcid") => {
                    if !self.apply_dl_to_amino_acid(target, &value)? {
                        continue;
                    }
                }
                Some("carbohydrate") => self.apply_dl_to_carbohydrate(target, &value)?,
                Some("carbohydrateConfigurationalPrefix") => {
                    self.apply_dl_to_configurational_prefix(target, &value)?
                }
                _ => continue,
            }
            self.mol.tree.detach(stereo);
        }
        Ok(())
    }

    fn natural_is_opposite(&self, group: NodeId) -> bool {
        self.mol.tree.attr(group, "naturalEntIsOpposite") == Some("yes")
    }

    pub(crate) fn apply_dl_to_amino_acid(&mut self, group: NodeId, value: &str) -> Result<bool> {
        let atoms = self.atoms_with_parity(self.mol.group_frag(group)?);
        if atoms.is_empty() {
            return Ok(false);
        }
        if value == "dl" {
            let stereo_group = self.next_racemic_group();
            for atom in atoms {
                self.set_stereo_group(atom, stereo_group, false);
            }
            return Ok(true);
        }
        let invert = match value {
            "l" | "ls" => false,
            "d" | "ds" => true,
            _ => return Err(bug("Unexpected D/L value before amino acid")),
        };
        if invert != self.natural_is_opposite(group) {
            for atom in atoms {
                self.invert_parity(atom);
            }
        }
        Ok(true)
    }

    pub(crate) fn apply_dl_to_carbohydrate(&mut self, group: NodeId, value: &str) -> Result<()> {
        let atoms = self.atoms_with_parity(self.mol.group_frag(group)?);
        if atoms.is_empty() {
            return Err(Error::new(format!(
                "D/L stereochemistry :{value} found before achiral carbohydrate"
            )));
        }
        let (mut invert, stereo_group) = match value {
            "dl" => (false, self.next_racemic_group()),
            "d" | "dg" => (false, StereoGroup::default()),
            "l" | "lg" => (true, StereoGroup::default()),
            _ => return Err(bug("Unexpected D/L value before carbohydrate")),
        };
        if self.natural_is_opposite(group) {
            invert = !invert;
        }
        if invert || stereo_group.kind != StereoGroupType::Absolute {
            for atom in atoms {
                self.set_stereo_group(atom, stereo_group, invert);
            }
        }
        Ok(())
    }

    pub(crate) fn apply_dl_to_configurational_prefix(
        &mut self,
        element: NodeId,
        value: &str,
    ) -> Result<()> {
        let current = self
            .mol
            .tree
            .attr(element, "value")
            .unwrap_or_default()
            .to_string();
        let changed = match value {
            "d" | "dg" => return Ok(()),
            "l" | "lg" => current
                .split('/')
                .map(|v| match v {
                    "r" => Ok("l"),
                    "l" => Ok("r"),
                    _ => Err(bug("Invalid carbohydrate prefix value")),
                })
                .collect::<Result<Vec<_>>>()?
                .join("/"),
            "dl" => {
                let count = current.trim_end_matches('/').split('/').count();
                vec!["?"; count].join("/")
            }
            _ => return Err(bug("Unexpected D/L value before carbohydrate prefix")),
        };
        self.mol.tree.set_attr(element, "value", changed);
        Ok(())
    }

    /// The atom at the place `suffixAppliesTo` gives.
    fn applies_to_atom(&self, frag: FragId, offset: &str) -> Result<AtomId> {
        let first = self.mol.first_atom(frag)?;
        offset
            .parse::<u32>()
            .ok()
            .and_then(|n| first.0.checked_add(n)?.checked_sub(1))
            .map(AtomId)
            .filter(|a| self.mol.frag(frag).atoms.contains(a))
            .ok_or_else(|| Error::new(format!("{offset} did not point to an atom")))
    }

    fn first_locant(&self, atom: AtomId) -> Result<String> {
        self.mol
            .atom(atom)
            .locants()
            .first()
            .cloned()
            .ok_or_else(|| bug("Carbohydrate atom without a locant"))
    }

    fn value_of(&self, element: NodeId) -> String {
        self.mol
            .tree
            .attr(element, "value")
            .unwrap_or_default()
            .to_string()
    }

    fn parent_word_rule(&self, element: NodeId) -> Option<&str> {
        let tree = &self.mol.tree;
        let mut parent = tree.parent(element);
        while let Some(p) = parent {
            if tree.name(p) == "wordRule" {
                return tree.attr(p, "wordRule");
            }
            parent = tree.parent(p);
        }
        None
    }

    pub(crate) fn process_carbohydrates(&mut self, sub: NodeId) -> Result<()> {
        for group in self.mol.tree.children_named(sub, "group") {
            if self.mol.tree.attr(group, "type") != Some("carbohydrate") {
                continue;
            }
            let frag = self.mol.group_frag(group)?;
            let subtype = self
                .mol
                .tree
                .attr(group, "subType")
                .unwrap_or_default()
                .to_string();
            let applies_to = self
                .mol
                .tree
                .attr(group, "suffixAppliesTo")
                .map(str::to_string);
            let aldose = match subtype.as_str() {
                "carbohydrateStemKetose" => false,
                "carbohydrateStemAldose" | "systematicCarbohydrateStemAldose" => true,
                _ => {
                    self.configure_non_stem(group, frag, &subtype, applies_to)?;
                    continue;
                }
            };
            let offset = applies_to.ok_or_else(|| bug("Missing suffixAppliesTo"))?;
            let carbonyl = self.applies_to_atom(frag, &offset)?;
            self.mol.tree.remove_attr(group, "suffixAppliesTo");
            let mut state = Stem {
                group,
                frag,
                carbonyl,
                aldose,
                cyclised: false,
            };
            let mut next = self.mol.tree.next_sibling(group);
            while let Some(element) = next {
                next = self.mol.tree.next_sibling(element);
                match self.mol.tree.name(element) {
                    "suffix" => {
                        self.carbohydrate_suffix(sub, element, &subtype, &mut state)?;
                    }
                    "carbohydrateRingSize" => {
                        if state.cyclised {
                            return Err(bug("Carbohydrate cyclised twice"));
                        }
                        self.cyclise(group, element, state.carbonyl)?;
                        self.mol.tree.detach(element);
                        state.cyclised = true;
                    }
                    "locant" | "multiplier" | "unsaturator" | "colonOrSemiColonDelimitedLocant" => {
                    }
                    _ => break,
                }
            }
            if !state.cyclised {
                self.cyclise_if_implied(group, state.carbonyl)?;
            }
        }
        Ok(())
    }
    /// Acts on one suffix of a carbohydrate stem.
    fn carbohydrate_suffix(
        &mut self,
        sub: NodeId,
        element: NodeId,
        subtype: &str,
        state: &mut Stem,
    ) -> Result<()> {
        let Stem { group, frag, .. } = *state;
        let value = self.value_of(element);
        if matches!(value.as_str(), "dialdose" | "aric acid" | "arate") {
            if !state.aldose {
                return Err(Error::new(format!("{value} may only be used with aldoses")));
            }
            if state.cyclised {
                return Err(Error::new(format!(
                    "{value} not expected after carbohydrate cycliser"
                )));
            }
            self.aldose_di_suffix(&value, group, state.carbonyl)?;
            self.mol.tree.detach(element);
        } else if value.starts_with("uron") {
            let length = self.mol.chain_length(frag).to_string();
            self.mol.tree.add_attr(element, "locant", length);
        } else if !state.cyclised && matches!(value.as_str(), "ulose" | "osulose") {
            if value == "ulose" {
                state.aldose = false;
                if subtype == "systematicCarbohydrateStemAldose" {
                    self.mol
                        .tree
                        .set_attr(group, "subType", "systematicCarbohydrateStemKetose");
                }
            }
            state.carbonyl = self.ulose_suffix(group, element, state.carbonyl)?;
            self.mol.tree.detach(element);
        } else if matches!(value.as_str(), "itol" | "yl" | "glycoside") {
            let locant = self.first_locant(state.carbonyl)?;
            self.mol.tree.add_attr(element, "locant", locant);
            if value == "glycoside" && self.parent_word_rule(sub) == Some("simple") {
                return Err(Error::new(
                    "A glycoside requires a space-separated substituent",
                ));
            }
        }
        Ok(())
    }
    /// A carbohydrate group that is complete but for its anomeric centre.
    fn configure_non_stem(
        &mut self,
        group: NodeId,
        frag: FragId,
        subtype: &str,
        applies_to: Option<String>,
    ) -> Result<()> {
        if let Some(offset) = applies_to {
            let anomeric = self.applies_to_atom(frag, &offset)?;
            if subtype == "apioFuranose" {
                if let Some(next) = self.mol.tree.next_sibling(group)
                    && self.mol.tree.name(next) == "suffix"
                {
                    self.mol
                        .tree
                        .add_attr(next, "locantID", anomeric.0.to_string());
                }
            } else {
                self.apply_alpha_beta(group, anomeric)?;
            }
            self.mol.tree.remove_attr(group, "suffixAppliesTo");
        }
        Ok(())
    }

    fn cyclise_if_implied(&mut self, group: NodeId, carbonyl: AtomId) -> Result<()> {
        let tree = &self.mol.tree;
        let is_yl = |n: NodeId| tree.name(n) == "suffix" && tree.attr(n, "value") == Some("yl");
        let mut cyclise = false;
        if let Some(next) = tree.next_sibling(group)
            && tree.name(next) == "suffix"
        {
            cyclise = is_yl(next) || tree.next_sibling(next).is_some_and(is_yl);
        }
        if !cyclise
            && let Some(locant) = tree.previous_sibling_ignoring(group, &["stereoChemistry"])
            && tree.name(locant) == "locant"
        {
            cyclise = matches!(
                tree.value(locant).as_str(),
                "alpha" | "beta" | "alpha,beta" | "beta,alpha"
            );
        }
        if !cyclise {
            return Ok(());
        }
        let stem = tree.value(group);
        let frag = self.mol.group_frag(group)?;
        let six = self.mol.atom_by_locant(frag, "5").is_some() && stem != "rib" && stem != "fruct";
        let size = self.mol.tree.create("carbohydrateRingSize", "");
        self.mol
            .tree
            .set_attr(size, "value", if six { "6" } else { "5" });
        self.mol.tree.insert_after(group, size);
        self.cyclise(group, size, carbonyl)?;
        self.mol.tree.detach(size);
        Ok(())
    }

    /// The first terminal oxygen bonded with the given order.
    fn oxygen_bond(&self, atom: AtomId, order: i32) -> Option<super::super::chem::BondId> {
        self.mol.atom(atom).bonds.iter().copied().find(|&b| {
            let bond = self.mol.bond(b);
            let other = self.mol.atom(bond.other(atom));
            bond.order == order
                && other.element == OXYGEN
                && other.charge == 0
                && other.bonds.len() == 1
        })
    }

    /// Make the ketones a `ulose` suffix asks for, returning the carbonyl.
    fn ulose_suffix(
        &mut self,
        group: NodeId,
        suffix: NodeId,
        mut carbonyl: AtomId,
    ) -> Result<AtomId> {
        let tree = &self.mol.tree;
        let previous = tree
            .previous_sibling(suffix)
            .ok_or_else(|| bug("Nothing before ulose suffix"))?;
        let mut locants: Vec<String> = Vec::new();
        if tree.name(previous) == "multiplier" {
            let count: usize = tree
                .attr(previous, "value")
                .and_then(|v| v.parse().ok())
                .filter(|&n| n <= 100)
                .ok_or_else(|| bug("Malformed multiplier"))?;
            match tree.previous_sibling(previous) {
                Some(locant) if tree.name(locant) == "locant" => {
                    locants = tree.value(locant).split(',').map(str::to_string).collect();
                    if locants.len() != count {
                        return Err(bug("Mismatch between locant and multiplier counts"));
                    }
                    self.mol.tree.detach(locant);
                }
                _ => locants.extend((0..count).map(|i| (i + 2).to_string())),
            }
            self.mol.tree.detach(previous);
        } else {
            let locant = if tree.name(previous) == "locant" {
                Some(previous)
            } else {
                tree.previous_sibling(group)
            };
            match locant {
                Some(locant) if tree.name(locant) == "locant" => {
                    let value = tree.value(locant);
                    if value.contains(',') {
                        return Err(Error::new(format!(
                            "Incorrect number of locants for ul suffix: {value}"
                        )));
                    }
                    locants.push(value);
                    self.mol.tree.detach(locant);
                }
                _ => locants.push("2".into()),
            }
        }
        let frag = self.mol.group_frag(group)?;
        if self.value_of(suffix) == "ulose" {
            // Aldose to ketose.
            let bond = self
                .oxygen_bond(carbonyl, 2)
                .ok_or_else(|| bug("Unable to convert aldose to ketose"))?;
            self.mol.bond_mut(bond).order = 1;
            let first = locants.first().ok_or_else(|| bug("No ketone locant"))?;
            carbonyl = self.mol.require_locant(frag, first)?;
        }
        for locant in &locants {
            let atom = self.mol.require_locant(frag, locant)?;
            let bond = self.oxygen_bond(atom, 1).ok_or_else(|| {
                Error::new(format!("Failed to find hydroxy group at position:{locant}"))
            })?;
            self.mol.bond_mut(bond).order = 2;
            self.mol.atom_mut(atom).parity = None;
        }
        Ok(carbonyl)
    }

    fn cyclise(&mut self, group: NodeId, ring_size: NodeId, carbonyl: AtomId) -> Result<()> {
        let frag = self.mol.group_frag(group)?;
        let size: i64 = self
            .value_of(ring_size)
            .parse()
            .map_err(|_| bug("Malformed ring size"))?;
        let previous = self
            .mol
            .tree
            .previous_sibling(ring_size)
            .ok_or_else(|| bug("Nothing before ring size"))?;
        let mut carbon = carbonyl;
        let mut partner = None;
        if self.mol.tree.name(previous) == "locant" {
            let value = self.mol.tree.value(previous);
            let locants: Vec<&str> = value.split(',').collect();
            let [first, second] = locants[..] else {
                return Err(Error::new(format!(
                    "Expected 2 locants in front of sugar ring size specifier but found: {value}"
                )));
            };
            let (Ok(a), Ok(b)) = (first.parse::<i32>(), second.parse::<i32>()) else {
                return Err(Error::new(format!(
                    "Locants for ring should be numeric but were: {value}"
                )));
            };
            if i64::from(a.abs_diff(b)) != size - 2 {
                return Err(bug(
                    "Mismatch between ring size and ring size specified by locants",
                ));
            }
            carbon = self.mol.require_locant(frag, first)?;
            partner = Some(self.mol.require_locant(frag, &format!("O{second}"))?);
            self.mol.tree.detach(previous);
        }
        let double = self
            .mol
            .atom(carbon)
            .bonds
            .iter()
            .copied()
            .find(|&b| self.mol.bond(b).order == 2);
        if let Some(bond) = double {
            self.mol.bond_mut(bond).order = 1;
        }
        let number: i64 = self
            .first_locant(carbon)?
            .parse()
            .map_err(|_| bug("Could not determine locant of carbonyl carbon"))?;
        let partner = match partner {
            Some(atom) => atom,
            None => self
                .mol
                .atom_by_locant(frag, &format!("O{}", number + size - 2))
                .ok_or_else(|| {
                    Error::new(format!(
                        "Carbohydrate was not an inappropriate length to form a ring of size: \
                         {size}"
                    ))
                })?,
        };
        self.mol.create_bond(carbon, partner, 1)?;
        self.mol.assign_cycles(frag)?;
        self.apply_alpha_beta(group, carbon)
    }

    fn apply_alpha_beta(&mut self, group: NodeId, anomeric: AtomId) -> Result<()> {
        let frag = self.mol.group_frag(group)?;
        let tree = &self.mol.tree;
        if let Some(locant) = tree.previous_sibling_ignoring(group, &["stereoChemistry"])
            && tree.name(locant) == "locant"
        {
            let after = tree.next_sibling(locant);
            // The stereocentre with the highest numbered locant.
            let reference = self
                .atoms_with_parity(frag)
                .into_iter()
                .filter_map(|a| {
                    let number: i32 = self.mol.atom(a).locants().first()?.parse().ok()?;
                    Some((number, a))
                })
                .reduce(|best, next| if next.0 > best.0 { next } else { best })
                .ok_or_else(|| bug("Unable to determine anomeric reference atom"))?
                .1;
            self.apply_anomer(locant, anomeric, reference)?;
            let systematic = matches!(
                self.mol.tree.attr(group, "subType"),
                Some("systematicCarbohydrateStemAldose" | "systematicCarbohydrateStemKetose")
            );
            if systematic && self.mol.atom(anomeric).parity.is_some() {
                let prefix = after.ok_or_else(|| bug("Missing stereo prefix"))?;
                // r if D, l if L.
                if self.value_of(prefix).ends_with('l') {
                    self.invert_parity(anomeric);
                }
            }
        }
        self.mol.atom_mut(anomeric).is_anomeric = true;
        Ok(())
    }

    fn apply_anomer(&mut self, locant: NodeId, anomeric: AtomId, reference: AtomId) -> Result<()> {
        match self.mol.tree.value(locant).as_str() {
            value @ ("alpha" | "beta") => {
                let alpha = value == "alpha";
                let refs = self.reference_refs(reference)?;
                let parity = self
                    .mol
                    .atom(reference)
                    .parity
                    .ok_or_else(|| bug("Reference atom without parity"))?;
                let [Some(a), Some(b), Some(c), Some(d)] = parity.refs else {
                    return Err(bug("Incomplete parity"));
                };
                let flip = same_configuration(refs, 1, [a, b, c, d], parity.parity);
                let refs = self.anomeric_refs(anomeric)?;
                self.mol.atom_mut(anomeric).parity = Some(AtomParity {
                    refs: refs.map(Some),
                    parity: if flip == alpha { 1 } else { -1 },
                    group: StereoGroup::default(),
                });
                self.mol.tree.detach(locant);
            }
            "alpha,beta" | "beta,alpha" => self.mol.tree.detach(locant),
            _ => {}
        }
        Ok(())
    }

    fn reference_refs(&self, atom: AtomId) -> Result<[AtomId; 4]> {
        let neighbours = self.mol.neighbours(atom);
        if neighbours.len() != 3 {
            return Err(bug("Unexpected neighbours of anomeric reference atom"));
        }
        let number: i64 = self
            .first_locant(atom)?
            .parse()
            .map_err(|_| bug("Non numeric reference locant"))?;
        let lower = (number - 1).to_string();
        let mut refs = [None, None, None, Some(AtomId::HYDROGEN)];
        for n in neighbours {
            match self.mol.atom(n).element {
                OXYGEN => refs[0] = Some(n),
                CARBON if self.first_locant(n)? == lower => refs[1] = Some(n),
                CARBON => refs[2] = Some(n),
                _ => return Err(bug("Unexpected element by anomeric reference atom")),
            }
        }
        complete(refs)
    }

    fn anomeric_refs(&self, atom: AtomId) -> Result<[AtomId; 4]> {
        let neighbours = self.mol.neighbours(atom);
        let mut refs = [None; 4];
        match neighbours.len() {
            3 | 4 => {}
            2 if self.mol.atom(atom).out_valency == 1 => refs[1] = Some(AtomId::DEOXY_HYDROGEN),
            _ => return Err(bug("Unexpected neighbours of anomeric atom")),
        }
        for n in neighbours {
            match self.mol.atom(n).element {
                CARBON if self.mol.atom(n).in_cycle => refs[0] = Some(n),
                CARBON => refs[3] = Some(n),
                OXYGEN => match self.mol.incoming_valency(n) {
                    1 => refs[1] = Some(n),
                    2 => refs[2] = Some(n),
                    _ => return Err(bug("Unexpected valency on oxygen in carbohydrate")),
                },
                _ => return Err(bug("Unexpected element by anomeric atom")),
            }
        }
        refs[3] = refs[3].or(Some(AtomId::HYDROGEN));
        complete(refs)
    }

    /// `aric acid`, `arate` and `dialdose` change both ends of the chain.
    fn aldose_di_suffix(&mut self, value: &str, group: NodeId, aldehyde: AtomId) -> Result<()> {
        let frag = self.mol.group_frag(group)?;
        let length = self.mol.chain_length(frag).to_string();
        let alcohol = self.mol.require_locant(frag, &length)?;
        self.mol.remove_terminal_oxygen(alcohol, 1)?;
        self.add_oxygen(group, frag, alcohol, 2, false)?;
        if value != "dialdose" {
            let charged = value == "arate";
            for end in [alcohol, aldehyde] {
                let hydroxy = self.add_oxygen(group, frag, end, 1, charged)?;
                self.mol.frag_mut(frag).functional_atoms.push(hydroxy);
            }
        }
        Ok(())
    }

    fn add_oxygen(
        &mut self,
        group: NodeId,
        frag: FragId,
        to: AtomId,
        order: i32,
        charged: bool,
    ) -> Result<AtomId> {
        let added = self.mol.build_smiles("O", group, "none")?;
        let oxygen = self.mol.first_atom(added)?;
        if charged {
            let atom = self.mol.atom_mut(oxygen);
            atom.charge -= 1;
            atom.protons -= 1;
        }
        self.mol
            .incorporate_bonded(added, oxygen, frag, to, order)?;
        Ok(oxygen)
    }
}

fn complete(refs: [Option<AtomId>; 4]) -> Result<[AtomId; 4]> {
    match refs {
        [Some(a), Some(b), Some(c), Some(d)] => Ok([a, b, c, d]),
        _ => Err(bug("Unable to assign carbohydrate stereochemistry")),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn swapping_two_neighbours_inverts() {
        let a = [AtomId(1), AtomId(2), AtomId(3), AtomId(4)];
        let b = [AtomId(2), AtomId(1), AtomId(3), AtomId(4)];
        assert!(same_configuration(a, 1, a, 1));
        assert!(!same_configuration(a, 1, b, 1));
        assert!(same_configuration(a, 1, b, -1));
    }
}
