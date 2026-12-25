//! `StereochemistryHandler`: the descriptors of the name applied to the
//! atoms and bonds that can carry them.

use std::collections::{HashMap, HashSet};

use super::analyser::Analyser;
use super::cip_neighbours;
use super::{CARBON, HYDROGEN, NITROGEN, OXYGEN};
use crate::opsin::Error;
use crate::opsin::build_state::{BuildState, WarningKind};
use crate::opsin::builder::{Result, missing};
use crate::opsin::chem::{
    AtomId, AtomParity, BondId, BondStereo, BondStereoValue, FragId, StereoGroup, StereoGroupType,
};
use crate::opsin::tree::NodeId;

/// A descriptor that fits nothing may still be tried another way; other
/// failures end the reading.
enum Failure {
    Unmatched(Error),
    Broken(Error),
}

impl From<Error> for Failure {
    fn from(error: Error) -> Self {
        Failure::Broken(error)
    }
}

type Applied<T = ()> = std::result::Result<T, Failure>;

fn unmatched(message: impl Into<String>) -> Failure {
    Failure::Unmatched(Error::new(message.into()))
}

fn broken(message: impl Into<String>) -> Failure {
    Failure::Broken(Error::new(message.into()))
}

#[derive(Clone)]
struct Descriptor {
    element: NodeId,
    kind: String,
    value: String,
    locant: Option<String>,
    group: Option<String>,
}

struct Handler<'a> {
    state: &'a mut BuildState,
    centres: HashSet<AtomId>,
    bonds: HashSet<BondId>,
    axes: HashSet<BondId>,
    free_centres: HashSet<AtomId>,
    free_bonds: HashSet<BondId>,
    free_axes: HashSet<BondId>,
    ring_pairs: HashSet<(AtomId, AtomId)>,
}

impl BuildState {
    /// `StructureBuilder.processStereochemistry`.
    pub(in crate::opsin) fn process_stereochemistry(&mut self, unified: FragId) -> Result<()> {
        let mut elements = Vec::new();
        self.stereo_elements(NodeId::ROOT, &mut elements);
        let atoms: Vec<AtomId> = self
            .mol
            .frag(unified)
            .atoms
            .iter()
            .copied()
            .filter(|&a| self.mol.atom(a).parity.is_some())
            .collect();
        let bonds: Vec<BondId> = self
            .mol
            .frag(unified)
            .bonds
            .iter()
            .copied()
            .filter(|&b| self.mol.bond(b).has_cis_trans())
            .collect();
        if elements.is_empty() && atoms.is_empty() && bonds.is_empty() {
            return Ok(());
        }
        let analyser = Analyser::new(&self.mol, unified);
        let centres = analyser.stereo_centres();
        let mut double_bonds = analyser.stereo_bonds();
        double_bonds.retain(|&b| self.mol.not_in_small_ring(b));
        let mut axes = analyser.axial_bonds();
        axes.retain(|&b| self.mol.not_in_small_ring(b));
        let mut handler = Handler {
            state: self,
            free_centres: centres.clone(),
            free_bonds: double_bonds.clone(),
            free_axes: axes.clone(),
            centres,
            bonds: double_bonds,
            axes,
            ring_pairs: HashSet::new(),
        };
        handler.apply_all(&elements)?;
        // Configurations from SMILES that turned out not to be stereogenic.
        for atom in atoms {
            if !handler.centres.contains(&atom) {
                handler.state.mol.atom_mut(atom).parity = None;
            }
        }
        for bond in bonds {
            if !handler.bonds.contains(&bond) {
                handler.state.mol.bond_mut(bond).stereo = None;
            }
        }
        Ok(())
    }

    /// The deepest first, and the later of two siblings first.
    fn stereo_elements(&self, parent: NodeId, found: &mut Vec<NodeId>) {
        let tree = &self.mol.tree;
        let mut here = Vec::new();
        for &child in tree.children(parent).iter().rev() {
            if tree.name(child) == "stereoChemistry" {
                here.push(child);
            } else {
                self.stereo_elements(child, found);
            }
        }
        found.extend(here.into_iter().rev());
    }
}

impl Handler<'_> {
    fn apply_all(&mut self, elements: &[NodeId]) -> Result<()> {
        let (mut located, mut unlocated) = (Vec::new(), Vec::new());
        let (mut carbohydrate, mut global) = (Vec::new(), Vec::new());
        for &element in elements {
            let tree = &self.state.mol.tree;
            let attr = |name: &str| tree.attr(element, name).map(str::to_string);
            let descriptor = Descriptor {
                element,
                kind: attr("type").unwrap_or_default(),
                value: attr("value").unwrap_or_default(),
                locant: attr("locant"),
                group: attr("stereoGroup"),
            };
            if descriptor.locant.is_some() {
                located.push(descriptor);
            } else {
                match descriptor.kind.as_str() {
                    "carbohydrateConfigurationalPrefix" => carbohydrate.push(descriptor),
                    "RAC" | "REL" => global.push(descriptor),
                    _ => unlocated.push(descriptor),
                }
            }
        }
        for descriptor in &located {
            self.apply_or_ignore(descriptor)?;
        }
        if !carbohydrate.is_empty() {
            self.carbohydrate_prefixes(&carbohydrate)?;
        }
        for descriptor in &unlocated {
            self.apply_or_ignore(descriptor)?;
        }
        if global.len() > 1 {
            let message = "More than one global indicator of rac- or rel- was specified";
            if !self.state.lenient_stereo {
                return Err(Error::new(message));
            }
            self.state
                .warn(WarningKind::StereochemistryIgnored, message);
        }
        for descriptor in &global {
            self.apply_or_ignore(descriptor)?;
        }
        Ok(())
    }

    fn apply_or_ignore(&mut self, d: &Descriptor) -> Result<()> {
        match self.apply(d) {
            Err(Failure::Unmatched(error)) if self.state.lenient_stereo => {
                self.state
                    .warn(WarningKind::StereochemistryIgnored, error.to_string());
                Ok(())
            }
            other => other.map_err(into_error),
        }
    }

    fn apply(&mut self, d: &Descriptor) -> Applied {
        match d.kind.as_str() {
            "RorS" => self.centre(d),
            "EorZ" => self.double_bond(d),
            "cisOrTrans" => {
                if self.cis_trans_on_ring(d, false)? {
                    return Ok(());
                }
                match self.double_bond(d) {
                    Err(Failure::Unmatched(error)) => {
                        if self.cis_trans_on_ring(d, true)? {
                            Ok(())
                        } else {
                            Err(Failure::Unmatched(error))
                        }
                    }
                    other => other,
                }
            }
            "alphaOrBeta" => self.alpha_beta(d),
            "dlStereochemistry" => self.dl(d),
            "RAC" => self.global_group(d, StereoGroupType::Racemic),
            "REL" => self.global_group(d, StereoGroupType::Relative),
            "endoExoSynAnti" | "relativeCisTrans" => Err(unmatched(format!(
                "{} stereochemistry is not currently interpretable",
                d.kind
            ))),
            "axial" => {
                if self.axial(d)? {
                    Ok(())
                } else {
                    Err(unmatched(format!(
                        "Could not find the bond that {} appeared to be referring to",
                        d.value
                    )))
                }
            }
            "opticalRotation" => {
                let text = self.state.mol.tree.value(d.element);
                self.state.warn(
                    WarningKind::StereochemistryIgnored,
                    format!(
                        "Optical rotation cannot be used to assign stereochemistry. \
                         This term was ignored: {text}"
                    ),
                );
                Ok(())
            }
            _ => Err(broken(format!(
                "Unexpected stereochemistry type: {}",
                d.kind
            ))),
        }
    }

    // ------------------------------------------------------------ scope

    fn parent_of(&self, element: NodeId) -> Applied<NodeId> {
        Ok(self.state.mol.tree.parent(element).ok_or_else(missing)?)
    }

    fn group_frags_under(&self, element: NodeId) -> Applied<Vec<FragId>> {
        let groups = self.state.mol.tree.descendants_named(element, "group");
        let mut frags = Vec::with_capacity(groups.len());
        for &group in groups.iter().rev() {
            frags.push(self.state.mol.group_frag(group)?);
        }
        Ok(frags)
    }

    /// Fragments a descriptor in `parent` may refer to, the likeliest first.
    fn candidates(&self, parent: NodeId) -> Applied<Vec<FragId>> {
        let mut frags = self.state.alternative_fragments(parent)?;
        frags.extend(self.group_frags_under(parent)?);
        Ok(frags)
    }

    /// Fragments of the following words, when `parent` opens its word.
    fn later_words(&self, parent: NodeId) -> Applied<Vec<FragId>> {
        let tree = &self.state.mol.tree;
        let Some(word) = tree.parent(parent) else {
            return Ok(Vec::new());
        };
        if tree.name(word) != "word" || tree.children(word).first() != Some(&parent) {
            return Ok(Vec::new());
        }
        let mut frags = Vec::new();
        let mut current = word;
        while let Some(next) = tree.next_sibling_named(current, "word") {
            frags.extend(self.group_frags_under(next)?);
            current = next;
        }
        Ok(frags)
    }

    // ------------------------------------------------------------ R and S

    fn set_parity(&mut self, atom: AtomId, refs: [AtomId; 4], parity: i32) {
        self.state.mol.atom_mut(atom).parity = Some(AtomParity {
            refs: refs.map(Some),
            parity,
            group: StereoGroup::default(),
        });
    }

    fn set_group(&mut self, atom: AtomId, group: StereoGroup) {
        if let Some(parity) = self.state.mol.atom_mut(atom).parity.as_mut() {
            parity.group = group;
        }
    }

    fn apply_r_or_s(&mut self, atom: AtomId, value: &str) -> Applied {
        let mut order = cip_neighbours(&self.state.mol, atom, None).map_err(Failure::Unmatched)?;
        if order.len() == 3 {
            // The lone pair, lowest, stands as the atom itself.
            order.insert(0, atom);
        }
        let [a, b, c, d] = order[..] else {
            return Err(broken("Only tetrahedral chirality is currently supported"));
        };
        let parity = match value {
            "R" => -1,
            "S" => 1,
            _ => return Err(broken(format!("Unexpected stereochemistry type: {value}"))),
        };
        self.set_parity(atom, [d, a, b, c], parity);
        Ok(())
    }

    fn centre_in(&mut self, frag: FragId, d: &Descriptor) -> Applied<bool> {
        let atom = match &d.locant {
            None => self
                .state
                .mol
                .frag(frag)
                .atoms
                .iter()
                .copied()
                .find(|a| self.free_centres.contains(a)),
            Some(locant) => self
                .state
                .mol
                .atom_by_locant(frag, locant)
                .filter(|a| self.free_centres.contains(a)),
        };
        let Some(atom) = atom else {
            return Ok(false);
        };
        self.apply_r_or_s(atom, &d.value)?;
        let kind = match d.group.as_deref() {
            Some("Rac") => StereoGroupType::Racemic,
            Some("Rel") => StereoGroupType::Relative,
            _ => StereoGroupType::Absolute,
        };
        self.set_group(atom, StereoGroup { kind, number: 0 });
        self.free_centres.remove(&atom);
        Ok(true)
    }

    fn centre(&mut self, d: &Descriptor) -> Applied {
        let parent = self.parent_of(d.element)?;
        let mut frags = self.candidates(parent)?;
        frags.extend(self.later_words(parent)?);
        for frag in frags {
            if self.centre_in(frag, d)? {
                return Ok(());
            }
        }
        if self.axial(d)? {
            return Ok(());
        }
        Err(unmatched(format!(
            "Could not find the atom that {}{} appeared to be referring to",
            d.locant.as_deref().unwrap_or(""),
            d.value
        )))
    }

    fn global_group(&mut self, d: &Descriptor, kind: StereoGroupType) -> Applied {
        let tree = &self.state.mol.tree;
        let mut word = tree.parent(d.element);
        while let Some(w) = word
            && tree.name(w) != "word"
        {
            word = tree.parent(w);
        }
        let Some(word) = word else {
            return Ok(());
        };
        let parent = self.parent_of(d.element)?;
        let mut frags = self.candidates(parent)?;
        let tree = &self.state.mol.tree;
        let mut current = word;
        while let Some(next) = tree.next_sibling_named(current, "word") {
            frags.extend(self.group_frags_under(next)?);
            current = next;
        }
        let (mut undefined, mut defined) = (Vec::new(), Vec::new());
        for &frag in &frags {
            for &atom in &self.state.mol.frag(frag).atoms {
                if self.state.mol.atom(atom).parity.is_some() {
                    defined.push(atom);
                } else if self.free_centres.contains(&atom) {
                    undefined.push(atom);
                }
            }
        }
        if !self.axes.is_empty() {
            let mol = &self.state.mol;
            let atropisomer = frags.iter().any(|&f| {
                mol.frag(f).atoms.iter().any(|&a| {
                    mol.atom(a).bonds.iter().any(|&b| {
                        mol.bond(b).stereo.is_some_and(|s| {
                            matches!(s.value, BondStereoValue::Right | BondStereoValue::Left)
                        })
                    })
                })
            });
            if atropisomer {
                return Err(unmatched(
                    "Racemic or relative axial stereochemistry is not currently supported",
                ));
            }
        }
        let group = StereoGroup { kind, number: 0 };
        match undefined.as_slice() {
            [] => {
                for atom in defined {
                    self.set_group(atom, group);
                }
            }
            &[atom] => match self.apply_r_or_s(atom, "R") {
                Ok(()) => {
                    self.set_group(atom, group);
                    self.free_centres.remove(&atom);
                }
                Err(Failure::Unmatched(error)) => self.state.warn(
                    WarningKind::StereochemistryIgnored,
                    format!("Could not set rac- or rel- stereochemistry: {error}"),
                ),
                Err(other) => return Err(other),
            },
            _ => self.state.warn(
                WarningKind::StereochemistryIgnored,
                "More than one undefined stereocenter for rac- or rel- mixture",
            ),
        }
        Ok(())
    }

    // ------------------------------------------------------------ E and Z

    fn apply_e_or_z(&mut self, bond: BondId, value: &str) -> Applied {
        let (from, to) = {
            let b = self.state.mol.bond(bond);
            (b.from, b.to)
        };
        let highest = |atom: AtomId, other: AtomId| -> Applied<AtomId> {
            cip_neighbours(&self.state.mol, atom, Some(other))
                .map_err(Failure::Unmatched)?
                .last()
                .copied()
                .ok_or_else(|| broken("Double bond without substituents"))
        };
        let refs = [highest(from, to)?, from, to, highest(to, from)?];
        let value = match value {
            "E" => Some(BondStereoValue::Trans),
            "Z" => Some(BondStereoValue::Cis),
            "EZ" => None,
            _ => return Err(broken(format!("Unexpected stereochemistry type: {value}"))),
        };
        self.state.mol.bond_mut(bond).stereo = value.map(|value| BondStereo { refs, value });
        Ok(())
    }

    /// Both ends carry a hydrogen, so cis and trans are well defined.
    fn cis_trans_unambiguous(&self, bond: BondId) -> bool {
        let mol = &self.state.mol;
        let b = mol.bond(bond);
        [b.from, b.to].into_iter().all(|end| {
            mol.neighbours(end)
                .iter()
                .any(|&n| mol.atom(n).element == HYDROGEN)
        })
    }

    /// Bonds between fragments, those starting in `frag` first.
    fn inter_bonds(&self, frag: FragId) -> Vec<BondId> {
        let mol = &self.state.mol;
        let mut sorted = Vec::new();
        for &b in mol.frag(frag).inter_bonds.iter().flatten() {
            if mol.atom(mol.bond(b).from).frag == frag {
                sorted.insert(0, b);
            } else {
                sorted.push(b);
            }
        }
        sorted
    }

    /// The first bond of `frag` named by the locant, or by none, that
    /// `wanted` accepts. A locant such as `2(3)` names both ends.
    fn bond_in(
        &self,
        frag: FragId,
        locant: Option<&str>,
        wanted: impl Fn(&Self, BondId) -> bool,
    ) -> Option<BondId> {
        let mol = &self.state.mol;
        let Some(locant) = locant else {
            return mol
                .frag(frag)
                .bonds
                .iter()
                .copied()
                .find(|&b| wanted(self, b))
                .or_else(|| {
                    self.inter_bonds(frag)
                        .into_iter()
                        .find(|&b| wanted(self, b))
                });
        };
        let (locant, second) = split_compound_locant(locant);
        let second = match second {
            Some(second) => Some(mol.atom_by_locant(frag, &second)?),
            None => None,
        };
        let first = mol.atom_by_locant(frag, &locant)?;
        mol.atom(first)
            .bonds
            .iter()
            .copied()
            .find(|&b| second.is_none_or(|s| mol.bond(b).other(first) == s) && wanted(self, b))
    }

    fn double_bond(&mut self, d: &Descriptor) -> Applied {
        let parent = self.parent_of(d.element)?;
        let mut frags = self.candidates(parent)?;
        let cis_trans = d.kind == "cisOrTrans";
        let value = if !cis_trans {
            d.value.clone()
        } else if d.value.eq_ignore_ascii_case("cis") {
            "Z".to_string()
        } else if d.value.eq_ignore_ascii_case("trans") {
            "E".to_string()
        } else {
            return Err(broken(format!(
                "Unexpected cis/trans stereochemistry type: {}",
                d.value
            )));
        };
        let tree = &self.state.mol.tree;
        if let Some(word) = tree.parent(parent)
            && tree.name(word) == "word"
            && tree.attr(word, "type") == Some("substituent")
            && let Some(rule) = tree.parent(word)
        {
            for other in tree.children_named(rule, "word") {
                if tree.attr(other, "type") == Some("full") {
                    frags.extend(self.group_frags_under(other)?);
                }
            }
        }
        for frag in frags {
            let found = self.bond_in(frag, d.locant.as_deref(), |h, b| {
                h.free_bonds.contains(&b) && (!cis_trans || h.cis_trans_unambiguous(b))
            });
            if let Some(bond) = found {
                self.apply_e_or_z(bond, &value)?;
                self.free_bonds.remove(&bond);
                return Ok(());
            }
        }
        Err(unmatched(format!(
            "Could not find the bond that {}{} was referring to",
            d.locant.as_deref().unwrap_or(""),
            d.value
        )))
    }

    // ------------------------------------------------------------ axial

    fn axial_refs(&self, bond: BondId) -> Applied<[AtomId; 4]> {
        let mol = &self.state.mol;
        let b = mol.bond(bond);
        let mut around = cip_neighbours(mol, b.from, None).map_err(Failure::Unmatched)?;
        around.extend(cip_neighbours(mol, b.to, None).map_err(Failure::Unmatched)?);
        for end in [b.from, b.to] {
            if let Some(i) = around.iter().position(|&a| a == end) {
                around.remove(i);
            }
        }
        around.reverse();
        <[AtomId; 4]>::try_from(around).map_err(|_| broken("Unexpected atropisomer"))
    }

    fn axial(&mut self, d: &Descriptor) -> Applied<bool> {
        let value = match d.value.as_str() {
            "M" | "Ra" | "R" => BondStereoValue::Right,
            "P" | "Sa" | "S" => BondStereoValue::Left,
            _ => return Ok(false),
        };
        if matches!(d.group.as_deref(), Some("Rac" | "Rel")) {
            return Err(unmatched(
                "Racemic or relative axial stereochemistry is not currently supported",
            ));
        }
        let parent = self.parent_of(d.element)?;
        for frag in self.candidates(parent)? {
            let found = self.bond_in(frag, d.locant.as_deref(), |h, b| h.free_axes.contains(&b));
            if let Some(bond) = found {
                let refs = self.axial_refs(bond)?;
                self.state.mol.bond_mut(bond).stereo = Some(BondStereo { refs, value });
                self.free_axes.remove(&bond);
                return Ok(true);
            }
        }
        Ok(false)
    }

    // ------------------------------------------------------------ rings

    fn cis_trans_on_ring(&mut self, d: &Descriptor, allow_defined: bool) -> Applied<bool> {
        if d.locant.is_some() {
            return Ok(false);
        }
        let parent = self.parent_of(d.element)?;
        let mut frags = self.candidates(parent)?;
        frags.extend(self.later_words(parent)?);
        for frag in frags {
            if self.cis_trans_in(frag, &d.value, allow_defined)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    fn cis_trans_in(&mut self, frag: FragId, value: &str, allow_defined: bool) -> Applied<bool> {
        let mol = &self.state.mol;
        let atoms = mol.frag(frag).atoms.clone();
        let members: HashSet<AtomId> = atoms.iter().copied().collect();
        let (chosen, by_cip) = self.ring_stereo_atoms(&atoms, &members);
        let &[one, two] = chosen.as_slice() else {
            return Ok(false);
        };
        let pair = (one.min(two), one.max(two));
        if self.ring_pairs.contains(&pair) {
            return Ok(false);
        }
        let (first, second) = (mol.atom(one).parity, mol.atom(two).parity);
        if !allow_defined && first.is_some() && second.is_some() {
            return Ok(false);
        }
        let periphery = mol.periphery_bonds(frag)?;
        let paths = paths_between(mol, one, two, &periphery)?;
        let [path_a, path_b] = paths.as_slice() else {
            return Ok(false);
        };
        let refs_one = self.ring_refs(one, two, [path_a, path_b], false, &members, by_cip)?;
        let refs_two = self.ring_refs(two, one, [path_a, path_b], true, &members, by_cip)?;
        let cis = match value {
            "cis" => Some(true),
            "trans" => Some(false),
            _ => None,
        };
        if let (Some(first), Some(second)) = (first, second) {
            let a = equivalent(refs_one, 1, first.refs, first.parity);
            let b = equivalent(refs_two, 1, second.refs, second.parity);
            if (a != b) != (cis == Some(true)) {
                return Err(unmatched(format!(
                    "{value} contradicts the configuration of the stereocentres it relates"
                )));
            }
            self.ring_pairs.insert(pair);
            return Ok(true);
        }
        self.apply_ring_parities([one, two], [refs_one, refs_two], [first, second], cis);
        self.ring_pairs.insert(pair);
        self.free_centres.remove(&one);
        self.free_centres.remove(&two);
        if by_cip {
            self.state.warn(
                WarningKind::AppearsAmbiguous,
                "Ring cis/trans applied to stereocenter where no hydrogen was present. \
                 Cahn-Ingold-Prelog rules used to determine which substituents are cis/trans, \
                 but other conventions may be in use",
            );
        }
        Ok(true)
    }
    /// The ring atoms that a `cis` or `trans` may refer to, and whether the
    /// Cahn-Ingold-Prelog rules are needed to tell their substituents apart.
    fn ring_stereo_atoms(
        &self,
        atoms: &[AtomId],
        members: &HashSet<AtomId>,
    ) -> (Vec<AtomId>, bool) {
        let mol = &self.state.mol;
        let (mut chosen, mut doubly) = (Vec::new(), Vec::new());
        for &atom in atoms {
            let neighbours = mol.neighbours(atom);
            if !mol.atom(atom).in_cycle || neighbours.len() != 4 {
                continue;
            }
            let hydrogens = neighbours
                .iter()
                .filter(|&&n| mol.atom(n).element == HYDROGEN)
                .count();
            let outside = neighbours
                .iter()
                .filter(|&&n| !mol.atom(n).in_cycle || !members.contains(&n))
                .count();
            if hydrogens == 1 || (hydrogens == 0 && outside == 1) {
                chosen.push(atom);
            } else if hydrogens == 0 && outside == 2 && self.free_centres.contains(&atom) {
                doubly.push(atom);
            }
        }
        let mut by_cip = false;
        if chosen.len() < 2 && chosen.len() + doubly.len() == 2 {
            chosen.append(&mut doubly);
            by_cip = true;
        }
        (chosen, by_cip)
    }
    fn apply_ring_parities(
        &mut self,
        [one, two]: [AtomId; 2],
        [refs_one, refs_two]: [[AtomId; 4]; 2],
        [first, second]: [Option<AtomParity>; 2],
        cis: Option<bool>,
    ) {
        let mirrored = match (first, second, cis) {
            (Some(p), _, _) => !equivalent(refs_one, 1, p.refs, p.parity),
            (None, Some(p), Some(cis)) => {
                !equivalent(refs_two, if cis { -1 } else { 1 }, p.refs, p.parity)
            }
            _ => false,
        };
        if let Some(cis) = cis {
            let parity_one = if mirrored { -1 } else { 1 };
            let parity_two = if cis { -parity_one } else { parity_one };
            self.set_parity(one, refs_one, parity_one);
            self.set_parity(two, refs_two, parity_two);
        }
    }

    fn ring_refs(
        &self,
        atom: AtomId,
        other: AtomId,
        paths: [&Vec<AtomId>; 2],
        from_end: bool,
        members: &HashSet<AtomId>,
        by_cip: bool,
    ) -> Applied<[AtomId; 4]> {
        let mol = &self.state.mol;
        let mut neighbours = mol.neighbours(atom);
        let [first, second] = paths.map(|path| {
            if from_end {
                path.last().copied().unwrap_or(other)
            } else {
                path.first().copied().unwrap_or(other)
            }
        });
        let bug = || broken("Cannot assign cis/trans ring stereochemistry");
        neighbours.retain(|&n| n != first && n != second);
        if first == second {
            return Err(bug());
        }
        let chosen = if by_cip {
            cip_neighbours(mol, atom, None)
                .ok()
                .and_then(|order| order.into_iter().find(|a| neighbours.contains(a)))
        } else {
            neighbours
                .iter()
                .copied()
                .find(|&n| mol.atom(n).element == HYDROGEN)
                .or_else(|| {
                    neighbours
                        .iter()
                        .copied()
                        .find(|&n| !mol.atom(n).in_cycle || !members.contains(&n))
                })
        }
        .ok_or_else(bug)?;
        neighbours.retain(|&n| n != chosen);
        let rest = neighbours.first().copied().ok_or_else(bug)?;
        Ok([rest, chosen, first, second])
    }

    // ------------------------------------------------------------ natural products

    fn alpha_beta(&mut self, d: &Descriptor) -> Applied {
        let parent = self.parent_of(d.element)?;
        let substituent = if self.state.mol.tree.name(parent) == "substituent" {
            let group = self.state.mol.tree.first_child_named(parent, "group");
            Some(self.state.mol.group_frag(group.ok_or_else(missing)?)?)
        } else {
            None
        };
        let locant = d.locant.as_deref().ok_or_else(missing)?;
        for frag in self.candidates(parent)? {
            let Some(atom) = self.state.mol.atom_by_locant(frag, locant) else {
                continue;
            };
            if !self.centres.contains(&atom) {
                continue;
            }
            if d.value == "xi" {
                self.state.mol.atom_mut(atom).parity = None;
            } else {
                self.alpha_beta_on(atom, frag, &d.value, substituent)?;
            }
            self.free_centres.remove(&atom);
            return Ok(());
        }
        Err(broken(format!(
            "Could not find the atom that {locant}{} appeared to be referring to",
            d.value
        )))
    }

    fn alpha_beta_on(
        &mut self,
        atom: AtomId,
        frag: FragId,
        value: &str,
        substituent: Option<FragId>,
    ) -> Applied {
        let mol = &self.state.mol;
        let token = mol.frag(frag).token;
        let ring: Vec<&str> = mol
            .tree
            .attr(token, "alphaBetaClockWiseAtomOrdering")
            .ok_or_else(|| {
                broken("Identified fragment is not known to support alpha/beta stereochemistry")
            })?
            .split('/')
            .collect();
        let unsupported = || broken("Unsupported stereocentre type for alpha/beta stereochemistry");
        let first_locant = |a: AtomId| mol.atom(a).locants().first().map(String::as_str);
        let position = first_locant(atom)
            .and_then(|l| ring.iter().position(|&r| r == l))
            .ok_or_else(unsupported)?;
        let mut neighbours = mol.neighbours(atom);
        if !mol.atom(atom).in_cycle || neighbours.len() != 4 {
            return Err(unsupported());
        }
        let previous = ring[(position + ring.len() - 1) % ring.len()];
        let previous = mol.require_locant(frag, previous)?;
        let next = mol.require_locant(frag, ring[(position + 1) % ring.len()])?;
        neighbours.retain(|&n| n != previous && n != next);
        let [a1, a2] = neighbours[..] else {
            return Err(unsupported());
        };
        let members = &mol.frag(frag).atoms;
        let in_ring =
            |a: AtomId| members.contains(&a) && first_locant(a).is_some_and(|l| ring.contains(&l));
        let hydrogen = |a: AtomId| mol.atom(a).element == HYDROGEN;
        let attached =
            |a: AtomId| substituent.is_some_and(|s| s != frag && mol.frag(s).atoms.contains(&a));
        // The first of the two is the one on the ring side of the reference.
        let first_is_a1 = in_ring(a1) || (!in_ring(a2) && hydrogen(a2) && !hydrogen(a1));
        let first_is_a2 = !first_is_a1 && (in_ring(a2) || (hydrogen(a1) && !hydrogen(a2)));
        let (one, two) = if first_is_a1 || (!first_is_a2 && attached(a1)) {
            (a1, a2)
        } else if first_is_a2 || attached(a2) {
            (a2, a1)
        } else {
            return Err(broken("alpha/beta stereochemistry could not be determined"));
        };
        let parity = match value {
            "alpha" => 1,
            "beta" => -1,
            _ => return Err(broken("Malformed alpha/beta stereochemistry value")),
        };
        let before = mol.atom(atom).parity;
        let refs = [previous, one, two, next];
        self.set_parity(atom, refs, parity);
        if !self.free_centres.contains(&atom) {
            // Already defined: the two statements must agree.
            let agrees = before
                .is_some_and(|b| equivalent_optional(b.refs, b.parity, refs.map(Some), parity));
            if !agrees {
                return Err(broken("Contradictory alpha/beta stereochemistry"));
            }
        }
        Ok(())
    }

    fn carbohydrate_prefixes(&mut self, descriptors: &[Descriptor]) -> Result<()> {
        let mut groups: Vec<(NodeId, Vec<&Descriptor>)> = Vec::new();
        for d in descriptors {
            let tree = &self.state.mol.tree;
            let stem = tree.next_sibling_named(d.element, "group").filter(|&g| {
                matches!(
                    tree.attr(g, "subType"),
                    Some("systematicCarbohydrateStemAldose" | "systematicCarbohydrateStemKetose")
                )
            });
            let stem =
                stem.ok_or_else(|| Error::new("Could not find the carbohydrate stem of a prefix"))?;
            match groups.iter_mut().find(|(g, _)| *g == stem) {
                Some((_, list)) => list.push(d),
                None => groups.push((stem, vec![d])),
            }
        }
        for (group, descriptors) in groups {
            let frag = self.state.mol.group_frag(group)?;
            let mol = &self.state.mol;
            let atoms: Vec<AtomId> = mol
                .frag(frag)
                .atoms
                .iter()
                .copied()
                .filter(|&a| self.free_centres.contains(&a) && !mol.atom(a).is_anomeric)
                .collect();
            let atoms = mol.sorted_by_locant(atoms);
            let configurations: Vec<&str> = descriptors
                .iter()
                .rev()
                .flat_map(|d| d.value.split('/'))
                .collect();
            if atoms.len() != configurations.len() {
                return Err(Error::new(
                    "Disagreement between the stereocentres of a carbohydrate and its prefixes",
                ));
            }
            for (atom, configuration) in atoms.into_iter().zip(configurations) {
                let parity = &mut self.state.mol.atom_mut(atom).parity;
                match (configuration, parity.as_mut()) {
                    ("r", Some(_)) => {}
                    ("l", Some(p)) => p.parity = -p.parity,
                    ("?", _) => *parity = None,
                    _ => return Err(Error::new("Unexpected carbohydrate configuration")),
                }
                self.free_centres.remove(&atom);
            }
        }
        Ok(())
    }

    fn dl(&mut self, d: &Descriptor) -> Applied {
        let tree = &self.state.mol.tree;
        if let Some(next) = tree.next_sibling_ignoring(d.element, &["stereoChemistry"])
            && tree.name(next) == "group"
        {
            let frag = self.state.mol.group_frag(next)?;
            if self.dl_in(frag, &d.value)? {
                return Ok(());
            }
        }
        let parent = self.parent_of(d.element)?;
        for frag in self.candidates(parent)? {
            if self.dl_in(frag, &d.value)? {
                return Ok(());
            }
        }
        Err(unmatched(format!(
            "Could not find a stereocentre to apply {} stereochemistry to",
            d.value.to_uppercase()
        )))
    }

    /// Configure an amino acid like centre.
    fn dl_in(&mut self, frag: FragId, value: &str) -> Applied<bool> {
        for atom in self.state.mol.frag(frag).atoms.clone() {
            let mol = &self.state.mol;
            if !self.free_centres.contains(&atom) || mol.atom(atom).bonds.len() != 4 {
                continue;
            }
            // The carbon with the most bonds to chalcogens is the acid.
            let (mut acid, mut side, mut hetero, mut hydrogen) = (None, None, None, None);
            let (mut acid_score, mut side_score) = (0, 0);
            for neighbour in mol.neighbours(atom) {
                match mol.atom(neighbour).element {
                    HYDROGEN => hydrogen = Some(neighbour),
                    CARBON => {
                        let score: i32 = mol
                            .atom(neighbour)
                            .bonds
                            .iter()
                            .map(|&b| mol.bond(b))
                            .filter(|b| {
                                let other = b.other(neighbour);
                                other != atom
                                    && matches!(mol.atom(other).element, OXYGEN | 16 | 34 | 52 | 84)
                            })
                            .map(|b| b.order)
                            .sum();
                        if score > acid_score {
                            if acid.is_some() {
                                side = acid;
                                side_score = acid_score;
                            }
                            acid = Some(neighbour);
                            acid_score = score;
                        } else {
                            side = Some(neighbour);
                            side_score = score;
                        }
                    }
                    OXYGEN | NITROGEN => hetero = Some(neighbour),
                    _ => {}
                }
            }
            let (Some(acid), Some(side), Some(hetero), Some(hydrogen)) =
                (acid, side, hetero, hydrogen)
            else {
                continue;
            };
            if acid_score <= side_score {
                continue;
            }
            let refs = [acid, side, hetero, hydrogen];
            match value {
                "l" | "ls" => self.set_parity(atom, refs, -1),
                "d" | "ds" => self.set_parity(atom, refs, 1),
                "dl" => {
                    self.set_parity(atom, refs, 1);
                    self.state.racemic_groups += 1;
                    let number = self.state.racemic_groups;
                    self.set_group(
                        atom,
                        StereoGroup {
                            kind: StereoGroupType::Racemic,
                            number,
                        },
                    );
                }
                _ => return Err(broken("Unexpected value for D/L stereochemistry")),
            }
            self.free_centres.remove(&atom);
            return Ok(true);
        }
        Ok(false)
    }
}

fn into_error(failure: Failure) -> Error {
    match failure {
        Failure::Unmatched(error) | Failure::Broken(error) => error,
    }
}

/// `2(3)` or `4a[5]` into the two locants.
fn split_compound_locant(locant: &str) -> (String, Option<String>) {
    let bytes = locant.as_bytes();
    for (open, &b) in bytes.iter().enumerate() {
        if !matches!(b, b'(' | b'[' | b'{') {
            continue;
        }
        let Some(length) = locant[open + 1..].find([')', ']', '}']) else {
            break;
        };
        let inner = &locant[open + 1..open + 1 + length];
        if inner.starts_with(|c: char| c.is_ascii_digit()) {
            let outer = format!("{}{}", &locant[..open], &locant[open + length + 2..]);
            return (outer, Some(inner.to_string()));
        }
    }
    (locant.to_string(), None)
}

/// Permutation parity of the ids, counted as swaps to sort them.
fn swaps(mut refs: [Option<AtomId>; 4]) -> u32 {
    let mut count = 0;
    for end in (1..4).rev() {
        for j in 0..end {
            if refs[j] > refs[j + 1] {
                refs.swap(j, j + 1);
                count += 1;
            }
        }
    }
    count
}

/// Whether two neighbour orders with parities describe the same configuration.
fn equivalent_optional(
    a: [Option<AtomId>; 4],
    parity_a: i32,
    b: [Option<AtomId>; 4],
    parity_b: i32,
) -> bool {
    let flip = u32::from(parity_a.signum() * parity_b.signum() < 0);
    (swaps(a) + flip) % 2 == swaps(b) % 2
}

fn equivalent(a: [AtomId; 4], parity_a: i32, b: [Option<AtomId>; 4], parity_b: i32) -> bool {
    equivalent_optional(a.map(Some), parity_a, b, parity_b)
}

/// `CycleDetector.getPathBetweenAtomsUsingBonds`: the atoms strictly between.
fn paths_between(
    mol: &crate::opsin::chem::Molecule,
    from: AtomId,
    to: AtomId,
    bonds: &HashSet<BondId>,
) -> Result<Vec<Vec<AtomId>>> {
    let mut paths = Vec::new();
    let mut stack = vec![(from, Vec::new())];
    let mut steps = HashMap::new();
    while let Some((atom, mut visited)) = stack.pop() {
        visited.push(atom);
        let count = steps.entry(atom).or_insert(0u32);
        *count += 1;
        if *count > 1000 {
            return Err(Error::new("Ring system too complex for cis/trans"));
        }
        for &b in &mol.atom(atom).bonds {
            if !bonds.contains(&b) {
                continue;
            }
            let next = mol.bond(b).other(atom);
            if visited.contains(&next) {
                continue;
            }
            if next == to {
                paths.push(visited[1..].to_vec());
            } else {
                stack.push((next, visited.clone()));
            }
        }
    }
    Ok(paths)
}
