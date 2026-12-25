//! `Atom`, `Bond`, `Fragment` and `FragmentManager`: the molecule being built,
//! next to the parse tree that describes it.

use std::collections::HashMap;

use super::Error;
use super::tree::{NodeId, Tree};
use super::valency::{self, SYMBOLS};

/// Most atoms one name may build.
const MAX_ATOMS: usize = 100_000;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct AtomId(pub u32);

impl AtomId {
    /// Stands for the implicit hydrogen in an atom parity.
    pub(crate) const HYDROGEN: AtomId = AtomId(u32::MAX);
    /// Stands for the hydrogen that a deoxy group removed.
    pub(crate) const DEOXY_HYDROGEN: AtomId = AtomId(u32::MAX - 1);

    pub(crate) fn index(self) -> usize {
        self.0 as usize
    }

    pub(crate) fn is_real(self) -> bool {
        self.0 < u32::MAX - 1
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct BondId(pub u32);

impl BondId {
    pub(crate) fn index(self) -> usize {
        self.0 as usize
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) struct FragId(pub u32);

impl FragId {
    pub(crate) fn index(self) -> usize {
        self.0 as usize
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub(crate) enum StereoGroupType {
    #[default]
    Absolute,
    Racemic,
    Relative,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub(crate) struct StereoGroup {
    pub kind: StereoGroupType,
    pub number: u32,
}

/// Neighbour order and handedness of a tetrahedral atom. `None` entries are
/// neighbours not yet known.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct AtomParity {
    pub refs: [Option<AtomId>; 4],
    pub parity: i32,
    pub group: StereoGroup,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum BondStereoValue {
    Cis,
    Trans,
    Right,
    Left,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct BondStereo {
    pub refs: [AtomId; 4],
    pub value: BondStereoValue,
}

/// `/` or `\` next to a bond in SMILES.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Slash {
    Forward,
    Back,
}

#[derive(Debug, Clone)]
pub(crate) struct Atom {
    pub element: u8,
    pub charge: i32,
    pub parity: Option<AtomParity>,
    pub frag: FragId,
    pub spare_valency: bool,
    pub out_valency: i32,
    pub minimum_valency: Option<i32>,
    pub lambda: Option<i32>,
    pub protons: i32,
    pub kind: String,
    pub in_cycle: bool,
    pub isotope: Option<u32>,
    pub implicit_hydrogen_allowed: bool,
    locants: Vec<String>,
    pub bonds: Vec<BondId>,
    pub smiles_hydrogen_count: Option<i32>,
    pub atom_class: Option<i32>,
    pub oxidation_number: Option<i32>,
    pub is_aldehyde: bool,
    pub is_anomeric: bool,
    pub ambiguous_elements: Option<Vec<AtomId>>,
    pub position_variation: Option<Vec<AtomId>>,
    pub homology_group: Option<String>,
}

impl Atom {
    pub(crate) fn locants(&self) -> &[String] {
        &self.locants
    }
}

#[derive(Debug, Clone)]
pub(crate) struct Bond {
    pub from: AtomId,
    pub to: AtomId,
    pub order: i32,
    pub slash: Option<Slash>,
    pub stereo: Option<BondStereo>,
}

impl Bond {
    pub(crate) fn other(&self, atom: AtomId) -> AtomId {
        if self.from == atom {
            self.to
        } else {
            self.from
        }
    }

    pub(crate) fn has_cis_trans(&self) -> bool {
        self.stereo
            .is_some_and(|s| matches!(s.value, BondStereoValue::Cis | BondStereoValue::Trans))
    }
}

/// An atom where the fragment bonds to another.
#[derive(Debug, Clone)]
pub(crate) struct OutAtom {
    /// Stays the same while the fragment's list changes.
    pub id: u32,
    pub atom: AtomId,
    pub valency: i32,
    /// Whether the valency counts towards the atom's out valency.
    pub explicit: bool,
    pub locant: Option<String>,
}

#[derive(Debug, Clone)]
pub(crate) struct Fragment {
    /// The group or suffix element that the fragment was built for.
    pub token: NodeId,
    pub atoms: Vec<AtomId>,
    locants: HashMap<String, AtomId>,
    pub bonds: Vec<BondId>,
    pub out_atoms: Vec<OutAtom>,
    pub functional_atoms: Vec<AtomId>,
    pub default_in_atom: Option<AtomId>,
    pub indicated_hydrogen: Vec<AtomId>,
    pub polymer_attachment_points: Option<Vec<AtomId>>,
    /// Bonds to other fragments, for fragments the manager knows about.
    pub inter_bonds: Option<Vec<BondId>>,
}

/// A parse tree and the fragments built for it.
#[derive(Debug)]
pub(crate) struct Molecule {
    pub tree: Tree,
    pub atoms: Vec<Atom>,
    pub bonds: Vec<Bond>,
    pub frags: Vec<Fragment>,
    /// The fragments the manager knows about, in the order they were added.
    pub managed: Vec<FragId>,
    /// The fragment of each group element.
    pub group_frags: HashMap<NodeId, FragId>,
    /// The suffix fragments of each group element.
    pub suffix_frags: HashMap<NodeId, Vec<FragId>>,
    next_out_atom: u32,
}

pub(crate) fn is_element_symbol_locant(locant: &str) -> bool {
    let bytes = locant.as_bytes();
    let Some((first, rest)) = bytes.split_first() else {
        return false;
    };
    let rest = match rest.first() {
        Some(c) if c.is_ascii_lowercase() => &rest[1..],
        _ => rest,
    };
    first.is_ascii_uppercase() && rest.iter().all(|&c| c == b'\'')
}

impl Molecule {
    pub(crate) fn new(tree: Tree) -> Self {
        Molecule {
            tree,
            atoms: Vec::new(),
            bonds: Vec::new(),
            frags: Vec::new(),
            managed: Vec::new(),
            group_frags: HashMap::new(),
            suffix_frags: HashMap::new(),
            next_out_atom: 0,
        }
    }

    pub(crate) fn atom(&self, id: AtomId) -> &Atom {
        &self.atoms[id.index()]
    }

    pub(crate) fn atom_mut(&mut self, id: AtomId) -> &mut Atom {
        &mut self.atoms[id.index()]
    }

    pub(crate) fn bond(&self, id: BondId) -> &Bond {
        &self.bonds[id.index()]
    }

    pub(crate) fn bond_mut(&mut self, id: BondId) -> &mut Bond {
        &mut self.bonds[id.index()]
    }

    pub(crate) fn frag(&self, id: FragId) -> &Fragment {
        &self.frags[id.index()]
    }

    pub(crate) fn frag_mut(&mut self, id: FragId) -> &mut Fragment {
        &mut self.frags[id.index()]
    }

    pub(crate) fn symbol(&self, id: AtomId) -> &'static str {
        SYMBOLS[usize::from(self.atom(id).element)]
    }

    pub(crate) fn frag_type(&self, id: FragId) -> &str {
        self.tree.attr(self.frag(id).token, "type").unwrap_or("")
    }

    pub(crate) fn frag_subtype(&self, id: FragId) -> &str {
        self.tree.attr(self.frag(id).token, "subType").unwrap_or("")
    }

    /// A token element that belongs to no tree, for fragments without one.
    pub(crate) fn detached_token(&mut self, kind: &str, subtype: &str) -> NodeId {
        let token = self.tree.create("", "");
        self.tree.set_attr(token, "type", kind);
        if !subtype.is_empty() {
            self.tree.set_attr(token, "subType", subtype);
        }
        token
    }

    /// An empty fragment that the manager does not know about yet.
    pub(crate) fn new_fragment(&mut self, token: NodeId) -> FragId {
        let id = FragId(self.frags.len() as u32);
        self.frags.push(Fragment {
            token,
            atoms: Vec::new(),
            locants: HashMap::new(),
            bonds: Vec::new(),
            out_atoms: Vec::new(),
            functional_atoms: Vec::new(),
            default_in_atom: None,
            indicated_hydrogen: Vec::new(),
            polymer_attachment_points: None,
            inter_bonds: None,
        });
        id
    }

    pub(crate) fn manage(&mut self, frag: FragId) {
        self.frag_mut(frag).inter_bonds = Some(Vec::new());
        self.managed.push(frag);
    }

    pub(crate) fn create_atom(&mut self, element: u8, frag: FragId) -> Result<AtomId, Error> {
        if self.atoms.len() >= MAX_ATOMS {
            return Err(Error::new("The name describes too many atoms"));
        }
        let id = AtomId(self.atoms.len() as u32);
        let kind = self.frag_type(frag).to_string();
        self.atoms.push(Atom {
            element,
            charge: 0,
            parity: None,
            frag,
            spare_valency: false,
            out_valency: 0,
            minimum_valency: None,
            lambda: None,
            protons: 0,
            kind,
            in_cycle: false,
            isotope: None,
            implicit_hydrogen_allowed: true,
            locants: Vec::new(),
            bonds: Vec::new(),
            smiles_hydrogen_count: None,
            atom_class: None,
            oxidation_number: None,
            is_aldehyde: false,
            is_anomeric: false,
            ambiguous_elements: None,
            position_variation: None,
            homology_group: None,
        });
        self.frag_mut(frag).atoms.push(id);
        Ok(id)
    }

    /// Move an existing atom into `frag` (`Fragment.addAtom`).
    pub(crate) fn add_to_fragment(&mut self, atom: AtomId, frag: FragId) {
        let locants = self.atom(atom).locants.clone();
        let fragment = self.frag_mut(frag);
        for locant in locants {
            fragment.locants.insert(locant, atom);
        }
        if !fragment.atoms.contains(&atom) {
            fragment.atoms.push(atom);
        }
        self.atom_mut(atom).frag = frag;
    }

    pub(crate) fn add_locant(&mut self, atom: AtomId, locant: impl Into<String>) {
        let locant = locant.into();
        let frag = self.atom(atom).frag;
        self.frag_mut(frag).locants.insert(locant.clone(), atom);
        self.atom_mut(atom).locants.push(locant);
    }

    fn retain_locants(&mut self, atom: AtomId, keep: impl Fn(&str) -> bool) {
        let frag = self.atom(atom).frag;
        let mut locants = std::mem::take(&mut self.atoms[atom.index()].locants);
        let map = &mut self.frags[frag.index()].locants;
        locants.retain(|locant| {
            let kept = keep(locant);
            if !kept {
                map.remove(locant);
            }
            kept
        });
        self.atoms[atom.index()].locants = locants;
    }

    pub(crate) fn remove_locant(&mut self, atom: AtomId, locant: &str) {
        self.retain_locants(atom, |l| l != locant);
    }

    pub(crate) fn clear_locants(&mut self, atom: AtomId) {
        self.retain_locants(atom, |_| false);
    }

    pub(crate) fn replace_locants(&mut self, atom: AtomId, locant: &str) {
        self.clear_locants(atom);
        self.add_locant(atom, locant);
    }

    pub(crate) fn remove_element_symbol_locants(&mut self, atom: AtomId) {
        self.retain_locants(atom, |l| !is_element_symbol_locant(l));
    }

    pub(crate) fn remove_locants_other_than_element_symbols(&mut self, atom: AtomId) {
        self.retain_locants(atom, is_element_symbol_locant);
    }

    /// The atom that the fragment's locant table names, without the
    /// amino acid style search.
    pub(crate) fn mapped_locant(&self, frag: FragId, locant: &str) -> Option<AtomId> {
        self.frag(frag).locants.get(locant).copied()
    }

    pub(crate) fn frag_locants(&self, frag: FragId) -> impl Iterator<Item = &str> {
        self.frag(frag).locants.keys().map(String::as_str)
    }

    pub(crate) fn incoming_valency(&self, atom: AtomId) -> i32 {
        self.atom(atom)
            .bonds
            .iter()
            .map(|&b| self.bond(b).order)
            .sum()
    }

    pub(crate) fn neighbours(&self, atom: AtomId) -> Vec<AtomId> {
        self.atom(atom)
            .bonds
            .iter()
            .map(|&b| self.bond(b).other(atom))
            .collect()
    }

    pub(crate) fn bond_between(&self, a: AtomId, b: AtomId) -> Option<BondId> {
        self.atom(a)
            .bonds
            .iter()
            .copied()
            .find(|&bond| self.bond(bond).other(a) == b)
    }

    /// The valency the atom takes, given what is bonded to it.
    pub(crate) fn valency(&self, atom: AtomId, with_out_valency: bool) -> i32 {
        let a = self.atom(atom);
        if let Some(lambda) = a.lambda {
            return lambda + a.protons;
        }
        let mut current = self.incoming_valency(atom);
        if with_out_valency {
            current += a.out_valency;
        }
        let minimum = a.minimum_valency.map(|m| m + a.protons);
        if (a.charge == 0 || a.protons != 0)
            && let Some(default) = valency::default_valency(a.element)
        {
            let default = default + a.protons;
            if current <= default && minimum.is_none_or(|m| default >= m) {
                return default;
            }
        }
        if let Some(possible) = valency::possible_valencies(a.element, a.charge) {
            if let Some(m) = minimum
                && m >= current
            {
                return m;
            }
            for &v in possible {
                if minimum.is_none_or(|m| v >= m) && current <= v {
                    return v;
                }
            }
        }
        match minimum {
            Some(m) if m >= current => m,
            _ => current,
        }
    }

    pub(crate) fn maximum_valency(&self, atom: AtomId) -> Option<i32> {
        let a = self.atom(atom);
        match a.lambda {
            Some(lambda) => Some(lambda + a.protons),
            None => {
                valency::possible_valencies(a.element, a.charge).and_then(|v| v.last().copied())
            }
        }
    }

    pub(crate) fn check_valency(&self, atom: AtomId) -> bool {
        let used = self.incoming_valency(atom) + self.atom(atom).out_valency;
        self.maximum_valency(atom).is_none_or(|max| used <= max)
    }

    pub(crate) fn check_valencies(&self, frag: FragId) -> Result<(), Error> {
        for &atom in &self.frag(frag).atoms {
            if !self.check_valency(atom) {
                return Err(Error::new(format!(
                    "Atom is in unphysical valency state! Element: {} valency: {}",
                    self.symbol(atom),
                    self.incoming_valency(atom)
                )));
            }
        }
        Ok(())
    }

    fn new_bond(&mut self, from: AtomId, to: AtomId, order: i32) -> Result<BondId, Error> {
        if from == to || !(1..=3).contains(&order) || self.bond_between(from, to).is_some() {
            return Err(Error::new("Invalid bond"));
        }
        let id = BondId(self.bonds.len() as u32);
        self.bonds.push(Bond {
            from,
            to,
            order,
            slash: None,
            stereo: None,
        });
        self.atom_mut(from).bonds.push(id);
        self.atom_mut(to).bonds.push(id);
        Ok(id)
    }

    /// A bond held by the fragment of `from` even if `to` is elsewhere, as the
    /// SMILES builder does.
    pub(crate) fn create_local_bond(
        &mut self,
        from: AtomId,
        to: AtomId,
        order: i32,
    ) -> Result<BondId, Error> {
        let bond = self.new_bond(from, to, order)?;
        let frag = self.atom(from).frag;
        self.frag_mut(frag).bonds.push(bond);
        Ok(bond)
    }

    /// `FragmentManager.createBond`.
    pub(crate) fn create_bond(
        &mut self,
        from: AtomId,
        to: AtomId,
        order: i32,
    ) -> Result<BondId, Error> {
        let bond = self.new_bond(from, to, order)?;
        let (a, b) = (self.atom(from).frag, self.atom(to).frag);
        if a == b {
            self.frag_mut(a).bonds.push(bond);
        } else {
            self.add_inter_bond(bond);
        }
        Ok(bond)
    }

    /// A bond that only `on` knows about, for atoms about to be merged away.
    pub(crate) fn create_one_sided_bond(&mut self, from: AtomId, to: AtomId, on: AtomId) {
        let id = BondId(self.bonds.len() as u32);
        self.bonds.push(Bond {
            from,
            to,
            order: 1,
            slash: None,
            stereo: None,
        });
        self.atom_mut(on).bonds.push(id);
    }

    pub(crate) fn add_inter_bond(&mut self, bond: BondId) {
        let Bond { from, to, .. } = *self.bond(bond);
        for frag in [self.atom(from).frag, self.atom(to).frag] {
            if let Some(list) = self.frag_mut(frag).inter_bonds.as_mut()
                && !list.contains(&bond)
            {
                list.push(bond);
            }
        }
    }

    pub(crate) fn remove_bond(&mut self, bond: BondId) {
        let Bond { from, to, .. } = *self.bond(bond);
        let (a, b) = (self.atom(from).frag, self.atom(to).frag);
        self.frag_mut(a).bonds.retain(|&x| x != bond);
        self.atom_mut(from).bonds.retain(|&x| x != bond);
        self.atom_mut(to).bonds.retain(|&x| x != bond);
        for frag in [a, b] {
            if let Some(list) = self.frag_mut(frag).inter_bonds.as_mut() {
                list.retain(|&x| x != bond);
            }
        }
    }

    /// `Fragment.removeAtom`: the atom leaves its fragment.
    pub(crate) fn drop_from_fragment(&mut self, atom: AtomId) {
        let frag = self.atom(atom).frag;
        let locants = self.atom(atom).locants.clone();
        let fragment = self.frag_mut(frag);
        fragment.atoms.retain(|&a| a != atom);
        for locant in locants {
            fragment.locants.remove(&locant);
        }
        if fragment.default_in_atom == Some(atom) {
            fragment.default_in_atom = None;
        }
    }

    pub(crate) fn remove_atom_and_bonds(&mut self, atom: AtomId) {
        for bond in self.atom(atom).bonds.clone() {
            self.remove_bond(bond);
        }
        self.drop_from_fragment(atom);
        if let Some(mut group) = self.atom(atom).ambiguous_elements.clone() {
            group.retain(|&a| a != atom);
            // The set is shared between its members.
            let shared = (group.len() > 1).then(|| group.clone());
            for member in group {
                self.atom_mut(member).ambiguous_elements = shared.clone();
            }
        }
    }

    pub(crate) fn add_out_atom(
        &mut self,
        frag: FragId,
        atom: AtomId,
        valency: i32,
        explicit: bool,
    ) {
        if explicit {
            self.atom_mut(atom).out_valency += valency;
        }
        let id = self.next_out_atom;
        self.next_out_atom += 1;
        self.frag_mut(frag).out_atoms.push(OutAtom {
            id,
            atom,
            valency,
            explicit,
            locant: None,
        });
    }

    pub(crate) fn set_out_valency(&mut self, frag: FragId, index: usize, valency: i32) {
        let out = &mut self.frag_mut(frag).out_atoms[index];
        let (atom, old, explicit) = (out.atom, out.valency, out.explicit);
        out.valency = valency;
        if explicit {
            self.atom_mut(atom).out_valency += valency - old;
        }
    }

    pub(crate) fn remove_out_atom(&mut self, frag: FragId, index: usize) {
        let removed = self.frag_mut(frag).out_atoms.remove(index);
        if removed.explicit {
            self.atom_mut(removed.atom).out_valency -= removed.valency;
        }
    }

    pub(crate) fn first_atom(&self, frag: FragId) -> Result<AtomId, Error> {
        self.frag(frag)
            .atoms
            .first()
            .copied()
            .ok_or_else(|| Error::new("Fragment without atoms"))
    }

    pub(crate) fn charge(&self, frag: FragId) -> i32 {
        self.frag(frag)
            .atoms
            .iter()
            .map(|&a| self.atom(a).charge)
            .sum()
    }

    /// `CycleDetector.assignWhetherAtomsAreInCycles`.
    pub(crate) fn assign_cycles(&mut self, frag: FragId) -> Result<(), Error> {
        let atoms = self.frag(frag).atoms.clone();
        let mut depths = HashMap::new();
        for &atom in &atoms {
            self.atom_mut(atom).in_cycle = false;
        }
        for &atom in &atoms {
            if !depths.contains_key(&atom) {
                self.traverse_rings(atom, None, 0, &mut depths, 0)?;
            }
        }
        Ok(())
    }

    fn traverse_rings(
        &mut self,
        mut current: AtomId,
        mut previous: Option<AtomId>,
        mut depth: usize,
        depths: &mut HashMap<AtomId, usize>,
        recursion: usize,
    ) -> Result<usize, Error> {
        if let Some(&assigned) = depths.get(&current) {
            return Ok(assigned);
        }
        // Deeper recursion would risk the stack.
        if recursion > 2000 {
            return Err(Error::new("The molecule is too branched"));
        }
        depths.insert(current, depth);
        let mut chain = vec![current];
        let mut neighbours;
        loop {
            neighbours = self.neighbours(current);
            if let Some(p) = previous
                && let Some(i) = neighbours.iter().position(|&n| n == p)
            {
                neighbours.remove(i);
            }
            if neighbours.len() != 1 || depths.contains_key(&neighbours[0]) {
                break;
            }
            previous = Some(current);
            current = neighbours[0];
            chain.push(current);
            depth += 1;
            depths.insert(current, depth);
        }
        let mut result = depth + 1;
        for neighbour in neighbours {
            let found =
                self.traverse_rings(neighbour, Some(current), depth + 1, depths, recursion + 1)?;
            result = result.min(found);
        }
        if result < depth {
            for atom in chain {
                self.atom_mut(atom).in_cycle = true;
            }
        } else if result == depth {
            self.atom_mut(current).in_cycle = true;
        }
        Ok(result)
    }
}
