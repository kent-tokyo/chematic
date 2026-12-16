//! Necessary atom-count and element screens before VF2 state allocation.

use super::*;

/// Atomic number every target atom matching `q` must have, when `q` pins one
/// down (an element primitive at the top of an `And` chain, or both arms of an
/// `Or` pinning the same element). `None` means "no single element implied".
pub(super) fn implied_atomic_number(q: &AtomQuery) -> Option<u8> {
    match q {
        AtomQuery::Primitive(AtomPrimitive::AtomicNum(n)) => Some(*n),
        AtomQuery::Primitive(AtomPrimitive::Symbol(sym)) => {
            chematic_core::Element::from_symbol(sym)
                .filter(|e| e.symbol() == sym.as_str())
                .map(|e| e.atomic_number())
        }
        AtomQuery::And(a, b) => implied_atomic_number(a).or_else(|| implied_atomic_number(b)),
        AtomQuery::Or(a, b) => match (implied_atomic_number(a), implied_atomic_number(b)) {
            (Some(x), Some(y)) if x == y => Some(x),
            _ => None,
        },
        _ => None,
    }
}

/// Atom elements an embedding requires, packed by atomic number.
pub fn required_element_mask(query: &QueryMolecule) -> u128 {
    query.atoms.iter().fold(0, |mask, atom| {
        let Some(z) = implied_atomic_number(&atom.query).filter(|&z| (1..128).contains(&z)) else {
            return mask;
        };
        mask | (1u128 << z)
    })
}

/// Positive atomic numbers present in a molecule, in the format used by
/// [`required_element_mask`].
pub fn element_presence(mol: &Molecule) -> u128 {
    mol.atoms()
        .map(|(_, atom)| effective_atomic_number(atom))
        .filter(|number| (1..128).contains(number))
        .fold(0, |mask, number| mask | (1u128 << number))
}

/// Necessary condition for any embedding: the target has at least as many
/// atoms of each element as the query has atoms pinned to that element
/// (embeddings are injective). `false` proves there is no match.
pub(super) fn element_counts_allow_match(query: &QueryMolecule, mol: &Molecule) -> bool {
    // For very large queries the compact counters may not fit. Skipping this
    // optional screen leaves the exact match decision to the search.
    if query.atoms.len() > usize::from(u16::MAX) {
        return true;
    }
    let mut need = [0u16; 128];
    let mut remaining = 0;
    for atom in &query.atoms {
        if let Some(z) = implied_atomic_number(&atom.query)
            && (z as usize) < need.len()
        {
            need[z as usize] += 1;
            remaining += 1;
        }
    }
    if remaining == 0 {
        return true;
    }
    for (_, atom) in mol.atoms() {
        let z = effective_atomic_number(atom) as usize;
        if z < need.len() && need[z] > 0 {
            need[z] -= 1;
            remaining -= 1;
            if remaining == 0 {
                return true;
            }
        }
    }
    false
}

/// Compute element requirements once for a compiled query.
pub(super) fn element_requirements(implied: &[Option<u8>]) -> Option<([u16; 128], usize)> {
    if implied.len() > usize::from(u16::MAX) {
        return None;
    }
    let mut need = [0u16; 128];
    let mut remaining = 0;
    for &z in implied.iter().flatten() {
        if (z as usize) < need.len() {
            need[z as usize] += 1;
            remaining += 1;
        }
    }
    Some((need, remaining))
}

/// Check precomputed element multiplicities against a target molecule.
pub(super) fn elements_allow(requirements: &Option<([u16; 128], usize)>, mol: &Molecule) -> bool {
    let Some((mut need, mut remaining)) = *requirements else {
        return true;
    };
    if remaining == 0 {
        return true;
    }
    for (_, atom) in mol.atoms() {
        let z = effective_atomic_number(atom) as usize;
        if z < need.len() && need[z] > 0 {
            need[z] -= 1;
            remaining -= 1;
            if remaining == 0 {
                return true;
            }
        }
    }
    false
}

/// The screens [`has_match_with_config`] applies before searching: `false`
/// means no match. They read only atom counts and elements.
pub(crate) fn passes_size_and_element_screen(
    query: &QueryMolecule,
    mol: &Molecule,
    config: &MatchConfig,
) -> bool {
    !(query.atoms.is_empty()
        || query.atoms.len() > mol.atom_count()
        || (config.max_visit_budget.is_none() && !element_counts_allow_match(query, mol)))
}

// Every signature bit is a necessary atom property. Hash collisions can only
// allow extra candidates; they never reject a possible embedding.
const FEATURE_MASKS: [u64; 8] = [
    0x100,
    0xff0000,
    0xff000000,
    0xff00000000,
    0xff | 0x100,
    0xff | 0xff0000,
    0xff | 0xff000000,
    0xff | 0xff00000000,
];

fn signature_bits(mask: u64, value: u64, signature: &mut [u64; 24]) {
    for (index, &feature) in FEATURE_MASKS.iter().enumerate() {
        if mask & feature == feature {
            let value = (value & feature).wrapping_mul(0x9e3779b97f4a7c15);
            let h = (value
                ^ value.rotate_right(23)
                ^ (index as u64).wrapping_mul(0x517cc1b727220a95)) as usize
                & 511;
            signature[h / 64] |= 1u64 << (h % 64);
        }
    }
}

pub(super) fn query_atom_signature(query: &QueryMolecule) -> [u64; 24] {
    let mut signature = [0; 24];
    for atom in &query.atoms {
        let (mask, value, _) = super::set::atom_label(&atom.query);
        signature_bits(mask, value, &mut signature);
    }
    for bond in &query.bonds {
        let a = implied_atomic_number(&query.atoms[bond.atom1].query);
        let b = implied_atomic_number(&query.atoms[bond.atom2].query);
        if let (Some(a), Some(b)) = (a, b) {
            bond_signature(a, b, &mut signature);
        }
    }
    for (center, adjacent) in query.adj.iter().enumerate() {
        let Some(middle) = implied_atomic_number(&query.atoms[center].query) else {
            continue;
        };
        for (i, &(_, left)) in adjacent.iter().enumerate() {
            let Some(a) = implied_atomic_number(&query.atoms[left].query) else {
                continue;
            };
            for &(_, right) in &adjacent[i + 1..] {
                if let Some(c) = implied_atomic_number(&query.atoms[right].query) {
                    path_signature(a, middle, c, &mut signature);
                }
            }
        }
    }
    signature
}

// An embedding maps every two-bond path onto a path with these elements.
fn path_signature(a: u8, middle: u8, c: u8, signature: &mut [u64; 24]) {
    if a == 0 || middle == 0 || c == 0 {
        return;
    }
    let (a, c) = (a.min(c) as u32, a.max(c) as u32);
    let key = ((a << 16) | ((middle as u32) << 8) | c).wrapping_mul(0x9e3779b9);
    let bit = (key ^ (key >> 16)) as usize & 511;
    signature[16 + bit / 64] |= 1u64 << (bit % 64);
}

// Every query bond must map to a target bond between the same elements.
fn bond_signature(a: u8, b: u8, signature: &mut [u64; 24]) {
    if a == 0 || b == 0 {
        return;
    }
    let (a, b) = (a.min(b) as u32, a.max(b) as u32);
    let key = ((a << 8) | b).wrapping_mul(0x9e3779b9);
    let bit = (key ^ (key >> 16)) as usize & 511;
    signature[8 + bit / 64] |= 1u64 << (bit % 64);
}

/// Bond and two-bond-path words (internal signature words 8..24) that
/// [`PreparedQuery`] requires of a target. Exposed for the Lean check in
/// `formal/graph`; not a stable API.
#[doc(hidden)]
pub fn query_bond_path_signature(query: &QueryMolecule) -> [u64; 16] {
    let signature = query_atom_signature(query);
    std::array::from_fn(|word| signature[8 + word])
}

/// Bond and two-bond-path words a target offers, in the format of
/// [`query_bond_path_signature`]. Not a stable API.
#[doc(hidden)]
pub fn target_bond_path_signature(mol: &Molecule) -> [u64; 16] {
    let signature = target_atom_signature(mol).signature;
    std::array::from_fn(|word| signature[8 + word])
}

/// Atom labels `(mask, value)` that [`PreparedQuery`] screens on, one per
/// query atom: the fields its top-level conjunction pins. Exposed for the Lean
/// check in `formal/graph`; not a stable API.
#[doc(hidden)]
pub fn query_atom_labels(query: &QueryMolecule) -> Vec<(u64, u64)> {
    query
        .atoms
        .iter()
        .map(|atom| {
            let (mask, value, _) = super::set::atom_label(&atom.query);
            (mask, value)
        })
        .collect()
}

/// Property word of each target atom, in the format of
/// [`query_atom_labels`]. Not a stable API.
#[doc(hidden)]
pub fn target_atom_props(mol: &Molecule) -> Vec<u64> {
    mol.atoms()
        .map(|(idx, _)| super::set::target_props(mol, idx))
        .collect()
}

/// Feature masks the atom-label words hash, in index order. Not a stable API.
#[doc(hidden)]
pub fn atom_label_features() -> [u64; 8] {
    FEATURE_MASKS
}

/// Atom-label words (internal signature words 0..8) that [`PreparedQuery`]
/// requires of a target. Not a stable API.
#[doc(hidden)]
pub fn query_atom_label_signature(query: &QueryMolecule) -> [u64; 8] {
    let signature = query_atom_signature(query);
    std::array::from_fn(|word| signature[word])
}

/// Atom-label words a target offers, in the format of
/// [`query_atom_label_signature`]. Not a stable API.
#[doc(hidden)]
pub fn target_atom_label_signature(mol: &Molecule) -> [u64; 8] {
    let signature = target_atom_signature(mol).signature;
    std::array::from_fn(|word| signature[word])
}

pub(super) struct TargetFeatures {
    pub signature: [u64; 24],
    pub atom_props: std::sync::Arc<Vec<u64>>,
}

pub(super) fn target_atom_signature(mol: &Molecule) -> TargetFeatures {
    let mut signature = [0; 24];
    let mut atom_props = Vec::with_capacity(mol.atom_count());
    for (idx, _) in mol.atoms() {
        let props = super::set::target_props(mol, idx);
        signature_bits(u64::MAX, props, &mut signature);
        atom_props.push(props);
    }
    for (_, bond) in mol.bonds() {
        let a = effective_atomic_number(mol.atom(bond.atom1));
        let b = effective_atomic_number(mol.atom(bond.atom2));
        bond_signature(a, b, &mut signature);
    }
    for (center, atom) in mol.atoms() {
        let middle = effective_atomic_number(atom);
        let neighbors = mol.neighbor_slice(center);
        for (i, &(left, _)) in neighbors.iter().enumerate() {
            let a = effective_atomic_number(mol.atom(left));
            for &(right, _) in &neighbors[i + 1..] {
                let c = effective_atomic_number(mol.atom(right));
                path_signature(a, middle, c, &mut signature);
            }
        }
    }
    TargetFeatures {
        signature,
        atom_props: std::sync::Arc::new(atom_props),
    }
}
