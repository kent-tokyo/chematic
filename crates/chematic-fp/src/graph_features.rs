//! Versioned, model-independent molecular graph features.
//! This schema preserves stored graph properties; it does not assign CIP or
//! infer implicit hydrogens. See the schema constants and field docs.
use chematic_core::{BondOrder, Molecule};

pub const SCHEMA_VERSION: &str = "chematic-graph-v1";
pub const ATOM_COLUMNS: [&str; 6] = [
    "atomic_number",
    "isotope",
    "formal_charge",
    "aromatic",
    "explicit_hydrogens",
    "degree",
];
pub const BOND_COLUMNS: [&str; 2] = ["bond_type", "stored_direction"];

#[derive(Debug, Clone, Copy)]
pub struct GraphLimits {
    pub max_molecules: usize,
    pub max_atoms: usize,
    pub max_directed_edges: usize,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum GraphError {
    MoleculeLimit,
    AtomLimit,
    EdgeLimit,
}
impl std::fmt::Display for GraphError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "graph features: {self:?}")
    }
}
impl std::error::Error for GraphError {}

/// Concatenated molecules. `graph_ptr` has length molecule count + 1.
/// `edge_index` uses indices into `atom_features`; `edge_features` has one
/// row per directed edge. No edges cross molecule boundaries.
#[derive(Debug)]
pub struct GraphBatch {
    pub atom_features: Vec<[i64; 6]>,
    pub edge_index: Vec<[usize; 2]>,
    pub edge_features: Vec<[i64; 2]>,
    pub graph_ptr: Vec<usize>,
}

/// Encode the stored bond enum without silently collapsing query or dative bonds.
fn bond_type(order: BondOrder) -> i64 {
    match order {
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Quadruple => 4,
        BondOrder::Aromatic => 5,
        BondOrder::Up => 6,
        BondOrder::Down => 7,
        BondOrder::Zero => 8,
        BondOrder::Dative => 9,
        BondOrder::QueryAny => 10,
        BondOrder::QuerySingleOrDouble => 11,
        BondOrder::QuerySingleOrAromatic => 12,
        BondOrder::QueryDoubleOrAromatic => 13,
    }
}

/// Batch stored atom and bond properties under explicit size limits.
/// Each bond yields two edges ordered by `(source, target, bond index)`.
/// `stored_direction` is +1 for atom1→atom2, -1 in reverse for dative and
/// directional Up/Down bonds, otherwise 0. This records stored orientation;
/// it is not an assigned stereochemical descriptor.
pub fn graph_batch(molecules: &[&Molecule], limits: GraphLimits) -> Result<GraphBatch, GraphError> {
    if molecules.len() > limits.max_molecules {
        return Err(GraphError::MoleculeLimit);
    }
    let mut atoms = 0usize;
    let mut edges = 0usize;
    for molecule in molecules {
        atoms = atoms
            .checked_add(molecule.atom_count())
            .ok_or(GraphError::AtomLimit)?;
        if atoms > limits.max_atoms {
            return Err(GraphError::AtomLimit);
        }
        edges = molecule
            .bond_count()
            .checked_mul(2)
            .and_then(|n| edges.checked_add(n))
            .ok_or(GraphError::EdgeLimit)?;
        if edges > limits.max_directed_edges {
            return Err(GraphError::EdgeLimit);
        }
    }
    let mut result = GraphBatch {
        atom_features: Vec::with_capacity(atoms),
        edge_index: Vec::with_capacity(edges),
        edge_features: Vec::with_capacity(edges),
        graph_ptr: Vec::with_capacity(molecules.len() + 1),
    };
    result.graph_ptr.push(0);
    for molecule in molecules {
        let offset = result.atom_features.len();
        for (idx, atom) in molecule.atoms() {
            result.atom_features.push([
                if atom.wildcard {
                    0
                } else {
                    i64::from(atom.element.atomic_number())
                },
                i64::from(atom.isotope.unwrap_or(0)),
                i64::from(atom.charge),
                i64::from(atom.aromatic),
                atom.hydrogen_count.map(i64::from).unwrap_or(-1),
                molecule.degree(idx) as i64,
            ]);
        }
        let mut local = Vec::with_capacity(molecule.bond_count() * 2);
        for (idx, bond) in molecule.bonds() {
            let a = offset + bond.atom1.0 as usize;
            let b = offset + bond.atom2.0 as usize;
            let directional = matches!(
                bond.order,
                BondOrder::Dative | BondOrder::Up | BondOrder::Down
            );
            let code = bond_type(bond.order);
            local.push((a, b, idx.0, [code, i64::from(directional)]));
            local.push((b, a, idx.0, [code, -i64::from(directional)]));
        }
        local.sort_unstable_by_key(|&(a, b, i, _)| (a, b, i));
        for (a, b, _, features) in local {
            result.edge_index.push([a, b]);
            result.edge_features.push(features);
        }
        result.graph_ptr.push(result.atom_features.len());
    }
    Ok(result)
}
