use crate::coords::{Coords3D, Point3};
use crate::shape_descriptors::jacobi3;
use chematic_core::{AtomIdx, Molecule};
use std::collections::HashSet;
use std::fmt;

/// Failure returned by the checked conformer-editing operations.
///
/// The variants mirror the preconditions of RDKit's `rdMolTransforms`
/// setters while keeping invalid indices and degenerate coordinates out of
/// panic paths in Rust, Python, and WebAssembly callers.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum MolTransformError {
    CoordinateCountMismatch { expected: usize, actual: usize },
    AtomIndexOutOfRange { atom: u32, atom_count: usize },
    NonFiniteCoordinates,
    NonFiniteCenter,
    NonFiniteTarget,
    NoAtomsSelected,
    AtomsNotBonded { atom1: u32, atom2: u32 },
    RingBond { atom1: u32, atom2: u32 },
    BothAngleBondsInRing,
    CoincidentAtoms { atom1: u32, atom2: u32 },
    CollinearAngle,
    UndefinedDihedral,
}

impl fmt::Display for MolTransformError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::CoordinateCountMismatch { expected, actual } => {
                write!(f, "expected {expected} coordinates, got {actual}")
            }
            Self::AtomIndexOutOfRange { atom, atom_count } => {
                write!(
                    f,
                    "atom index {atom} is out of range for {atom_count} atoms"
                )
            }
            Self::NonFiniteCoordinates => {
                write!(f, "coordinates must all be finite")
            }
            Self::NonFiniteCenter => write!(f, "canonicalization center must be finite"),
            Self::NonFiniteTarget => write!(f, "target value must be finite"),
            Self::NoAtomsSelected => {
                write!(f, "canonicalization requires at least one selected atom")
            }
            Self::AtomsNotBonded { atom1, atom2 } => {
                write!(f, "atoms {atom1} and {atom2} must be bonded")
            }
            Self::RingBond { atom1, atom2 } => {
                write!(f, "bond ({atom1},{atom2}) must not belong to a ring")
            }
            Self::BothAngleBondsInRing => {
                write!(f, "both bonds defining the angle must not belong to a ring")
            }
            Self::CoincidentAtoms { atom1, atom2 } => {
                write!(f, "atoms {atom1} and {atom2} have identical 3D coordinates")
            }
            Self::CollinearAngle => {
                write!(f, "angle rotation axis is undefined for collinear atoms")
            }
            Self::UndefinedDihedral => write!(f, "dihedral is undefined for collinear atoms"),
        }
    }
}

impl std::error::Error for MolTransformError {}

/// Rigid transform that places a conformer in its principal-axis frame.
///
/// `matrix` is a row-major 4x4 homogeneous transform. `eigenvalues` are the
/// covariance eigenvalues in ascending order, matching RDKit's documented
/// `ComputeCanonicalTransform` order. Eigenvector signs are solver-dependent,
/// and repeated eigenvalues make the basis inside the degenerate subspace
/// non-unique. Geometrically equivalent canonical frames can therefore differ
/// by a proper rotation across platforms or libraries.
#[derive(Clone, Debug, PartialEq)]
pub struct CanonicalTransform {
    pub matrix: [[f64; 4]; 4],
    pub eigenvalues: [f64; 3],
}

// Checked APIs must not silently turn overflowing intermediates into a
// plausible angle or an arbitrary stereochemical sign.
fn validate_angle_arithmetic(
    coords: &Coords3D,
    a: AtomIdx,
    center: AtomIdx,
    b: AtomIdx,
) -> Result<(), MolTransformError> {
    let va = coords.get(a).sub(&coords.get(center));
    let vb = coords.get(b).sub(&coords.get(center));
    let na = va.norm();
    let nb = vb.norm();
    if !va.is_finite()
        || !vb.is_finite()
        || !na.is_finite()
        || !nb.is_finite()
        || !(na * nb).is_finite()
        || !va.dot(&vb).is_finite()
    {
        return Err(MolTransformError::NonFiniteCoordinates);
    }
    Ok(())
}

fn validate_dihedral_arithmetic(
    coords: &Coords3D,
    a: AtomIdx,
    b: AtomIdx,
    c: AtomIdx,
    d: AtomIdx,
) -> Result<(), MolTransformError> {
    let b1 = coords.get(a).sub(&coords.get(b));
    let b2 = coords.get(c).sub(&coords.get(b));
    let b3 = coords.get(d).sub(&coords.get(c));
    let n1 = b1.cross(&b2);
    let n2 = b3.cross(&b2);
    let d1 = n1.norm();
    let d2 = n2.norm();
    if !b1.is_finite()
        || !b2.is_finite()
        || !b3.is_finite()
        || !n1.is_finite()
        || !n2.is_finite()
        || !d1.is_finite()
        || !d2.is_finite()
        || !(d1 * d2).is_finite()
        || !n1.dot(&n2).is_finite()
        || !n1.cross(&n2).dot(&b2).is_finite()
    {
        return Err(MolTransformError::NonFiniteCoordinates);
    }
    Ok(())
}

/// Get bond length in Ångströms between atoms a and b.
pub fn get_bond_length(coords: &Coords3D, a: AtomIdx, b: AtomIdx) -> f64 {
    coords.get(a).distance(&coords.get(b))
}

/// Checked bond-length measurement for external bindings.
pub fn try_get_bond_length(
    coords: &Coords3D,
    mol: &Molecule,
    a: AtomIdx,
    b: AtomIdx,
) -> Result<f64, MolTransformError> {
    validate_coords_and_atoms(coords, mol, &[a, b])?;
    let length = get_bond_length(coords, a, b);
    if !length.is_finite() {
        return Err(MolTransformError::NonFiniteCoordinates);
    }
    Ok(length)
}

/// Get bond angle A—Center—B in radians.
pub fn get_bond_angle(coords: &Coords3D, a: AtomIdx, center: AtomIdx, b: AtomIdx) -> f64 {
    super::constraints::compute_angle(coords, a, center, b)
}

/// Get bond angle A—Center—B in degrees.
pub fn get_bond_angle_deg(coords: &Coords3D, a: AtomIdx, center: AtomIdx, b: AtomIdx) -> f64 {
    get_bond_angle(coords, a, center, b).to_degrees()
}

/// Checked angle measurement in degrees for external bindings.
pub fn try_get_bond_angle_deg(
    coords: &Coords3D,
    mol: &Molecule,
    a: AtomIdx,
    center: AtomIdx,
    b: AtomIdx,
) -> Result<f64, MolTransformError> {
    validate_coords_and_atoms(coords, mol, &[a, center, b])?;
    if coords.get(a).distance(&coords.get(center)) <= 1e-8 {
        return Err(MolTransformError::CoincidentAtoms {
            atom1: a.0,
            atom2: center.0,
        });
    }
    if coords.get(center).distance(&coords.get(b)) <= 1e-8 {
        return Err(MolTransformError::CoincidentAtoms {
            atom1: center.0,
            atom2: b.0,
        });
    }
    validate_angle_arithmetic(coords, a, center, b)?;
    let angle = get_bond_angle_deg(coords, a, center, b);
    if !angle.is_finite() {
        return Err(MolTransformError::NonFiniteCoordinates);
    }
    Ok(angle)
}

/// Set the distance between bonded atoms `fixed` and `moved`.
///
/// Atom `fixed` stays in place. Atom `moved` and every atom reachable on its
/// side of the bond are translated together, matching RDKit's
/// `SetBondLength` contract. Ring bonds are rejected because they do not have
/// a unique movable side.
pub fn set_bond_length(
    coords: &Coords3D,
    mol: &Molecule,
    fixed: AtomIdx,
    moved: AtomIdx,
    target_length: f64,
) -> Result<Coords3D, MolTransformError> {
    validate_transform_input(coords, mol, &[fixed, moved], target_length)?;
    let (bond_idx, _) = require_bond(mol, fixed, moved)?;
    if chematic_perception::ring_bond_flags_shared(mol)[bond_idx.0 as usize] {
        return Err(MolTransformError::RingBond {
            atom1: fixed.0,
            atom2: moved.0,
        });
    }

    let fixed_pos = coords.get(fixed);
    let moved_pos = coords.get(moved);
    let fixed_to_moved = moved_pos.sub(&fixed_pos);
    let current_length = fixed_to_moved.norm();
    if !current_length.is_finite() {
        return Err(MolTransformError::NonFiniteCoordinates);
    }
    if current_length <= 1e-8 {
        return Err(MolTransformError::CoincidentAtoms {
            atom1: fixed.0,
            atom2: moved.0,
        });
    }

    let translation = fixed_to_moved.scale(target_length / current_length - 1.0);
    let mut result = coords.clone();
    for atom in find_rotated_atoms(mol, fixed, moved) {
        result.set(atom, coords.get(atom).add(&translation));
    }
    if !result.is_finite() {
        return Err(MolTransformError::NonFiniteCoordinates);
    }
    Ok(result)
}

/// Set angle `a-center-moved` in radians.
///
/// `a` and `center` remain fixed. `moved` and every atom on its side of the
/// `center-moved` bond are rotated together, matching RDKit's `SetAngleRad`
/// contract. If both angle bonds are ring bonds there is no independent side
/// to rotate and the operation is rejected.
pub fn set_bond_angle(
    coords: &Coords3D,
    mol: &Molecule,
    a: AtomIdx,
    center: AtomIdx,
    moved: AtomIdx,
    target_angle: f64,
) -> Result<Coords3D, MolTransformError> {
    validate_transform_input(coords, mol, &[a, center, moved], target_angle)?;
    let (first_bond, _) = require_bond(mol, a, center)?;
    let (second_bond, _) = require_bond(mol, center, moved)?;
    let ring_bonds = chematic_perception::ring_bond_flags_shared(mol);
    if ring_bonds[first_bond.0 as usize] && ring_bonds[second_bond.0 as usize] {
        return Err(MolTransformError::BothAngleBondsInRing);
    }

    let center_pos = coords.get(center);
    let center_to_a = coords.get(a).sub(&center_pos);
    let center_to_moved = coords.get(moved).sub(&center_pos);
    if center_to_a.norm() <= 1e-8 {
        return Err(MolTransformError::CoincidentAtoms {
            atom1: a.0,
            atom2: center.0,
        });
    }
    if center_to_moved.norm() <= 1e-8 {
        return Err(MolTransformError::CoincidentAtoms {
            atom1: center.0,
            atom2: moved.0,
        });
    }

    validate_angle_arithmetic(coords, a, center, moved)?;
    let current_angle = get_bond_angle(coords, a, center, moved);
    if !current_angle.is_finite() {
        return Err(MolTransformError::NonFiniteCoordinates);
    }
    let delta = target_angle - current_angle;
    if delta.abs() <= f64::EPSILON {
        return Ok(coords.clone());
    }
    let cross = center_to_a.cross(&center_to_moved);
    if !cross.is_finite() {
        return Err(MolTransformError::NonFiniteCoordinates);
    }
    let axis = cross
        .try_normalize()
        .ok_or(MolTransformError::CollinearAngle)?;

    let mut result = coords.clone();
    for atom in find_rotated_atoms(mol, center, moved) {
        let relative = coords.get(atom).sub(&center_pos);
        let rotated = super::dg::rotate_around_axis(relative, axis, delta);
        result.set(atom, center_pos.add(&rotated));
    }
    if !result.is_finite() {
        return Err(MolTransformError::NonFiniteCoordinates);
    }
    Ok(result)
}

/// Get dihedral angle A—B—C—D in radians.
/// Returns None if any three atoms are collinear.
pub fn get_dihedral(
    coords: &Coords3D,
    a: AtomIdx,
    b: AtomIdx,
    c: AtomIdx,
    d: AtomIdx,
) -> Option<f64> {
    let pa = coords.get(a);
    let pb = coords.get(b);
    let pc = coords.get(c);
    let pd = coords.get(d);
    super::stereo3d::dihedral(pb, pc, pa, pd)
}

/// Get dihedral angle A—B—C—D in degrees.
pub fn get_dihedral_deg(
    coords: &Coords3D,
    a: AtomIdx,
    b: AtomIdx,
    c: AtomIdx,
    d: AtomIdx,
) -> Option<f64> {
    get_dihedral(coords, a, b, c, d).map(|rad| rad.to_degrees())
}

/// Checked dihedral measurement in degrees for external bindings.
pub fn try_get_dihedral_deg(
    coords: &Coords3D,
    mol: &Molecule,
    a: AtomIdx,
    b: AtomIdx,
    c: AtomIdx,
    d: AtomIdx,
) -> Result<f64, MolTransformError> {
    validate_coords_and_atoms(coords, mol, &[a, b, c, d])?;
    for (first, second) in [(a, b), (b, c), (c, d)] {
        if coords.get(first).distance(&coords.get(second)) <= 1e-8 {
            return Err(MolTransformError::CoincidentAtoms {
                atom1: first.0,
                atom2: second.0,
            });
        }
    }
    validate_dihedral_arithmetic(coords, a, b, c, d)?;
    let value = get_dihedral_deg(coords, a, b, c, d).ok_or(MolTransformError::UndefinedDihedral)?;
    if !value.is_finite() {
        return Err(MolTransformError::NonFiniteCoordinates);
    }
    Ok(value)
}

/// Compute centroid (center of mass) of all atoms.
pub fn compute_centroid(coords: &Coords3D) -> [f64; 3] {
    let all_coords: Vec<[f64; 3]> = (0..coords.atom_count())
        .map(|i| {
            let p = coords.get(AtomIdx(i as u32));
            [p.x, p.y, p.z]
        })
        .collect();
    super::usr::centroid(&all_coords)
}

/// Compute the rigid transform that aligns a conformer with its principal axes.
///
/// This follows RDKit's `ComputeCanonicalTransform` geometry contract: the
/// selected center is moved to the origin, the largest covariance axis is
/// placed on x, the next on y, and the smallest on z. The returned rotation is
/// always right-handed, so applying it cannot invert stereochemistry.
///
/// When `center` is `None`, the unweighted centroid of the selected atoms is
/// used. Hydrogen atoms are omitted from both the centroid and covariance when
/// `ignore_hydrogens` is true. `normalize_covariance` scales eigenvalues by the
/// selected atom count but does not change the transform.
pub fn compute_canonical_transform(
    coords: &Coords3D,
    mol: &Molecule,
    center: Option<[f64; 3]>,
    normalize_covariance: bool,
    ignore_hydrogens: bool,
) -> Result<CanonicalTransform, MolTransformError> {
    validate_coords_and_atoms(coords, mol, &[])?;

    let selected: Vec<AtomIdx> = mol
        .atoms()
        .filter_map(|(idx, atom)| {
            (!ignore_hydrogens || atom.element.atomic_number() != 1).then_some(idx)
        })
        .collect();
    if selected.is_empty() {
        return Err(MolTransformError::NoAtomsSelected);
    }

    let center = match center {
        Some(center) => {
            if center.iter().any(|value| !value.is_finite()) {
                return Err(MolTransformError::NonFiniteCenter);
            }
            center
        }
        None => {
            let inverse_count = 1.0 / selected.len() as f64;
            let mut centroid = [0.0; 3];
            for &idx in &selected {
                let point = coords.get(idx);
                centroid[0] += point.x;
                centroid[1] += point.y;
                centroid[2] += point.z;
            }
            for component in &mut centroid {
                *component *= inverse_count;
            }
            centroid
        }
    };

    if center.iter().any(|value| !value.is_finite()) {
        return Err(MolTransformError::NonFiniteCoordinates);
    }
    let mut covariance = [[0.0; 3]; 3];
    for &idx in &selected {
        let point = coords.get(idx);
        let delta = [
            point.x - center[0],
            point.y - center[1],
            point.z - center[2],
        ];
        for row in 0..3 {
            for col in row..3 {
                covariance[row][col] += delta[row] * delta[col];
            }
        }
    }
    covariance[1][0] = covariance[0][1];
    covariance[2][0] = covariance[0][2];
    covariance[2][1] = covariance[1][2];
    if normalize_covariance {
        let inverse_count = 1.0 / selected.len() as f64;
        for row in &mut covariance {
            for value in row {
                *value *= inverse_count;
            }
        }
    }

    if covariance.iter().flatten().any(|value| !value.is_finite()) {
        return Err(MolTransformError::NonFiniteCoordinates);
    }
    let (eigenvalues, eigenvectors) = jacobi3(covariance);
    let mut matrix = [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ];

    if selected.len() > 1 {
        // jacobi3 returns ascending eigenpairs; the canonical frame uses the
        // largest axis first, matching RDKit's row-major transform.
        for (row, eigenvector_column) in [2usize, 1, 0].into_iter().enumerate() {
            for col in 0..3 {
                matrix[row][col] = eigenvectors[col][eigenvector_column];
            }
        }
        if rotation_determinant(&matrix) < 0.0 {
            for value in &mut matrix[2][..3] {
                *value = -*value;
            }
        }
    }

    for row in 0..3 {
        matrix[row][3] =
            -(matrix[row][0] * center[0] + matrix[row][1] * center[1] + matrix[row][2] * center[2]);
    }

    if matrix
        .iter()
        .flatten()
        .chain(eigenvalues.iter())
        .any(|value| !value.is_finite())
    {
        return Err(MolTransformError::NonFiniteCoordinates);
    }
    Ok(CanonicalTransform {
        matrix,
        eigenvalues,
    })
}

/// Return a copy of `coords` in the principal-axis frame.
pub fn canonicalize_conformer(
    coords: &Coords3D,
    mol: &Molecule,
    center: Option<[f64; 3]>,
    normalize_covariance: bool,
    ignore_hydrogens: bool,
) -> Result<Coords3D, MolTransformError> {
    let transform =
        compute_canonical_transform(coords, mol, center, normalize_covariance, ignore_hydrogens)?;
    let transformed = transform_conformer(coords, &transform.matrix);
    if !transformed.is_finite() {
        return Err(MolTransformError::NonFiniteCoordinates);
    }
    Ok(transformed)
}

fn rotation_determinant(matrix: &[[f64; 4]; 4]) -> f64 {
    matrix[0][0] * (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1])
        - matrix[0][1] * (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0])
        + matrix[0][2] * (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0])
}

/// Set dihedral angle A—B—C—D to target_angle (radians) by rotating the B-C bond.
/// Returns new Coords3D with atoms on the C side of the bond rotated.
pub fn set_dihedral(
    coords: &Coords3D,
    mol: &Molecule,
    a: AtomIdx,
    b: AtomIdx,
    c: AtomIdx,
    d: AtomIdx,
    target_angle: f64,
) -> Coords3D {
    try_set_dihedral(coords, mol, a, b, c, d, target_angle).unwrap_or_else(|_| coords.clone())
}

/// Checked counterpart to [`set_dihedral`], matching RDKit's requirement
/// that the central bond exists and is not part of a ring.
pub fn try_set_dihedral(
    coords: &Coords3D,
    mol: &Molecule,
    a: AtomIdx,
    b: AtomIdx,
    c: AtomIdx,
    d: AtomIdx,
    target_angle: f64,
) -> Result<Coords3D, MolTransformError> {
    validate_transform_input(coords, mol, &[a, b, c, d], target_angle)?;
    let (central_bond, _) = require_bond(mol, b, c)?;
    if chematic_perception::ring_bond_flags_shared(mol)[central_bond.0 as usize] {
        return Err(MolTransformError::RingBond {
            atom1: b.0,
            atom2: c.0,
        });
    }
    validate_dihedral_arithmetic(coords, a, b, c, d)?;
    let current = get_dihedral(coords, a, b, c, d).ok_or(MolTransformError::UndefinedDihedral)?;
    if !current.is_finite() {
        return Err(MolTransformError::NonFiniteCoordinates);
    }

    let delta = target_angle - current;
    let pb = coords.get(b);
    let pc = coords.get(c);

    let axis = pc
        .sub(&pb)
        .try_normalize()
        .ok_or(MolTransformError::NonFiniteCoordinates)?;

    let mut new_coords = coords.clone();

    // Find atoms on the C side of the B-C bond.
    let rotated = find_rotated_atoms(mol, b, c);

    // Rotate C-side atoms around the B-C axis. Atom C lies on the axis and is unchanged.
    for idx in rotated {
        let p = coords.get(idx);
        let relative = p.sub(&pc);
        let rotated_relative = super::dg::rotate_around_axis(relative, axis, delta);
        let new_p = pc.add(&rotated_relative);
        new_coords.set(idx, new_p);
    }

    if !new_coords.is_finite() {
        return Err(MolTransformError::NonFiniteCoordinates);
    }
    Ok(new_coords)
}

fn validate_transform_input(
    coords: &Coords3D,
    mol: &Molecule,
    atoms: &[AtomIdx],
    target: f64,
) -> Result<(), MolTransformError> {
    validate_coords_and_atoms(coords, mol, atoms)?;
    if !target.is_finite() {
        return Err(MolTransformError::NonFiniteTarget);
    }
    Ok(())
}

fn validate_coords_and_atoms(
    coords: &Coords3D,
    mol: &Molecule,
    atoms: &[AtomIdx],
) -> Result<(), MolTransformError> {
    if coords.atom_count() != mol.atom_count() {
        return Err(MolTransformError::CoordinateCountMismatch {
            expected: mol.atom_count(),
            actual: coords.atom_count(),
        });
    }
    for &atom in atoms {
        if atom.0 as usize >= mol.atom_count() {
            return Err(MolTransformError::AtomIndexOutOfRange {
                atom: atom.0,
                atom_count: mol.atom_count(),
            });
        }
    }
    if !coords.is_finite() {
        return Err(MolTransformError::NonFiniteCoordinates);
    }
    Ok(())
}

fn require_bond(
    mol: &Molecule,
    a: AtomIdx,
    b: AtomIdx,
) -> Result<(chematic_core::BondIdx, &chematic_core::BondEntry), MolTransformError> {
    mol.bond_between(a, b)
        .ok_or(MolTransformError::AtomsNotBonded {
            atom1: a.0,
            atom2: b.0,
        })
}

/// Center conformer on origin by translating centroid to (0, 0, 0).
pub fn center_on_origin(coords: &Coords3D) -> Coords3D {
    let [cx, cy, cz] = compute_centroid(coords);
    let mut result = coords.clone();
    for i in 0..coords.atom_count() {
        let idx = AtomIdx(i as u32);
        let p = coords.get(idx);
        result.set(
            idx,
            Point3 {
                x: p.x - cx,
                y: p.y - cy,
                z: p.z - cz,
            },
        );
    }
    result
}

/// Apply 4×4 homogeneous transformation matrix to all atom positions.
pub fn transform_conformer(coords: &Coords3D, matrix: &[[f64; 4]; 4]) -> Coords3D {
    let mut result = coords.clone();
    for i in 0..coords.atom_count() {
        let idx = AtomIdx(i as u32);
        let p = coords.get(idx);

        let x = matrix[0][0] * p.x + matrix[0][1] * p.y + matrix[0][2] * p.z + matrix[0][3];
        let y = matrix[1][0] * p.x + matrix[1][1] * p.y + matrix[1][2] * p.z + matrix[1][3];
        let z = matrix[2][0] * p.x + matrix[2][1] * p.y + matrix[2][2] * p.z + matrix[2][3];

        result.set(idx, Point3 { x, y, z });
    }
    result
}

/// Find all atoms in the subtree rooted at `target` when coming from `parent`.
fn find_rotated_atoms(mol: &Molecule, parent: AtomIdx, target: AtomIdx) -> Vec<AtomIdx> {
    let mut result = vec![target];
    let mut visited = HashSet::from([target]);
    let mut stack = vec![target];

    while let Some(current) = stack.pop() {
        for (neighbor, _) in mol.neighbors(current) {
            if neighbor != parent && visited.insert(neighbor) {
                result.push(neighbor);
                stack.push(neighbor);
            }
        }
    }
    result
}

#[cfg(test)]
#[path = "mol_transforms_tests.rs"]
mod tests;
