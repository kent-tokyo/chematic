//! Solvent-Accessible Surface Area (SASA) calculation using Shrake-Rupley algorithm.
//!
//! B8: 3D SASA Descriptor
//!
//! Provides efficient SASA calculation for 3D molecular structures from distance geometry (A3).
//! SASA is the surface area of a molecule that is accessible to a solvent probe (typically water).
//! Useful for:
//! - Molecular property prediction (solubility, binding affinity)
//! - Descriptor calculation for ML models
//! - Comparison with RDKit calculations
//!
//! Default parameters: probe_radius=1.4 Å (water), sphere_points=100 (speed/accuracy trade-off)

use crate::fmath::DetMath;
use chematic_core::{AtomIdx, Molecule};
#[allow(unused_imports)]
use wide::{CmpGt, CmpLt, f32x4};

use crate::coords::{Coords3D, Point3};
use crate::dg::generate_coords;

// Fibonacci directions for the default 100-point sphere.
include!("sasa_default_sphere.rs");

const fn packed_directions() -> [(wide::f32x4, wide::f32x4, wide::f32x4); 100] {
    let zero = wide::f32x4::new([0.0; 4]);
    let mut output = [(zero, zero, zero); 100];
    let mut i = 0;
    while i < 100 {
        let p = DEFAULT_SPHERE_DIRECTIONS[i];
        output[i] = (
            wide::f32x4::new([p.x as f32; 4]),
            wide::f32x4::new([p.y as f32; 4]),
            wide::f32x4::new([p.z as f32; 4]),
        );
        i += 1;
    }
    output
}
static PACKED: [(wide::f32x4, wide::f32x4, wide::f32x4); 100] = packed_directions();
/// Standard Bondi VDW radii (Ångströms) from Bondi 1964.
fn bondi_vdw_radius(atomic_number: u8) -> f64 {
    match atomic_number {
        1 => 1.20,  // H
        6 => 1.70,  // C
        7 => 1.55,  // N
        8 => 1.52,  // O
        9 => 1.47,  // F
        15 => 1.80, // P
        16 => 1.80, // S
        17 => 1.75, // Cl
        35 => 1.85, // Br
        53 => 1.98, // I
        _ => 1.70,  // default fallback
    }
}

/// Calculate SASA with default parameters (RDKit-compatible).
///
/// Convenience function using standard parameters:
/// - probe_radius = 1.4 Ångströms (water)
/// - sphere_points = 100 (good balance of speed/accuracy)
///
/// # Arguments
/// - `mol`: molecule (for atom properties)
/// - `coords`: 3D coordinates (from distance geometry or force field)
///
/// # Returns
/// Total SASA in Ų (square Ångströms)
pub fn sasa(mol: &Molecule, coords: &Coords3D) -> f64 {
    shrake_rupley_sasa(mol, coords, 1.4, 100)
}

/// Calculate per-atom SASA with default parameters.
///
/// # Arguments
/// - `mol`: molecule (for atom properties)
/// - `coords`: 3D coordinates
///
/// # Returns
/// Vector of SASA values (one per atom) in Ų
pub fn sasa_per_atom_default(mol: &Molecule, coords: &Coords3D) -> Vec<f64> {
    sasa_per_atom(mol, coords, 1.4, 100)
}

/// Calculate SASA from SMILES string with distance geometry.
///
/// Generates 3D coordinates using distance geometry, then calculates SASA.
/// Useful for quick SASA calculations without pre-computed coordinates.
///
/// # Arguments
/// - `mol`: molecule
///
/// # Returns
/// Total SASA in Ų, or error if coordinate generation fails
pub fn sasa_from_dg(mol: &Molecule) -> Result<f64, String> {
    let coords = generate_coords(mol);
    Ok(sasa(mol, &coords))
}

/// Calculate per-atom SASA from distance geometry coordinates.
pub fn sasa_per_atom_from_dg(mol: &Molecule) -> Result<Vec<f64>, String> {
    let coords = generate_coords(mol);
    Ok(sasa_per_atom_default(mol, &coords))
}

/// Calculate Solvent-Accessible Surface Area (SASA) using Shrake-Rupley algorithm.
///
/// The algorithm places points on a sphere around each atom (van der Waals radius + probe radius).
/// Points are tested for occlusion by neighboring atoms. The exposed surface area is proportional
/// to the number of exposed sphere points.
///
/// # Arguments
/// - `mol`: molecule (for atom properties)
/// - `coords`: 3D coordinates
/// - `probe_radius`: probe radius in Ångströms (default ~1.4 Å for water)
/// - `sphere_points`: number of points to sample per atom (typically 100 or more)
///
/// # Returns
/// Total SASA in Ų (square Ångströms)
pub fn shrake_rupley_sasa(
    mol: &Molecule,
    coords: &Coords3D,
    probe_radius: f64,
    sphere_points: usize,
) -> f64 {
    if mol.atom_count() == 0 {
        return 0.0;
    }

    let generated;
    let directions = if sphere_points == 100 {
        &DEFAULT_SPHERE_DIRECTIONS[..]
    } else {
        generated = generate_sphere_points(Point3::new(0.0, 0.0, 0.0), 1.0, sphere_points);
        &generated
    };
    let atoms = sasa_atoms(mol, coords, probe_radius);
    let proximity = SasaProximity::new(&atoms);
    let mut total_sasa = 0.0;

    for i in 0..mol.atom_count() {
        let (pos_i, radius_i) = atoms[i];

        // Generate sphere points around atom i
        let exposed_count =
            count_exposed_points(&atoms, pos_i, i, radius_i, directions, proximity.as_ref());

        // Surface area proportional to exposed fraction of sphere
        let sphere_area = 4.0 * std::f64::consts::PI * radius_i * radius_i;
        let atom_sasa = (exposed_count as f64 / sphere_points as f64) * sphere_area;
        total_sasa += atom_sasa;
    }

    total_sasa
}

/// Calculate per-atom Solvent-Accessible Surface Area.
///
/// Returns a vector of SASA values, one per atom, in square Ångströms.
pub fn sasa_per_atom(
    mol: &Molecule,
    coords: &Coords3D,
    probe_radius: f64,
    sphere_points: usize,
) -> Vec<f64> {
    sasa_per_atom_from_atoms(mol, sasa_atoms(mol, coords, probe_radius), sphere_points)
}

/// Per-atom SASA over validated row-major coordinate arrays.
pub fn sasa_per_atom_arrays(
    mol: &Molecule,
    coords: &[[f64; 3]],
    probe_radius: f64,
    sphere_points: usize,
) -> Vec<f64> {
    let atoms = (0..mol.atom_count())
        .map(|i| {
            let xyz = coords[i];
            let idx = AtomIdx(i as u32);
            (
                Point3::new(xyz[0], xyz[1], xyz[2]),
                bondi_vdw_radius(mol.atom(idx).element.atomic_number()) + probe_radius,
            )
        })
        .collect();
    sasa_per_atom_from_atoms(mol, atoms, sphere_points)
}

fn sasa_per_atom_from_atoms(
    mol: &Molecule,
    atoms: Vec<(Point3, f64)>,
    sphere_points: usize,
) -> Vec<f64> {
    let generated;
    let directions = if sphere_points == 100 {
        &DEFAULT_SPHERE_DIRECTIONS[..]
    } else {
        generated = generate_sphere_points(Point3::new(0.0, 0.0, 0.0), 1.0, sphere_points);
        &generated
    };
    let proximity = SasaProximity::new(&atoms);
    let mut sasa_values = vec![0.0; mol.atom_count()];

    for i in 0..mol.atom_count() {
        let (pos_i, radius_i) = atoms[i];

        let exposed_count =
            count_exposed_points(&atoms, pos_i, i, radius_i, directions, proximity.as_ref());

        let sphere_area = 4.0 * std::f64::consts::PI * radius_i * radius_i;
        sasa_values[i] = (exposed_count as f64 / sphere_points as f64) * sphere_area;
    }

    sasa_values
}

fn sasa_atoms(mol: &Molecule, coords: &Coords3D, probe_radius: f64) -> Vec<(Point3, f64)> {
    (0..mol.atom_count())
        .map(|i| {
            let idx = AtomIdx(i as u32);
            (
                coords.get(idx),
                bondi_vdw_radius(mol.atom(idx).element.atomic_number()) + probe_radius,
            )
        })
        .collect()
}

// For ordinary-sized molecules, compute each center distance only once. The
// fixed-size bitsets keep the extra working memory bounded; larger molecules
// retain the original per-atom proximity scan.
struct SasaProximity {
    masks: [u64; 64],
    max_coord: f64,
    max_radius: f64,
    finite: bool,
}

impl SasaProximity {
    fn new(atoms: &[(Point3, f64)]) -> Option<Self> {
        if atoms.len() < 8 || atoms.len() > 64 {
            return None;
        }
        let mut result = Self {
            masks: [0; 64],
            max_coord: 0.0,
            max_radius: 0.0,
            finite: true,
        };
        for &(p, r) in atoms {
            result.finite &= p.is_finite() && r.is_finite();
            result.max_coord = result
                .max_coord
                .max(p.x.abs())
                .max(p.y.abs())
                .max(p.z.abs());
            result.max_radius = result.max_radius.max(r.abs());
        }
        for i in 0..atoms.len() {
            for j in i + 1..atoms.len() {
                let (a, ar) = atoms[i];
                let (b, br) = atoms[j];
                let limit = ar.abs() + br.abs() + 1e-5 + result.max_coord * (8.0 * f64::EPSILON);
                let dx = a.x - b.x;
                let dy = a.y - b.y;
                let dz = a.z - b.z;
                let d2 = dx * dx + dy * dy + dz * dz;
                if !result.finite || !limit.is_finite() || !d2.is_finite() || d2 <= limit * limit {
                    result.masks[i] |= 1u64 << j;
                    result.masks[j] |= 1u64 << i;
                }
            }
        }
        Some(result)
    }
}

// Keep indices for the rare exact fallback instead of copying positions.
type Occluder = (usize, f32, f32, f32, f32, f32, f64);
type Occluders = smallvec::SmallVec<[Occluder; 32]>;
type OccluderPack = (f32x4, f32x4, f32x4, f32x4, f32x4, usize, usize);

/// Neighbors that may occlude points of `atom_idx`, with conservative
/// float bounds; the two most likely occluders come first.
fn likely_occluders(
    atoms: &[(Point3, f64)],
    atom_pos: Point3,
    atom_idx: usize,
    atom_radius: f64,
    directions: &[Point3],
    proximity: Option<&SasaProximity>,
) -> Occluders {
    // A shared bound is conservative for every retained neighbor: its center
    // distance is at most the largest proximity limit. Non-finite bounds
    // force the exact distance check below.
    let shared = proximity.map(|p| {
        let radius = atom_radius.abs();
        let limit = radius + p.max_radius + 1e-5 + p.max_coord * (8.0 * f64::EPSILON);
        let base = limit * limit + radius * radius;
        let cutoff = (p.max_radius + 1e-6) * (p.max_radius + 1e-6) + base;
        let coefficients = 6.0 * radius * limit;
        let margin = (base + cutoff + coefficients + 1.0) * 1e-11
            + p.max_coord * (1.0 + radius) * 64.0 * f64::EPSILON;
        let extra = (coefficients + 2.0 * cutoff + 2.0 * margin + 1.0) * 1e-5;
        (margin, extra, p.finite)
    });
    let mut remaining = proximity.map(|p| p.masks[atom_idx]);
    let mut cursor = 0;
    let candidates = std::iter::from_fn(|| {
        if let Some(bits) = remaining.as_mut() {
            if *bits == 0 {
                return None;
            }
            let j = bits.trailing_zeros() as usize;
            *bits &= *bits - 1;
            return Some((j, atoms[j]));
        }
        while cursor < atoms.len() {
            let j = cursor;
            cursor += 1;
            if j == atom_idx {
                continue;
            }
            let (pos, radius) = atoms[j];
            if may_touch(atom_pos, atom_radius, pos, radius) {
                return Some((j, (pos, radius)));
            }
        }
        None
    });
    let mut neighbors: Occluders = candidates
        .map(|(j, (pos, radius))| {
            let threshold = radius - 1e-6;
            let dx = atom_pos.x - pos.x;
            let dy = atom_pos.y - pos.y;
            let dz = atom_pos.z - pos.z;
            let radius2 = atom_radius * atom_radius;
            let base = dx * dx + dy * dy + dz * dz + radius2;
            let cutoff = threshold * threshold - base;
            let cx = 2.0 * atom_radius * dx;
            let cy = 2.0 * atom_radius * dy;
            let cz = 2.0 * atom_radius * dz;
            let (margin, shared_extra, finite) = if let Some((margin, extra, finite)) = shared {
                (margin, Some(extra), finite)
            } else {
                let coordinate_scale = atom_pos
                    .x
                    .abs()
                    .max(atom_pos.y.abs())
                    .max(atom_pos.z.abs())
                    .max(pos.x.abs())
                    .max(pos.y.abs())
                    .max(pos.z.abs());
                let margin = (base.abs() + cutoff.abs() + cx.abs() + cy.abs() + cz.abs() + 1.0)
                    * 1e-11
                    + coordinate_scale * (1.0 + atom_radius.abs()) * 64.0 * f64::EPSILON;
                (margin, None, true)
            };
            let fast = finite
                && directions.len() > 1
                && threshold > 0.0
                && cutoff.is_finite()
                && margin.is_finite();
            let priority = if fast { cutoff } else { f64::NEG_INFINITY };
            let low = cutoff - margin;
            let high = cutoff + margin;
            let extra = shared_extra.unwrap_or_else(|| {
                (cx.abs() + cy.abs() + cz.abs() + low.abs() + high.abs() + 1.0) * 1e-5
            });
            if fast && extra.is_finite() && extra < 1e30 {
                (
                    j,
                    (low - extra) as f32,
                    (high + extra) as f32,
                    cx as f32,
                    cy as f32,
                    cz as f32,
                    priority,
                )
            } else {
                (j, f32::NEG_INFINITY, f32::INFINITY, 0.0, 0.0, 0.0, priority)
            }
        })
        .collect();
    // A small set of likely occluders is enough for early rejection.
    // Keeping the rest unordered avoids sorting work for every atom.
    if neighbors.len() > 2 {
        neighbors.select_nth_unstable_by(2, |a, b| b.6.total_cmp(&a.6));
        neighbors[..2].sort_unstable_by(|a, b| b.6.total_cmp(&a.6));
    } else {
        neighbors.sort_unstable_by(|a, b| b.6.total_cmp(&a.6));
    }
    neighbors
}

/// Whether two spheres may overlap; non-finite values say yes.
fn may_touch(atom_pos: Point3, atom_radius: f64, pos: Point3, radius: f64) -> bool {
    let coordinate_scale = atom_pos
        .x
        .abs()
        .max(atom_pos.y.abs())
        .max(atom_pos.z.abs())
        .max(pos.x.abs())
        .max(pos.y.abs())
        .max(pos.z.abs());
    let limit = atom_radius.abs() + radius.abs() + 1e-5 + coordinate_scale * (8.0 * f64::EPSILON);
    let dx = atom_pos.x - pos.x;
    let dy = atom_pos.y - pos.y;
    let dz = atom_pos.z - pos.z;
    let d2 = dx * dx + dy * dy + dz * dz;
    !limit.is_finite() || !d2.is_finite() || d2 <= limit * limit
}

/// Occluder bounds packed four lanes at a time.
fn pack_occluders(neighbors: &[Occluder]) -> smallvec::SmallVec<[OccluderPack; 8]> {
    neighbors
        .chunks(4)
        .enumerate()
        .map(|(pack_idx, chunk)| {
            let mut cx = [0.0f32; 4];
            let mut cy = [0.0f32; 4];
            let mut cz = [0.0f32; 4];
            let mut low = [f32::NEG_INFINITY; 4];
            let mut high = [f32::NEG_INFINITY; 4];
            for (lane, &(_, l, h, x, y, z, _)) in chunk.iter().enumerate() {
                cx[lane] = x;
                cy[lane] = y;
                cz[lane] = z;
                low[lane] = l;
                high[lane] = h;
            }
            (
                f32x4::new(cx),
                f32x4::new(cy),
                f32x4::new(cz),
                f32x4::new(low),
                f32x4::new(high),
                pack_idx * 4,
                chunk.len(),
            )
        })
        .collect()
}

/// Count exposed sphere points for a given atom.
fn count_exposed_points(
    atoms: &[(Point3, f64)],
    atom_pos: Point3,
    atom_idx: usize,
    atom_radius: f64,
    directions: &[Point3],
    proximity: Option<&SasaProximity>,
) -> usize {
    let neighbors = likely_occluders(
        atoms,
        atom_pos,
        atom_idx,
        atom_radius,
        directions,
        proximity,
    );
    let packs = pack_occluders(&neighbors);
    let mut exposed_count = 0;
    for (index, &direction) in directions.iter().enumerate() {
        let mut is_exposed = true;
        let (x, y, z) = if directions.len() == 100 {
            PACKED[index]
        } else {
            (
                f32x4::splat(direction.x as f32),
                f32x4::splat(direction.y as f32),
                f32x4::splat(direction.z as f32),
            )
        };
        for &(cx, cy, cz, low, high, first, count) in &packs {
            let dot = cx * x + cy * y + cz * z;
            if dot.cmp_lt(low).any() {
                is_exposed = false;
                break;
            }
            let unclear = (!dot.cmp_gt(high).move_mask() as u8) & ((1u8 << count) - 1);
            if unclear == 0 {
                continue;
            }
            let point = if directions.len() == 1 {
                atom_pos
            } else {
                Point3::new(
                    atom_pos.x + direction.x * atom_radius,
                    atom_pos.y + direction.y * atom_radius,
                    atom_pos.z + direction.z * atom_radius,
                )
            };
            for lane in 0..count {
                if unclear & (1 << lane) == 0 {
                    continue;
                }
                let (nbr_idx, _, _, _, _, _, _) = neighbors[first + lane];
                let (nbr_pos, nbr_radius) = atoms[nbr_idx];
                let threshold = nbr_radius - 1e-6;
                let dx = point.x - nbr_pos.x;
                let dy = point.y - nbr_pos.y;
                let dz = point.z - nbr_pos.z;
                if (dx * dx + dy * dy + dz * dz).sqrt() < threshold {
                    is_exposed = false;
                    break;
                }
            }
            if !is_exposed {
                break;
            }
        }
        if is_exposed {
            exposed_count += 1;
        }
    }

    exposed_count
}

/// Generate sphere points using the Fibonacci sphere algorithm.
///
/// This generates evenly distributed points on a sphere of given radius.
/// The Fibonacci sphere algorithm is fast and produces uniform coverage.
fn generate_sphere_points(center: Point3, radius: f64, num_points: usize) -> Vec<Point3> {
    if num_points < 2 {
        return vec![center]; // Avoid division by zero when num_points < 2
    }

    let mut points = Vec::with_capacity(num_points);
    let golden_angle = std::f64::consts::PI * (3.0 - 5_f64.sqrt());

    for i in 0..num_points {
        let y = 1.0 - (i as f64) / (num_points as f64 - 1.0) * 2.0;
        let x_radius = (1.0 - y * y).sqrt();

        let theta = golden_angle * (i as f64);
        let x = theta.dcos() * x_radius;
        let z = theta.dsin() * x_radius;

        let point = Point3::new(
            center.x + x * radius,
            center.y + y * radius,
            center.z + z * radius,
        );
        points.push(point);
    }

    points
}

/// SASA descriptor statistics for a molecule.
#[derive(Clone, Debug)]
pub struct SasaDescriptor {
    /// Total solvent-accessible surface area (Ų)
    pub total: f64,
    /// Mean SASA per atom (Ų)
    pub mean: f64,
    /// Standard deviation of per-atom SASA
    pub std_dev: f64,
    /// Per-atom SASA values
    pub per_atom: Vec<f64>,
}

impl SasaDescriptor {
    /// Create a SASA descriptor from per-atom values.
    pub fn from_per_atom(per_atom: Vec<f64>) -> Self {
        let total: f64 = per_atom.iter().sum();
        let n = per_atom.len() as f64;
        let mean = if n > 0.0 { total / n } else { 0.0 };

        let variance = if n > 0.0 {
            per_atom.iter().map(|&x| (x - mean).powi(2)).sum::<f64>() / n
        } else {
            0.0
        };
        let std_dev = variance.sqrt();

        SasaDescriptor {
            total,
            mean,
            std_dev,
            per_atom,
        }
    }
}

/// Calculate SASA descriptor with statistics using default parameters.
///
/// Returns a SasaDescriptor containing total, mean, std_dev, and per-atom values.
pub fn sasa_descriptor(mol: &Molecule, coords: &Coords3D) -> SasaDescriptor {
    let per_atom = sasa_per_atom_default(mol, coords);
    SasaDescriptor::from_per_atom(per_atom)
}

/// Calculate SASA descriptor from distance geometry coordinates.
pub fn sasa_descriptor_from_dg(mol: &Molecule) -> Result<SasaDescriptor, String> {
    let coords = generate_coords(mol);
    Ok(sasa_descriptor(mol, &coords))
}

/// Per-element SASA breakdown.
/// Returns a vector where index corresponds to atomic number.
#[derive(Clone, Debug)]
pub struct PerElementSasa {
    /// SASA by atomic number (index = Z, value = total SASA for that element)
    pub by_element: Vec<f64>,
}

impl PerElementSasa {
    /// Get SASA for a specific element (by atomic number).
    pub fn get(&self, atomic_number: u8) -> f64 {
        if (atomic_number as usize) < self.by_element.len() {
            self.by_element[atomic_number as usize]
        } else {
            0.0
        }
    }
}

/// Calculate per-element SASA breakdown.
pub fn sasa_per_element(mol: &Molecule, coords: &Coords3D) -> PerElementSasa {
    let per_atom = sasa_per_atom_default(mol, coords);
    let mut by_element = vec![0.0; 119]; // Periodic table up to element 118

    for (i, &sasa_val) in per_atom.iter().enumerate() {
        let idx = AtomIdx(i as u32);
        let z = mol.atom(idx).element.atomic_number() as usize;
        if z < by_element.len() {
            by_element[z] += sasa_val;
        }
    }

    PerElementSasa { by_element }
}

/// Calculate per-element SASA from distance geometry coordinates.
pub fn sasa_per_element_from_dg(mol: &Molecule) -> Result<PerElementSasa, String> {
    let coords = generate_coords(mol);
    Ok(sasa_per_element(mol, &coords))
}

/// RDKit-compatible SASA calculation (wraps the standard implementation).
/// This function signature mirrors RDKit's Descriptors.CalcMolSASA().
pub fn calc_mol_sasa(mol: &Molecule, coords: &Coords3D) -> f64 {
    sasa(mol, coords)
}

/// RDKit-compatible name: compute SASA with custom probe radius.
pub fn calc_mol_sasa_with_probe(mol: &Molecule, coords: &Coords3D, probe_radius: f64) -> f64 {
    shrake_rupley_sasa(mol, coords, probe_radius, 100)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn packed_sphere_matches_default_directions_at_runtime() {
        // `PACKED` is built at compile time; rebuilding it here checks the
        // same lane layout the SIMD kernel reads.
        let packed = packed_directions();
        for (i, (x, y, z)) in packed.iter().enumerate() {
            let p = DEFAULT_SPHERE_DIRECTIONS[i];
            assert_eq!(x.to_array(), [p.x as f32; 4]);
            assert_eq!(y.to_array(), [p.y as f32; 4]);
            assert_eq!(z.to_array(), [p.z as f32; 4]);
            assert_eq!(PACKED[i].0.to_array(), x.to_array());
        }
    }
    use chematic_smiles::parse;

    #[test]
    fn default_sphere_directions_match_formula() {
        let generated = generate_sphere_points(Point3::zero(), 1.0, 100);
        for (a, b) in generated.iter().zip(DEFAULT_SPHERE_DIRECTIONS) {
            assert_eq!(
                [a.x.to_bits(), a.y.to_bits(), a.z.to_bits()],
                [b.x.to_bits(), b.y.to_bits(), b.z.to_bits()]
            );
        }
    }

    #[test]
    fn optimized_sasa_matches_unfiltered_reference() {
        let mol = parse("CCO").unwrap();
        for &origin in &[0.0, 1e8, 1e16] {
            for &spacing in &[0.0, 3.1, 6.2, 8.0] {
                let coords = Coords3D {
                    points: vec![
                        Point3::new(origin, 0.0, 0.0),
                        Point3::new(origin + spacing, 0.0, 0.0),
                        Point3::new(origin, spacing, 0.0),
                    ],
                };
                for &probe in &[1.4, 0.0, -2.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                    for &points in &[0usize, 1, 2, 20, 100] {
                        let mut expected = Vec::new();
                        for i in 0..mol.atom_count() {
                            let idx = AtomIdx(i as u32);
                            let radius =
                                bondi_vdw_radius(mol.atom(idx).element.atomic_number()) + probe;
                            let sphere = generate_sphere_points(coords.get(idx), radius, points);
                            let exposed = sphere
                                .iter()
                                .filter(|&&point| {
                                    (0..mol.atom_count()).filter(|&j| j != i).all(|j| {
                                        let neighbor = AtomIdx(j as u32);
                                        point.distance(&coords.get(neighbor)).partial_cmp(
                                            &(bondi_vdw_radius(
                                                mol.atom(neighbor).element.atomic_number(),
                                            ) + probe
                                                - 1e-6),
                                        ) != Some(std::cmp::Ordering::Less)
                                    })
                                })
                                .count();
                            expected.push(
                                (exposed as f64 / points as f64)
                                    * (4.0 * std::f64::consts::PI * radius * radius),
                            );
                        }
                        let actual = sasa_per_atom(&mol, &coords, probe, points);
                        for (actual, expected) in actual.iter().zip(expected) {
                            assert!(
                                *actual == expected || (actual.is_nan() && expected.is_nan()),
                                "origin {origin}, spacing {spacing}, probe {probe}, points {points}: {actual} != {expected}"
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn sasa_array_coordinates_match_coords3d() {
        let mol = parse("CCO").unwrap();
        let rows = [[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [1.5, 1.2, 0.0]];
        let coords = Coords3D {
            points: rows.iter().map(|p| Point3::new(p[0], p[1], p[2])).collect(),
        };
        for points in [0, 1, 20, 100] {
            let array = sasa_per_atom_arrays(&mol, &rows, 1.4, points);
            let original = sasa_per_atom(&mol, &coords, 1.4, points);
            assert_eq!(
                array.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                original.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
            );
        }
    }

    #[test]
    fn optimized_sasa_matches_reference_at_occlusion_boundaries() {
        let mol = parse("CC").unwrap();
        let probe = 1.4;
        let radius = bondi_vdw_radius(6) + probe;
        let threshold = radius - 1e-6;
        for origin in [0.0, 1e8, 1e15] {
            let center = Point3::new(origin, 0.0, 0.0);
            let sphere = generate_sphere_points(center, radius, 100);
            for &index in &[0usize, 7, 30, 60, 99] {
                for delta in [-1e-6, -1e-10, -1e-14, 0.0, 1e-14, 1e-10, 1e-6] {
                    let point = sphere[index];
                    let coords = Coords3D {
                        points: vec![
                            center,
                            Point3::new(point.x + threshold + delta, point.y, point.z),
                        ],
                    };
                    let expected: Vec<f64> = (0..2)
                        .map(|i| {
                            let own = coords.get(AtomIdx(i as u32));
                            let other = coords.get(AtomIdx((1 - i) as u32));
                            let exposed = generate_sphere_points(own, radius, 100)
                                .iter()
                                .filter(|&&p| {
                                    p.distance(&other).partial_cmp(&threshold)
                                        != Some(std::cmp::Ordering::Less)
                                })
                                .count();
                            (exposed as f64 / 100.0)
                                * (4.0 * std::f64::consts::PI * radius * radius)
                        })
                        .collect();
                    assert_eq!(
                        sasa_per_atom(&mol, &coords, probe, 100),
                        expected,
                        "origin {origin} index {index} delta {delta}"
                    );
                }
            }
        }
    }

    #[test]
    fn optimized_sasa_matches_reference_randomized() {
        let mol = parse("CCCCCCCCCCCCCCCC").unwrap();
        let mut state = 0x516cc1b727220a95u64;
        for trial in 0..80 {
            let mut next = || {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                ((state >> 11) as f64 / ((1u64 << 53) as f64)) * 16.0 - 8.0
            };
            let offset = if trial % 5 == 0 { 1e15 } else { 0.0 };
            let coords = Coords3D {
                points: (0..mol.atom_count())
                    .map(|_| Point3::new(offset + next(), next(), next()))
                    .collect(),
            };
            let probe = if trial % 3 == 0 { 0.0 } else { 1.4 };
            let points = if trial % 2 == 0 { 100 } else { 41 };
            let expected: Vec<f64> = (0..mol.atom_count())
                .map(|i| {
                    let idx = AtomIdx(i as u32);
                    let radius = bondi_vdw_radius(mol.atom(idx).element.atomic_number()) + probe;
                    let exposed = generate_sphere_points(coords.get(idx), radius, points)
                        .into_iter()
                        .filter(|&point| {
                            (0..mol.atom_count()).filter(|&j| j != i).all(|j| {
                                let other = AtomIdx(j as u32);
                                point.distance(&coords.get(other)).partial_cmp(
                                    &(bondi_vdw_radius(mol.atom(other).element.atomic_number())
                                        + probe
                                        - 1e-6),
                                ) != Some(std::cmp::Ordering::Less)
                            })
                        })
                        .count();
                    (exposed as f64 / points as f64)
                        * (4.0 * std::f64::consts::PI * radius * radius)
                })
                .collect();
            assert_eq!(
                sasa_per_atom(&mol, &coords, probe, points),
                expected,
                "trial {trial}"
            );
        }
    }

    #[test]
    fn optimized_sasa_matches_reference_across_bitset_size_limit() {
        for n in [63, 64, 65] {
            let mol = parse(&"C".repeat(n)).unwrap();
            let coords = Coords3D {
                points: (0..n)
                    .map(|i| {
                        Point3::new((i % 8) as f64 * 2.3, (i / 8) as f64 * 2.1, (i % 3) as f64)
                    })
                    .collect(),
            };
            let radius = bondi_vdw_radius(6) + 1.4;
            let expected: Vec<_> = (0..n)
                .map(|i| {
                    let own = coords.get(AtomIdx(i as u32));
                    let exposed = generate_sphere_points(own, radius, 100)
                        .iter()
                        .filter(|&&point| {
                            (0..n).filter(|&j| i != j).all(|j| {
                                point.distance(&coords.get(AtomIdx(j as u32))) >= radius - 1e-6
                            })
                        })
                        .count();
                    (exposed as f64 / 100.0) * (4.0 * std::f64::consts::PI * radius * radius)
                })
                .collect();
            assert_eq!(
                sasa_per_atom(&mol, &coords, 1.4, 100),
                expected,
                "atom count {n}"
            );
        }
    }

    #[test]
    fn test_sasa_single_atom() {
        let mol = parse("C").unwrap();
        let coords = Coords3D::new_zeroed(1);
        let sasa = shrake_rupley_sasa(&mol, &coords, 1.4, 100);
        // Single atom should have non-zero SASA
        assert!(sasa > 0.0, "single atom should have positive SASA");
    }

    #[test]
    fn test_sasa_multiple_atoms() {
        let mol = parse("CC").unwrap();
        let mut coords = Coords3D::new_zeroed(2);
        // Place atoms far apart (no occlusion)
        coords.set(AtomIdx(0), Point3::new(0.0, 0.0, 0.0));
        coords.set(AtomIdx(1), Point3::new(10.0, 0.0, 0.0));
        let sasa = shrake_rupley_sasa(&mol, &coords, 1.4, 100);
        // Two separated atoms should have SASA close to 2× single atom
        assert!(sasa > 0.0, "multi-atom SASA should be positive");
    }

    #[test]
    fn test_sasa_per_atom_sum() {
        let mol = parse("CC").unwrap();
        let mut coords = Coords3D::new_zeroed(2);
        coords.set(AtomIdx(0), Point3::new(0.0, 0.0, 0.0));
        coords.set(AtomIdx(1), Point3::new(10.0, 0.0, 0.0));
        let per_atom = sasa_per_atom(&mol, &coords, 1.4, 100);
        let sum: f64 = per_atom.iter().sum();
        let total = shrake_rupley_sasa(&mol, &coords, 1.4, 100);
        // Sum of per-atom SASA should equal total
        assert!(
            (sum - total).abs() < 1e-6,
            "per-atom sum should match total"
        );
    }

    #[test]
    fn test_sasa_empty_molecule() {
        let mol = parse("").unwrap_or_else(|_| {
            // Create empty molecule manually if parse fails
            chematic_core::MoleculeBuilder::new().build()
        });
        let coords = Coords3D::new_zeroed(0);
        let sasa = shrake_rupley_sasa(&mol, &coords, 1.4, 100);
        assert_eq!(sasa, 0.0, "empty molecule should have zero SASA");
    }

    // ===== Phase 1: Distance Geometry Integration & Comprehensive Testing =====

    #[test]
    fn test_sasa_with_default_params() {
        // Test convenience function with default parameters
        let mol = parse("C").unwrap();
        let coords = Coords3D::new_zeroed(1);
        let sasa_default = sasa(&mol, &coords);
        let sasa_explicit = shrake_rupley_sasa(&mol, &coords, 1.4, 100);

        assert!((sasa_default - sasa_explicit).abs() < 1e-6);
    }

    #[test]
    fn test_sasa_per_atom_default() {
        // Test per-atom convenience function
        let mol = parse("CC").unwrap();
        let mut coords = Coords3D::new_zeroed(2);
        coords.set(AtomIdx(0), Point3::new(0.0, 0.0, 0.0));
        coords.set(AtomIdx(1), Point3::new(10.0, 0.0, 0.0));

        let per_atom = sasa_per_atom_default(&mol, &coords);
        assert_eq!(per_atom.len(), 2);
        assert!(per_atom[0] > 0.0 && per_atom[1] > 0.0);
    }

    #[test]
    fn test_sasa_from_distance_geometry_methane() {
        // Test SASA calculation with DG-generated coordinates
        let mol = parse("C").unwrap();
        let result = sasa_from_dg(&mol);

        assert!(result.is_ok());
        let sasa = result.unwrap();

        // Single carbon should have SASA around 4πr² where r = vdW + probe
        // Carbon vdW = 1.70 Å, probe = 1.4 Å, so r = 3.1 Å
        // Expected SASA ≈ 4π(3.1)² ≈ 121 Ų
        assert!(
            sasa > 80.0 && sasa < 160.0,
            "methane SASA out of expected range: {}",
            sasa
        );
    }

    #[test]
    fn test_sasa_from_dg_ethane() {
        // Two-atom molecule
        let mol = parse("CC").unwrap();
        let result = sasa_from_dg(&mol);

        assert!(result.is_ok());
        let sasa = result.unwrap();

        // Two carbons, some overlap, should be larger than single atom but less than 2×
        assert!(sasa > 100.0, "ethane SASA should be substantial: {}", sasa);
    }

    #[test]
    fn test_sasa_per_atom_from_dg() {
        // Test per-atom SASA from distance geometry
        let mol = parse("CCO").unwrap();
        let result = sasa_per_atom_from_dg(&mol);

        assert!(result.is_ok());
        let per_atom = result.unwrap();

        assert_eq!(per_atom.len(), 3);
        // All atoms should have positive SASA
        for (i, &sasa) in per_atom.iter().enumerate() {
            assert!(sasa > 0.0, "atom {} SASA should be positive", i);
        }
    }

    #[test]
    fn test_sasa_is_additive_separated_atoms() {
        // When atoms are far apart (no occlusion), total SASA should approximately equal sum
        let mol = parse("CC").unwrap();
        let mut coords = Coords3D::new_zeroed(2);

        // Place atoms very far apart
        coords.set(AtomIdx(0), Point3::new(0.0, 0.0, 0.0));
        coords.set(AtomIdx(1), Point3::new(100.0, 0.0, 0.0));

        let total = sasa(&mol, &coords);
        let per_atom = sasa_per_atom_default(&mol, &coords);
        let sum: f64 = per_atom.iter().sum();

        // With atoms far apart, total should approximately equal sum
        assert!(
            (total - sum).abs() < 1.0,
            "far atoms should have additive SASA"
        );
    }

    #[test]
    fn test_sasa_occlusion_effect() {
        // Close atoms should have lower SASA than far atoms
        let mol = parse("CC").unwrap();

        // Configuration 1: atoms far apart
        let mut coords_far = Coords3D::new_zeroed(2);
        coords_far.set(AtomIdx(0), Point3::new(0.0, 0.0, 0.0));
        coords_far.set(AtomIdx(1), Point3::new(50.0, 0.0, 0.0));
        let sasa_far = sasa(&mol, &coords_far);

        // Configuration 2: atoms close together
        let mut coords_close = Coords3D::new_zeroed(2);
        coords_close.set(AtomIdx(0), Point3::new(0.0, 0.0, 0.0));
        coords_close.set(AtomIdx(1), Point3::new(2.0, 0.0, 0.0));
        let sasa_close = sasa(&mol, &coords_close);

        // Close atoms should have lower total SASA due to occlusion
        assert!(
            sasa_close < sasa_far,
            "close atoms should have lower SASA due to occlusion"
        );
    }

    #[test]
    fn test_sasa_probe_radius_effect() {
        // Larger probe radius should increase SASA
        let mol = parse("C").unwrap();
        let coords = Coords3D::new_zeroed(1);

        let sasa_small = shrake_rupley_sasa(&mol, &coords, 1.0, 100);
        let sasa_large = shrake_rupley_sasa(&mol, &coords, 2.0, 100);

        assert!(
            sasa_large > sasa_small,
            "larger probe radius should increase SASA"
        );
    }

    #[test]
    fn test_sasa_sphere_points_convergence() {
        // More sphere points should give more accurate results
        let mol = parse("CC").unwrap();
        let mut coords = Coords3D::new_zeroed(2);
        coords.set(AtomIdx(0), Point3::new(0.0, 0.0, 0.0));
        coords.set(AtomIdx(1), Point3::new(1.5, 0.0, 0.0));

        let sasa_100 = shrake_rupley_sasa(&mol, &coords, 1.4, 100);
        let sasa_500 = shrake_rupley_sasa(&mol, &coords, 1.4, 500);

        // Results should be similar but 500 points may give slightly different value
        // Due to better sampling
        assert!(
            (sasa_100 - sasa_500).abs() < sasa_100 * 0.2,
            "different sphere points should give similar results"
        );
    }

    #[test]
    fn test_sasa_benzene() {
        // Benzene with DG coordinates
        let mol = parse("c1ccccc1").unwrap();
        let result = sasa_from_dg(&mol);

        assert!(result.is_ok());
        let sasa = result.unwrap();

        // Benzene should have substantial SASA (larger than ethane)
        assert!(sasa > 150.0, "benzene SASA should be substantial: {}", sasa);
    }

    #[test]
    fn test_sasa_finite_nonzero() {
        // All SASA values should be finite and non-negative
        let mol = parse("C1CCCCC1").unwrap(); // Cyclohexane
        let result = sasa_from_dg(&mol);

        assert!(result.is_ok());
        let sasa = result.unwrap();

        assert!(sasa.is_finite(), "SASA should be finite");
        assert!(sasa > 0.0, "SASA should be positive");
        assert!(sasa < 1e6, "SASA should not be unreasonably large");
    }

    #[test]
    fn test_sasa_per_atom_polar_molecule() {
        // Test per-atom SASA for polar molecule (ethanol)
        let mol = parse("CCO").unwrap();
        let coords = generate_coords(&mol);

        let per_atom = sasa_per_atom_default(&mol, &coords);
        assert_eq!(per_atom.len(), 3);

        // Oxygen should be exposed (high SASA)
        // Carbon values depend on conformation
        for &sasa in &per_atom {
            assert!(sasa > 0.0 && sasa.is_finite());
        }
    }

    // B8 Enhancement Tests: Descriptor statistics and per-element breakdown

    #[test]
    fn test_sasa_descriptor_basic() {
        // Test SasaDescriptor computation
        let mol = parse("C").unwrap();
        let coords = Coords3D::new_zeroed(1);
        let desc = sasa_descriptor(&mol, &coords);

        assert!(desc.total > 0.0);
        assert_eq!(desc.per_atom.len(), 1);
        assert!((desc.mean - desc.total).abs() < 1e-6); // Single atom: mean = total
    }

    #[test]
    fn test_sasa_descriptor_multiple_atoms() {
        // Test descriptor with multiple atoms
        let mol = parse("CC").unwrap();
        let mut coords = Coords3D::new_zeroed(2);
        coords.set(AtomIdx(0), Point3::new(0.0, 0.0, 0.0));
        coords.set(AtomIdx(1), Point3::new(10.0, 0.0, 0.0));

        let desc = sasa_descriptor(&mol, &coords);

        assert_eq!(desc.per_atom.len(), 2);
        let sum: f64 = desc.per_atom.iter().sum();
        assert!((desc.total - sum).abs() < 1e-6);

        // Mean should be total / number of atoms
        let expected_mean = desc.total / 2.0;
        assert!((desc.mean - expected_mean).abs() < 1e-6);
    }

    #[test]
    fn test_sasa_descriptor_std_dev() {
        // Test standard deviation calculation
        let mol = parse("CC").unwrap();
        let mut coords = Coords3D::new_zeroed(2);
        coords.set(AtomIdx(0), Point3::new(0.0, 0.0, 0.0));
        coords.set(AtomIdx(1), Point3::new(2.0, 0.0, 0.0)); // Close atoms

        let desc = sasa_descriptor(&mol, &coords);

        // Standard deviation should be non-negative
        assert!(desc.std_dev >= 0.0);
    }

    #[test]
    fn test_sasa_descriptor_from_dg() {
        // Test descriptor from distance geometry
        let mol = parse("CCO").unwrap();
        let result = sasa_descriptor_from_dg(&mol);

        assert!(result.is_ok());
        let desc = result.unwrap();

        assert_eq!(desc.per_atom.len(), 3);
        assert!(desc.total > 0.0);
        assert!(desc.mean > 0.0);
        assert!(desc.std_dev >= 0.0);
    }

    #[test]
    fn test_sasa_per_element_single_element() {
        // Test per-element breakdown for single element
        let mol = parse("C").unwrap(); // Single carbon
        let coords = Coords3D::new_zeroed(1);
        let per_elem = sasa_per_element(&mol, &coords);

        let carbon_sasa = per_elem.get(6); // Carbon
        assert!(carbon_sasa > 0.0);

        // Other elements should have zero
        assert_eq!(per_elem.get(1), 0.0); // Hydrogen
        assert_eq!(per_elem.get(8), 0.0); // Oxygen
    }

    #[test]
    fn test_sasa_per_element_mixed() {
        // Test per-element breakdown for mixed molecule
        let mol = parse("CCO").unwrap();
        let coords = generate_coords(&mol);
        let per_elem = sasa_per_element(&mol, &coords);

        let carbon_sasa = per_elem.get(6);
        let oxygen_sasa = per_elem.get(8);

        assert!(carbon_sasa > 0.0);
        assert!(oxygen_sasa > 0.0);

        // Sum of elements should equal total
        let total: f64 = per_elem.by_element.iter().sum();
        let expected = sasa(&mol, &coords);
        assert!((total - expected).abs() < 1e-6);
    }

    #[test]
    fn test_sasa_per_element_from_dg() {
        // Test per-element breakdown from DG
        let mol = parse("C1CCCCC1").unwrap(); // Cyclohexane
        let result = sasa_per_element_from_dg(&mol);

        assert!(result.is_ok());
        let per_elem = result.unwrap();

        let carbon_sasa = per_elem.get(6);
        assert!(carbon_sasa > 0.0);
    }

    #[test]
    fn test_sasa_rdkit_compatible() {
        // Test RDKit-compatible wrapper function
        let mol = parse("C").unwrap();
        let coords = Coords3D::new_zeroed(1);

        let sasa_std = sasa(&mol, &coords);
        let sasa_rdkit = calc_mol_sasa(&mol, &coords);

        assert!((sasa_std - sasa_rdkit).abs() < 1e-10);
    }

    #[test]
    fn test_sasa_rdkit_probe_radius() {
        // Test RDKit-compatible probe radius variant
        let mol = parse("CC").unwrap();
        let coords = generate_coords(&mol);

        let sasa_default = calc_mol_sasa(&mol, &coords);
        let sasa_custom = calc_mol_sasa_with_probe(&mol, &coords, 1.4);

        // With same probe radius, should be same
        assert!((sasa_default - sasa_custom).abs() < 1e-6);

        // Different probe radius should give different result
        let sasa_large_probe = calc_mol_sasa_with_probe(&mol, &coords, 2.0);
        assert!((sasa_large_probe - sasa_default).abs() > 0.1);
    }

    #[test]
    fn test_sasa_descriptor_consistency() {
        // Descriptor total should equal sasa() result
        let mol = parse("CCO").unwrap();
        let coords = generate_coords(&mol);

        let desc = sasa_descriptor(&mol, &coords);
        let total_sasa = sasa(&mol, &coords);

        assert!((desc.total - total_sasa).abs() < 1e-6);
    }

    #[test]
    fn test_sasa_descriptor_nonzero_atoms() {
        // All per-atom values should be positive for reasonable molecules
        let mol = parse("c1ccccc1").unwrap(); // Benzene
        let coords = generate_coords(&mol);
        let desc = sasa_descriptor(&mol, &coords);

        for (i, &sasa_val) in desc.per_atom.iter().enumerate() {
            assert!(sasa_val > 0.0, "atom {} should have positive SASA", i);
        }
    }
}
