/// Force field selection for minimization.
#[derive(Debug, Clone, Copy, Default)]
pub enum ForceField {
    /// UFF-derived force field (default, fast).
    UFF,
    /// DREIDING force field.
    #[default]
    DREIDING,
    /// MMFF94 force field (Merck Molecular Force Field 94, industry standard).
    MMFF94,
}

/// Configuration for the minimization algorithm.
pub struct MinimizeConfig {
    /// Maximum number of optimizer iterations.
    pub max_steps: usize,
    /// Base step size for coordinate updates (scaled by max gradient).
    /// Not used by the MMFF94 optimizer.
    pub step_size: f64,
    /// Convergence threshold: stop when max gradient component < this value.
    /// For MMFF94 it is the optimizer's force tolerance.
    pub convergence: f64,
    /// Force field to use for energy calculation.
    pub force_field: ForceField,
}

impl Default for MinimizeConfig {
    fn default() -> Self {
        Self {
            max_steps: 200,
            step_size: 0.05,
            convergence: 1e-4,
            force_field: ForceField::DREIDING,
        }
    }
}

/// Minimize molecular geometry using default configuration.
pub fn minimize(mol: &Molecule, coords: Coords3D) -> Coords3D {
    minimize_with_config(mol, coords, &MinimizeConfig::default())
}

/// Alias for [`minimize`] using UFF-derived energy terms.
///
/// Provided for discoverability; identical to calling `minimize(mol, coords)`.
pub fn minimize_uff(mol: &Molecule, coords: Coords3D) -> Coords3D {
    minimize(mol, coords)
}

/// Minimize molecular geometry using DREIDING force field parameters.
///
/// Uses the same gradient descent approach as [`minimize`], but employs DREIDING
/// force field parameters for bond lengths, angles, and VDW interactions instead of UFF.
///
/// # Arguments
/// * `mol` - Molecule to minimize
/// * `coords` - Initial 3D coordinates
///
/// # Returns
/// Minimized coordinates
pub fn minimize_dreiding(mol: &Molecule, coords: Coords3D) -> Coords3D {
    minimize_dreiding_with_config(mol, coords, &MinimizeConfig::default())
}

/// Minimize molecular geometry using MMFF94 force field (industry standard for small molecules).
///
/// Runs the RDKit-compatible MMFF94 field
/// ([`chematic_ff::rdkit_mmff::RdkitMmffField`]) with the BFGS optimizer. Pass a
/// molecule with explicit hydrogens. If MMFF94 cannot type the molecule, the
/// input coordinates are returned unchanged; use [`minimize_with_policy`] to
/// get an error or a UFF fallback instead.
///
/// # Arguments
/// * `mol` - Molecule to minimize
/// * `coords` - Initial 3D coordinates
///
/// # Returns
/// Minimized coordinates
pub fn minimize_mmff94(mol: &Molecule, coords: Coords3D) -> Coords3D {
    let config = MinimizeConfig {
        force_field: ForceField::MMFF94,
        ..MinimizeConfig::default()
    };
    minimize_with_config(mol, coords, &config)
}

/// Generic gradient descent minimization with custom energy evaluation function.
///
/// This function encapsulates the core gradient descent loop, accepting a closure
/// that computes the energy given current coordinates. This allows different force fields
/// to share the same optimization control flow.
///
/// # Arguments
/// * `mol` - Molecule to minimize
/// * `coords` - Initial 3D coordinates
/// * `config` - Minimization configuration
/// * `energy_fn` - Closure that computes total energy for given coordinates
fn minimize_gradient_descent<F>(
    mol: &Molecule,
    coords: Coords3D,
    config: &MinimizeConfig,
    gradient_fn: F,
) -> Coords3D
where
    F: Fn(&mut Coords3D, &mut [Point3]),
{
    minimize_gradient_descent_reporting(mol, coords, config, gradient_fn).coords
}

/// Result of the internal generic gradient-descent loop, with the convergence
/// bookkeeping the pre-existing public wrappers (which only ever wanted the
/// final `Coords3D`) historically discarded. Used by the force-field bridge
/// below to report real iteration/convergence/residual-force numbers for the
/// DREIDING/generic paths without duplicating the loop.
struct GradientDescentReport {
    coords: Coords3D,
    iterations: usize,
    converged: bool,
    final_max_grad: f64,
}

fn minimize_gradient_descent_reporting<F>(
    mol: &Molecule,
    coords: Coords3D,
    config: &MinimizeConfig,
    gradient_fn: F,
) -> GradientDescentReport
where
    F: Fn(&mut Coords3D, &mut [Point3]),
{
    // Every caller returns single-atom inputs unchanged before reaching here.
    let mut c = coords;
    let mut grad = vec![Point3::zero(); mol.atom_count()];
    let mut iterations = 0usize;
    let mut converged = false;
    let mut final_max_grad = 0.0f64;

    for _ in 0..config.max_steps {
        iterations += 1;
        gradient_fn(&mut c, &mut grad);
        let max_grad = grad
            .iter()
            .flat_map(|g| [g.x.abs(), g.y.abs(), g.z.abs()])
            .fold(0.0f64, f64::max);

        final_max_grad = max_grad;

        if max_grad < config.convergence {
            converged = true;
            break;
        }

        let scale = config.step_size / max_grad.max(1e-8);
        for i in 0..mol.atom_count() {
            let idx = AtomIdx(i as u32);
            let p = c.get(idx);
            c.set(
                idx,
                Point3::new(
                    p.x - scale * grad[i].x,
                    p.y - scale * grad[i].y,
                    p.z - scale * grad[i].z,
                ),
            );
        }
    }

    GradientDescentReport {
        coords: c,
        iterations,
        converged,
        final_max_grad,
    }
}

/// Central-difference gradient of `energy_fn`, for fields without analytic
/// derivatives.
fn numeric_gradient(c: &mut Coords3D, grad: &mut [Point3], energy_fn: impl Fn(&Coords3D) -> f64) {
    let delta = 1e-4;
    for (i, g) in grad.iter_mut().enumerate() {
        let idx = AtomIdx(i as u32);
        let orig = c.get(idx);
        let mut diff = |shift: Point3| {
            c.set(idx, orig.add(&shift));
            let ep = energy_fn(c);
            c.set(idx, orig.sub(&shift));
            let em = energy_fn(c);
            c.set(idx, orig);
            (ep - em) / (2.0 * delta)
        };
        *g = Point3::new(
            diff(Point3::new(delta, 0.0, 0.0)),
            diff(Point3::new(0.0, delta, 0.0)),
            diff(Point3::new(0.0, 0.0, delta)),
        );
    }
}

/// Internal MMFF94 minimization implementation with custom config.
fn minimize_mmff94_with_config(
    mol: &Molecule,
    coords: Coords3D,
    config: &MinimizeConfig,
) -> Coords3D {
    let mut positions: Vec<[f64; 3]> = coords.points.iter().map(|p| [p.x, p.y, p.z]).collect();
    let Ok(field) = chematic_ff::rdkit_mmff::RdkitMmffField::new(mol, &positions, 100.0, true)
    else {
        return coords;
    };
    field.minimize(
        positions.as_flattened_mut(),
        u32::try_from(config.max_steps).unwrap_or(u32::MAX),
        config.convergence,
    );
    let mut minimized = coords;
    for (point, [x, y, z]) in minimized.points.iter_mut().zip(positions) {
        *point = Point3::new(x, y, z);
    }
    minimized
}

/// Minimize molecular geometry using DREIDING parameters with custom configuration.
pub fn minimize_dreiding_with_config(
    mol: &Molecule,
    coords: Coords3D,
    config: &MinimizeConfig,
) -> Coords3D {
    if mol.atom_count() <= 1 {
        return coords;
    }

    // Use the same topology-specific angle targets as the legacy geometry
    // path for centers not represented by the DREIDING type table.
    let dreiding_types = assign_dreiding_types(mol);
    let targets = expanded_octet_targets(mol, &coords);
    let angles = dreiding_angle_targets(mol, &dreiding_types, &targets);
    let vdw = prepare_dreiding_vdw(mol, &dreiding_types);

    minimize_gradient_descent(mol, coords, config, |c, grad| {
        dreiding_gradient(mol, c, &dreiding_types, &angles, &vdw, grad)
    })
}

fn total_energy_dreiding(
    mol: &Molecule,
    coords: &Coords3D,
    dreiding_types: &[chematic_ff::DREIDINGType],
    angles: &[(AtomIdx, AtomIdx, AtomIdx, f64)],
    vdw: &DreidingVdw,
) -> f64 {
    bond_energy_dreiding(mol, coords, dreiding_types)
        + angle_energy_dreiding(coords, angles)
        + vdw_energy_dreiding(coords, vdw)
}

fn bond_energy_dreiding(
    mol: &Molecule,
    coords: &Coords3D,
    dreiding_types: &[chematic_ff::DREIDINGType],
) -> f64 {
    let mut energy = 0.0;
    let k = BOND_SPRING_CONSTANT;
    for (_, bond) in mol.bonds() {
        let a1 = bond.atom1;
        let a2 = bond.atom2;
        let r = coords.get(a1).distance(&coords.get(a2));
        let t1 = dreiding_types[a1.0 as usize];
        let t2 = dreiding_types[a2.0 as usize];
        let r0 = dreiding_bond_len(t1, t2, bond.order);
        let dr = r - r0;
        energy += 0.5 * k * dr * dr;
    }
    energy
}

fn dreiding_angle_targets(
    mol: &Molecule,
    dreiding_types: &[chematic_ff::DREIDINGType],
    targets: &[(AtomIdx, AtomIdx, AtomIdx, f64)],
) -> Vec<(AtomIdx, AtomIdx, AtomIdx, f64)> {
    let mut angles = Vec::new();
    for b_idx in 0..mol.atom_count() {
        let b = AtomIdx(b_idx as u32);
        let neighbors: Vec<AtomIdx> = mol.neighbors(b).map(|(nb, _)| nb).collect();

        if neighbors.len() < 2 {
            continue;
        }

        let theta0 = if crate::dg::is_trigonal_boron(mol, b) {
            120_f64.to_radians()
        } else {
            dreiding_angle(dreiding_types[b_idx])
        };

        for (i, &a) in neighbors.iter().enumerate() {
            for &c in &neighbors[i + 1..] {
                let target = targets.iter().find(|&&(x, center, y, _)| {
                    center == b && ((x == a && y == c) || (x == c && y == a))
                }).map_or(theta0, |&(_, _, _, angle)| angle);
                angles.push((a, b, c, target));
            }
        }
    }
    angles
}

fn angle_energy_dreiding(coords: &Coords3D, angles: &[(AtomIdx, AtomIdx, AtomIdx, f64)]) -> f64 {
    let mut energy = 0.0;
    for &(a, b, c, target) in angles {
        let pb = coords.get(b);
        let va = coords.get(a).sub(&pb);
        let vc = coords.get(c).sub(&pb);
        let na = va.norm();
        let nc = vc.norm();
        if na < 1e-10 || nc < 1e-10 {
            continue;
        }
        let cos_theta = (va.dot(&vc) / (na * nc)).clamp(-1.0, 1.0);
        let dtheta = cos_theta.dacos() - target;
        energy += 0.5 * ANGLE_SPRING_CONSTANT * dtheta * dtheta;
    }
    energy
}

struct DreidingVdw {
    /// For each atom, its 1-2 and 1-3 partners with a higher index, ascending.
    excluded: Vec<Vec<usize>>,
    parameters: Vec<(f64, f64)>,
}

fn prepare_dreiding_vdw(
    mol: &Molecule,
    dreiding_types: &[chematic_ff::DREIDINGType],
) -> DreidingVdw {
    let n = mol.atom_count();
    let mut excluded: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (_, bond) in mol.bonds() {
        let i = bond.atom1.0 as usize;
        let j = bond.atom2.0 as usize;
        excluded[i.min(j)].push(i.max(j));
    }
    for b_idx in 0..n {
        let b = AtomIdx(b_idx as u32);
        let neighbors: Vec<usize> = mol.neighbors(b).map(|(nb, _)| nb.0 as usize).collect();
        for ii in 0..neighbors.len() {
            for jj in (ii + 1)..neighbors.len() {
                let (i, j) = (neighbors[ii], neighbors[jj]);
                excluded[i.min(j)].push(i.max(j));
            }
        }
    }
    for partners in &mut excluded {
        partners.sort_unstable();
        partners.dedup();
    }

    DreidingVdw {
        excluded,
        parameters: dreiding_types.iter().copied().map(dreiding_vdw).collect(),
    }
}

/// Call `f(i, j, r, r0, well)` for every non-bonded pair inside the cutoff.
fn for_each_vdw_pair(
    coords: &Coords3D,
    vdw: &DreidingVdw,
    mut f: impl FnMut(usize, usize, f64, f64, f64),
) {
    for i in 0..vdw.parameters.len() {
        let mut excluded = vdw.excluded[i].iter().copied().peekable();
        for j in (i + 1)..vdw.parameters.len() {
            if excluded.next_if_eq(&j).is_some() {
                continue;
            }
            let r = coords.get(AtomIdx(i as u32)).distance(&coords.get(AtomIdx(j as u32)));
            if !(0.01..VDW_CUTOFF).contains(&r) {
                continue;
            }
            let (r0_i, well_i) = vdw.parameters[i];
            let (r0_j, well_j) = vdw.parameters[j];
            f(i, j, r, (r0_i + r0_j) / 2.0, (well_i * well_j).sqrt());
        }
    }
}

fn vdw_energy_dreiding(coords: &Coords3D, vdw: &DreidingVdw) -> f64 {
    let mut energy = 0.0;
    for_each_vdw_pair(coords, vdw, |_, _, r, r0, well| {
        let ratio = r0 / r;
        let ratio6 = ratio * ratio * ratio * ratio * ratio * ratio;
        let ratio12 = ratio6 * ratio6;
        energy += well * (ratio12 - 2.0 * ratio6);
    });
    energy
}

/// Analytic gradient of [`total_energy_dreiding`], written into `grad`.
fn dreiding_gradient(
    mol: &Molecule,
    coords: &Coords3D,
    dreiding_types: &[chematic_ff::DREIDINGType],
    angles: &[(AtomIdx, AtomIdx, AtomIdx, f64)],
    vdw: &DreidingVdw,
    grad: &mut [Point3],
) {
    grad.fill(Point3::zero());
    let mut add = |i: usize, v: Point3, s: f64| {
        grad[i] = Point3::new(grad[i].x + s * v.x, grad[i].y + s * v.y, grad[i].z + s * v.z);
    };

    for (_, bond) in mol.bonds() {
        let (i, j) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
        let d = coords.get(bond.atom1).sub(&coords.get(bond.atom2));
        let r = d.norm();
        if r < 1e-10 {
            continue;
        }
        let r0 = dreiding_bond_len(dreiding_types[i], dreiding_types[j], bond.order);
        let s = BOND_SPRING_CONSTANT * (r - r0) / r;
        add(i, d, s);
        add(j, d, -s);
    }

    for &(a, b, c, target) in angles {
        let pb = coords.get(b);
        let va = coords.get(a).sub(&pb);
        let vc = coords.get(c).sub(&pb);
        let na = va.norm();
        let nc = vc.norm();
        if na < 1e-10 || nc < 1e-10 {
            continue;
        }
        let cos_theta = (va.dot(&vc) / (na * nc)).clamp(-1.0, 1.0);
        let cross = Point3::new(
            va.y * vc.z - va.z * vc.y,
            va.z * vc.x - va.x * vc.z,
            va.x * vc.y - va.y * vc.x,
        );
        let sin_theta = cross.norm() / (na * nc);
        // At an exactly straight or folded angle no direction is preferred.
        if sin_theta < 1e-8 {
            continue;
        }
        // dE/dθ · dθ/dcos
        let k = -ANGLE_SPRING_CONSTANT * (cos_theta.dacos() - target) / sin_theta;
        let (ia, ib, ic) = (a.0 as usize, b.0 as usize, c.0 as usize);
        // dcos/da = c/(|a||c|) - cos·a/|a|², and likewise for c.
        add(ia, vc, k / (na * nc));
        add(ia, va, -k * cos_theta / (na * na));
        add(ic, va, k / (na * nc));
        add(ic, vc, -k * cos_theta / (nc * nc));
        add(ib, vc, -k / (na * nc));
        add(ib, va, k * cos_theta / (na * na));
        add(ib, va, -k / (na * nc));
        add(ib, vc, k * cos_theta / (nc * nc));
    }

    for_each_vdw_pair(coords, vdw, |i, j, r, r0, well| {
        let ratio = r0 / r;
        let ratio2 = ratio * ratio;
        let ratio6 = ratio2 * ratio2 * ratio2;
        // (dE/dr) / r
        let s = 12.0 * well * (ratio6 - ratio6 * ratio6) / (r * r);
        let d = coords.get(AtomIdx(i as u32)).sub(&coords.get(AtomIdx(j as u32)));
        add(i, d, s);
        add(j, d, -s);
    });
}

/// Minimize molecular geometry using the provided configuration.
pub fn minimize_with_config(mol: &Molecule, coords: Coords3D, config: &MinimizeConfig) -> Coords3D {
    if mol.atom_count() <= 1 {
        return coords;
    }

    // Dispatch to appropriate force field implementation
    match config.force_field {
        ForceField::MMFF94 => minimize_mmff94_with_config(mol, coords, config),
        _ => {
            // Default UFF/DREIDING path (unchanged behavior)
            minimize_generic_with_config(mol, coords, config)
        }
    }
}

fn minimize_generic_with_config(
    mol: &Molecule,
    coords: Coords3D,
    config: &MinimizeConfig,
) -> Coords3D {
    let targets = expanded_octet_targets(mol, &coords);
    minimize_gradient_descent(mol, coords, config, |c, grad| {
        numeric_gradient(c, grad, |c| total_energy(mol, c, &targets))
    })
}

fn expanded_octet_targets(mol: &Molecule, coords: &Coords3D) -> Vec<(AtomIdx, AtomIdx, AtomIdx, f64)> {
    mol.atoms().flat_map(|(center, _)| {
        crate::dg::expanded_octet_angle_targets(mol, center, coords)
            .into_iter().map(move |(a, b, angle)| (a, center, b, angle))
    }).collect()
}

// ---------------------------------------------------------------------------
// Total energy
// ---------------------------------------------------------------------------

fn total_energy(mol: &Molecule, coords: &Coords3D, targets: &[(AtomIdx, AtomIdx, AtomIdx, f64)]) -> f64 {
    bond_energy(mol, coords) + angle_energy(mol, coords, targets) + vdw_energy(mol, coords)
}

// ---------------------------------------------------------------------------
// UFF-derived element parameters
// ---------------------------------------------------------------------------

/// Ideal bond length (Å) by atom element pair and bond order.
/// Canonical pair: (a, b) where a <= b lexicographically.
fn ideal_bond_len(sym1: &str, sym2: &str, order: BondOrder) -> f64 {
    let (a, b) = if sym1 <= sym2 {
        (sym1, sym2)
    } else {
        (sym2, sym1)
    };
    match (a, b, order) {
        // C–C
        ("C", "C", BondOrder::Single | BondOrder::Up | BondOrder::Down) => 1.540,
        ("C", "C", BondOrder::Double) => 1.340,
        ("C", "C", BondOrder::Triple) => 1.204,
        ("C", "C", BondOrder::Aromatic) => 1.395,
        // C–H
        ("C", "H", _) => 1.090,
        // C–N
        ("C", "N", BondOrder::Single | BondOrder::Up | BondOrder::Down) => 1.469,
        ("C", "N", BondOrder::Double) => 1.279,
        ("C", "N", BondOrder::Triple) => 1.158,
        ("C", "N", BondOrder::Aromatic) => 1.340,
        // C–O
        ("C", "O", BondOrder::Single | BondOrder::Up | BondOrder::Down) => 1.427,
        ("C", "O", BondOrder::Double) => 1.217,
        ("C", "O", BondOrder::Aromatic) => 1.355,
        // C–S
        ("C", "S", BondOrder::Single | BondOrder::Up | BondOrder::Down) => 1.819,
        ("C", "S", BondOrder::Double) => 1.610,
        ("C", "S", BondOrder::Aromatic) => 1.750,
        // C–F
        ("C", "F", _) => 1.350,
        // C–Cl ("C" < "Cl" since "C" == "C" and "" < "l")
        ("C", "Cl", _) => 1.770,
        // C–Br ("Br" < "C")
        ("Br", "C", _) => 1.940,
        // C–I
        ("C", "I", _) => 2.140,
        // C–P
        ("C", "P", _) => 1.840,
        // C–Si
        ("C", "Si", _) => 1.870,
        // H–H
        ("H", "H", _) => 0.741,
        // H–N
        ("H", "N", _) => 1.010,
        // H–O
        ("H", "O", _) => 0.960,
        // H–S
        ("H", "S", _) => 1.340,
        // H–P
        ("H", "P", _) => 1.420,
        // N–N
        ("N", "N", BondOrder::Single | BondOrder::Up | BondOrder::Down) => 1.450,
        ("N", "N", BondOrder::Double) => 1.250,
        ("N", "N", BondOrder::Triple) => 1.100,
        ("N", "N", BondOrder::Aromatic) => 1.350,
        // N–O
        ("N", "O", BondOrder::Single | BondOrder::Up | BondOrder::Down) => 1.400,
        ("N", "O", BondOrder::Double) => 1.210,
        ("N", "O", BondOrder::Aromatic) => 1.340,
        // O–O
        ("O", "O", BondOrder::Single | BondOrder::Up | BondOrder::Down) => 1.480,
        ("O", "O", BondOrder::Double) => 1.210,
        // S–S
        ("S", "S", BondOrder::Single | BondOrder::Up | BondOrder::Down) => 2.050,
        ("S", "S", BondOrder::Double) => 1.890,
        // P–P
        ("P", "P", _) => 2.280,
        // fallback: order-based only
        _ => match order {
            BondOrder::Single | BondOrder::Up | BondOrder::Down => 1.54,
            BondOrder::Double => 1.34,
            BondOrder::Triple => 1.20,
            BondOrder::Quadruple => 1.20,
            BondOrder::Aromatic => 1.40,
            BondOrder::Zero
            | BondOrder::Dative
            | BondOrder::QueryAny
            | BondOrder::QuerySingleOrDouble
            | BondOrder::QuerySingleOrAromatic => 1.54,
            BondOrder::QueryDoubleOrAromatic => 1.40,
        },
    }
}

/// Atom hybridization inferred from bond orders and aromaticity.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Hybridization {
    SP,  // linear (triple bond present)
    SP2, // trigonal planar (double bond or aromatic)
    SP3, // tetrahedral
}

fn atom_hybridization(mol: &Molecule, idx: AtomIdx) -> Hybridization {
    if mol.atom(idx).aromatic || crate::dg::is_trigonal_boron(mol, idx) {
        return Hybridization::SP2;
    }
    let mut has_triple = false;
    let mut has_double_or_aromatic = false;
    for (_, bond_idx) in mol.neighbors(idx) {
        match mol.bond(bond_idx).order {
            BondOrder::Triple => has_triple = true,
            BondOrder::Double | BondOrder::Aromatic => has_double_or_aromatic = true,
            _ => {}
        }
    }
    if has_triple {
        Hybridization::SP
    } else if has_double_or_aromatic {
        Hybridization::SP2
    } else {
        Hybridization::SP3
    }
}

/// Ideal bond angle (radians) for a center atom given its hybridization.
fn ideal_angle_rad(sym: &str, hyb: Hybridization) -> f64 {
    match hyb {
        Hybridization::SP => 180.0_f64.to_radians(),
        Hybridization::SP2 => 120.0_f64.to_radians(),
        Hybridization::SP3 => match sym {
            "O" | "Se" => 104.5_f64.to_radians(),
            "N" => 107.0_f64.to_radians(),
            "S" => 99.0_f64.to_radians(),
            "P" => 93.0_f64.to_radians(),
            _ => 109.47_f64.to_radians(),
        },
    }
}

/// VDW radius (Å) derived from UFF/Bondi values.
fn uff_vdw_radius(sym: &str) -> f64 {
    match sym {
        "H" => 1.20,
        "C" => 1.70,
        "N" => 1.55,
        "O" => 1.52,
        "F" => 1.47,
        "Si" => 2.10,
        "P" => 1.80,
        "S" => 1.80,
        "Cl" => 1.75,
        "Br" => 1.85,
        "I" => 1.98,
        "Se" => 1.90,
        "Te" => 2.06,
        _ => 1.70,
    }
}

// ---------------------------------------------------------------------------
// Bond stretching energy
// ---------------------------------------------------------------------------

fn bond_energy(mol: &Molecule, coords: &Coords3D) -> f64 {
    let mut energy = 0.0;
    for (_, bond) in mol.bonds() {
        let a1 = bond.atom1;
        let a2 = bond.atom2;
        let r = coords.get(a1).distance(&coords.get(a2));
        let sym1 = mol.atom(a1).element.symbol();
        let sym2 = mol.atom(a2).element.symbol();
        let r0 = ideal_bond_len(sym1, sym2, bond.order);
        let dr = r - r0;
        energy += 0.5 * BOND_SPRING_CONSTANT * dr * dr;
    }
    energy
}

// ---------------------------------------------------------------------------
// Angle bending energy
// ---------------------------------------------------------------------------

fn angle_energy(mol: &Molecule, coords: &Coords3D, targets: &[(AtomIdx, AtomIdx, AtomIdx, f64)]) -> f64 {
    let mut energy = 0.0;

    for b_idx in 0..mol.atom_count() {
        let b = AtomIdx(b_idx as u32);
        let neighbors: Vec<AtomIdx> = mol.neighbors(b).map(|(nb, _)| nb).collect();

        if neighbors.len() < 2 {
            continue;
        }

        let sym_b = mol.atom(b).element.symbol();
        let hyb = atom_hybridization(mol, b);
        let theta0 = ideal_angle_rad(sym_b, hyb);
        let pb = coords.get(b);

        for i in 0..neighbors.len() {
            for j in (i + 1)..neighbors.len() {
                let a = neighbors[i];
                let c = neighbors[j];

                let pa = coords.get(a);
                let pc = coords.get(c);

                let va = pa.sub(&pb);
                let vc = pc.sub(&pb);

                let na = va.norm();
                let nc = vc.norm();

                if na < 1e-10 || nc < 1e-10 {
                    continue;
                }

                let cos_theta = (va.dot(&vc) / (na * nc)).clamp(-1.0, 1.0);
                let theta = cos_theta.dacos();
                let theta0 = targets.iter().find(|&&(x, center, y, _)| center == b && ((x == a && y == c) || (x == c && y == a)))
                    .map_or(theta0, |&(_, _, _, target)| target);
                let dtheta = theta - theta0;
                energy += 0.5 * ANGLE_SPRING_CONSTANT * dtheta * dtheta;
            }
        }
    }

    energy
}

// ---------------------------------------------------------------------------
// VDW repulsion energy
// ---------------------------------------------------------------------------

fn vdw_energy(mol: &Molecule, coords: &Coords3D) -> f64 {
    let n = mol.atom_count();
    let cutoff = VDW_CUTOFF;

    let mut excluded: HashSet<(usize, usize)> = HashSet::new();

    for (_, bond) in mol.bonds() {
        let i = bond.atom1.0 as usize;
        let j = bond.atom2.0 as usize;
        excluded.insert((i.min(j), i.max(j)));
    }

    for b_idx in 0..n {
        let b = AtomIdx(b_idx as u32);
        let neighbors: Vec<usize> = mol.neighbors(b).map(|(nb, _)| nb.0 as usize).collect();
        for ii in 0..neighbors.len() {
            for jj in (ii + 1)..neighbors.len() {
                let i = neighbors[ii];
                let j = neighbors[jj];
                excluded.insert((i.min(j), i.max(j)));
            }
        }
    }

    let mut energy = 0.0;
    for i in 0..n {
        for j in (i + 1)..n {
            if excluded.contains(&(i, j)) {
                continue;
            }
            let r = coords
                .get(AtomIdx(i as u32))
                .distance(&coords.get(AtomIdx(j as u32)));

            if r < 0.01 || r >= cutoff {
                continue;
            }

            let sym_i = mol.atom(AtomIdx(i as u32)).element.symbol();
            let sym_j = mol.atom(AtomIdx(j as u32)).element.symbol();
            let r0 = uff_vdw_radius(sym_i) + uff_vdw_radius(sym_j);

            let ratio = r0 / r;
            let ratio6 = ratio * ratio * ratio * ratio * ratio * ratio;
            let ratio12 = ratio6 * ratio6;
            energy += 0.05 * ratio12;
        }
    }

    energy
}

// ---------------------------------------------------------------------------
// Force-field bridge (Wave 1, Agent F): real chematic-ff MMFF94/UFF
// ---------------------------------------------------------------------------
//
// `minimize_mmff94` and `minimize_with_config` (MMFF94) above already run
// chematic-ff's complete field, but return the input unchanged when it cannot
// type the molecule, and report nothing about the run.
//
// This section is purely additive: a new opt-in entry point,
// `minimize_with_policy`/`minimize_with_policy_gated`, that bridges to
// chematic-ff's COMPLETE MMFF94 implementation (bond + angle + stretch-bend +
// torsion + out-of-plane + vdW + electrostatic, real L-BFGS minimizer) and
// its separate UFF module. Missing coverage is always a typed `Err`
// (`Mmff94BondAngleStrict`) or an explicitly reported fallback
// (`Mmff94WithUffFallback`), never a silent zero.
//
// Variant names (`Mmff94BondAngleStrict`/`Mmff94WithUffFallback`/`UffOnly`/`Dreiding`/
// `None`) and the `requested_force_field`/`actual_force_field_used`/
// `fallback_reason`/`missing_parameter_classes` result fields below were
// renamed/added per Coordinator's design-review refinement mid-implementation
// (binding — see PR body); behavior is unchanged from the original brief.

