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

/// Alias for [`minimize`], identical to calling `minimize(mol, coords)`.
///
/// Despite the name this runs the generic element/hybridization spring terms,
/// not the full UFF field (see [`minimize_with_policy`] for that). To bound the
/// run time on large molecules, lower [`MinimizeConfig::max_steps`] with
/// [`minimize_with_config`].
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

/// Central-difference gradient of `energy_fn`, the reference the analytic
/// gradients are tested against.
#[cfg(test)]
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

    let field = SpringField::dreiding(mol, &coords);
    minimize_gradient_descent(mol, coords, config, |c, grad| field.gradient(c, grad))
}

/// Bond and angle springs plus a non-bonded pair term, with every
/// topology-dependent quantity prepared once. Both the generic and the
/// DREIDING minimizers use it; only the parameters differ.
struct SpringField {
    /// `(atom, atom, ideal length)`
    bonds: Vec<(AtomIdx, AtomIdx, f64)>,
    /// `(atom, centre, atom, ideal angle)`
    angles: Vec<(AtomIdx, AtomIdx, AtomIdx, f64)>,
    pairs: NonbondedPairs,
}

impl SpringField {
    /// The element/hybridization terms behind [`minimize`].
    fn generic(mol: &Molecule, coords: &Coords3D) -> Self {
        let symbol = |a: AtomIdx| mol.atom(a).element.symbol();
        let bonds = mol
            .bonds()
            .map(|(_, b)| {
                let r0 = ideal_bond_len(symbol(b.atom1), symbol(b.atom2), b.order);
                (b.atom1, b.atom2, r0)
            })
            .collect();
        let angles = angle_terms(mol, &expanded_octet_targets(mol, coords), |b| {
            ideal_angle_rad(symbol(b), atom_hybridization(mol, b))
        });
        // A pair's `r0` is the mean of the two parameters: the radius sum.
        let parameters = mol
            .atoms()
            .map(|(a, _)| (2.0 * uff_vdw_radius(symbol(a)), 0.05))
            .collect();
        Self {
            bonds,
            angles,
            pairs: NonbondedPairs::new(mol, parameters, 0.0),
        }
    }

    fn dreiding(mol: &Molecule, coords: &Coords3D) -> Self {
        let types = assign_dreiding_types(mol);
        let bonds = mol
            .bonds()
            .map(|(_, b)| {
                let (t1, t2) = (types[b.atom1.0 as usize], types[b.atom2.0 as usize]);
                (b.atom1, b.atom2, dreiding_bond_len(t1, t2, b.order))
            })
            .collect();
        let angles = angle_terms(mol, &expanded_octet_targets(mol, coords), |b| {
            if crate::dg::is_trigonal_boron(mol, b) {
                120_f64.to_radians()
            } else {
                dreiding_angle(types[b.0 as usize])
            }
        });
        let parameters = types.iter().copied().map(dreiding_vdw).collect();
        Self {
            bonds,
            angles,
            pairs: NonbondedPairs::new(mol, parameters, 2.0),
        }
    }

    fn energy(&self, coords: &Coords3D) -> f64 {
        let mut bond = 0.0;
        for &term in &self.bonds {
            bond += bond_term(coords, term);
        }
        let mut angle = 0.0;
        for &term in &self.angles {
            angle += angle_term(coords, term);
        }
        let mut pair = 0.0;
        self.pairs.for_each(coords, |_, _, r, r0, well| {
            pair += self.pairs.term(r, r0, well);
        });
        bond + angle + pair
    }

    /// Central-difference gradient of [`Self::energy`] that evaluates only the
    /// terms containing the moved atom. The generic minimizer uses it because
    /// its path depends on how the difference quotient behaves where an angle
    /// is exactly straight, which an analytic derivative does not reproduce.
    fn local_gradient(&self, coords: &mut Coords3D, terms: &[AtomTerms], grad: &mut [Point3]) {
        let delta = 1e-4;
        for (i, g) in grad.iter_mut().enumerate() {
            let idx = AtomIdx(i as u32);
            let orig = coords.get(idx);
            let mut diff = |shift: Point3| {
                coords.set(idx, orig.add(&shift));
                let plus = self.atom_energy(coords, i, &terms[i]);
                coords.set(idx, orig.sub(&shift));
                let minus = self.atom_energy(coords, i, &terms[i]);
                coords.set(idx, orig);
                (plus - minus) / (2.0 * delta)
            };
            *g = Point3::new(
                diff(Point3::new(delta, 0.0, 0.0)),
                diff(Point3::new(0.0, delta, 0.0)),
                diff(Point3::new(0.0, 0.0, delta)),
            );
        }
    }

    fn atom_terms(&self) -> Vec<AtomTerms> {
        let n = self.pairs.parameters.len();
        let mut terms: Vec<AtomTerms> = (0..n).map(|_| AtomTerms::default()).collect();
        for (k, &(a, b, _)) in self.bonds.iter().enumerate() {
            terms[a.0 as usize].bonds.push(k);
            terms[b.0 as usize].bonds.push(k);
        }
        for (k, &(a, b, c, _)) in self.angles.iter().enumerate() {
            for atom in [a, b, c] {
                terms[atom.0 as usize].angles.push(k);
            }
        }
        for (i, partners) in self.pairs.excluded.iter().enumerate() {
            for &j in partners {
                terms[i].excluded.push(j);
                terms[j].excluded.push(i);
            }
        }
        for t in &mut terms {
            t.excluded.sort_unstable();
        }
        terms
    }

    /// Energy of every term that contains atom `i`.
    fn atom_energy(&self, coords: &Coords3D, i: usize, terms: &AtomTerms) -> f64 {
        let mut energy = 0.0;
        for &k in &terms.bonds {
            energy += bond_term(coords, self.bonds[k]);
        }
        for &k in &terms.angles {
            energy += angle_term(coords, self.angles[k]);
        }
        let mut excluded = terms.excluded.iter().copied().peekable();
        let here = coords.get(AtomIdx(i as u32));
        for j in 0..self.pairs.parameters.len() {
            if excluded.next_if_eq(&j).is_some() || j == i {
                continue;
            }
            let r = here.distance(&coords.get(AtomIdx(j as u32)));
            if let Some((r0, well)) = self.pairs.combine(i, j, r) {
                energy += self.pairs.term(r, r0, well);
            }
        }
        energy
    }

    /// Analytic gradient of [`Self::energy`], written into `grad`.
    fn gradient(&self, coords: &Coords3D, grad: &mut [Point3]) {
        grad.fill(Point3::zero());
        let mut add = |i: usize, v: Point3, s: f64| {
            grad[i] = Point3::new(grad[i].x + s * v.x, grad[i].y + s * v.y, grad[i].z + s * v.z);
        };

        for &(a, b, r0) in &self.bonds {
            let d = coords.get(a).sub(&coords.get(b));
            let r = d.norm();
            if r < 1e-10 {
                continue;
            }
            let s = BOND_SPRING_CONSTANT * (r - r0) / r;
            add(a.0 as usize, d, s);
            add(b.0 as usize, d, -s);
        }

    for &(a, b, c, target) in &self.angles {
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

    self.pairs.for_each(coords, |i, j, r, r0, well| {
            let ratio = r0 / r;
            let ratio2 = ratio * ratio;
            let ratio6 = ratio2 * ratio2 * ratio2;
            // (dE/dr) / r
            let s = 6.0 * well * (self.pairs.attraction * ratio6 - 2.0 * ratio6 * ratio6) / (r * r);
            let d = coords.get(AtomIdx(i as u32)).sub(&coords.get(AtomIdx(j as u32)));
            add(i, d, s);
            add(j, d, -s);
        });
    }
}

/// Every angle of `mol`, with its expanded-octet target where one applies.
fn angle_terms(
    mol: &Molecule,
    targets: &[(AtomIdx, AtomIdx, AtomIdx, f64)],
    ideal: impl Fn(AtomIdx) -> f64,
) -> Vec<(AtomIdx, AtomIdx, AtomIdx, f64)> {
    let mut angles = Vec::new();
    for (b, _) in mol.atoms() {
        let neighbors: Vec<AtomIdx> = mol.neighbors(b).map(|(nb, _)| nb).collect();
        if neighbors.len() < 2 {
            continue;
        }
        let theta0 = ideal(b);
        for (i, &a) in neighbors.iter().enumerate() {
            for &c in &neighbors[i + 1..] {
                let target = targets
                    .iter()
                    .find(|&&(x, center, y, _)| {
                        center == b && ((x == a && y == c) || (x == c && y == a))
                    })
                    .map_or(theta0, |&(_, _, _, angle)| angle);
                angles.push((a, b, c, target));
            }
        }
    }
    angles
}

fn bond_term(coords: &Coords3D, (a, b, r0): (AtomIdx, AtomIdx, f64)) -> f64 {
    let dr = coords.get(a).distance(&coords.get(b)) - r0;
    0.5 * BOND_SPRING_CONSTANT * dr * dr
}

fn angle_term(coords: &Coords3D, (a, b, c, target): (AtomIdx, AtomIdx, AtomIdx, f64)) -> f64 {
    let pb = coords.get(b);
    let va = coords.get(a).sub(&pb);
    let vc = coords.get(c).sub(&pb);
    let na = va.norm();
    let nc = vc.norm();
    if na < 1e-10 || nc < 1e-10 {
        return 0.0;
    }
    let cos_theta = (va.dot(&vc) / (na * nc)).clamp(-1.0, 1.0);
    let dtheta = cos_theta.dacos() - target;
    0.5 * ANGLE_SPRING_CONSTANT * dtheta * dtheta
}

/// The terms one atom takes part in.
#[derive(Default)]
struct AtomTerms {
    bonds: Vec<usize>,
    angles: Vec<usize>,
    /// Atoms this one has no non-bonded term with, ascending.
    excluded: Vec<usize>,
}

struct NonbondedPairs {
    /// For each atom, its 1-2 and 1-3 partners with a higher index, ascending.
    excluded: Vec<Vec<usize>>,
    /// Per atom `(length, well depth)`, combined by mean and geometric mean.
    parameters: Vec<(f64, f64)>,
    /// Weight of the `(r0/r)^6` term: 2 for Lennard-Jones, 0 for pure repulsion.
    attraction: f64,
}

impl NonbondedPairs {
    fn new(mol: &Molecule, parameters: Vec<(f64, f64)>, attraction: f64) -> Self {
        let n = mol.atom_count();
        let mut excluded: Vec<Vec<usize>> = vec![Vec::new(); n];
        for (_, bond) in mol.bonds() {
            let i = bond.atom1.0 as usize;
            let j = bond.atom2.0 as usize;
            excluded[i.min(j)].push(i.max(j));
        }
        for (b, _) in mol.atoms() {
            let neighbors: Vec<usize> = mol.neighbors(b).map(|(nb, _)| nb.0 as usize).collect();
            for (ii, &i) in neighbors.iter().enumerate() {
                for &j in &neighbors[ii + 1..] {
                    excluded[i.min(j)].push(i.max(j));
                }
            }
        }
        for partners in &mut excluded {
            partners.sort_unstable();
            partners.dedup();
        }
        Self {
            excluded,
            parameters,
            attraction,
        }
    }

    /// `(r0, well)` of the pair `i`, `j` at distance `r`, if it interacts.
    fn combine(&self, i: usize, j: usize, r: f64) -> Option<(f64, f64)> {
        if !(0.01..VDW_CUTOFF).contains(&r) {
            return None;
        }
        let (r0_i, well_i) = self.parameters[i];
        let (r0_j, well_j) = self.parameters[j];
        Some(((r0_i + r0_j) / 2.0, (well_i * well_j).sqrt()))
    }

    fn term(&self, r: f64, r0: f64, well: f64) -> f64 {
        let ratio = r0 / r;
        let ratio6 = ratio * ratio * ratio * ratio * ratio * ratio;
        let ratio12 = ratio6 * ratio6;
        well * (ratio12 - self.attraction * ratio6)
    }

    /// Call `f(i, j, r, r0, well)` for every non-bonded pair inside the cutoff.
    fn for_each(&self, coords: &Coords3D, mut f: impl FnMut(usize, usize, f64, f64, f64)) {
        for i in 0..self.parameters.len() {
            let mut excluded = self.excluded[i].iter().copied().peekable();
            for j in (i + 1)..self.parameters.len() {
                if excluded.next_if_eq(&j).is_some() {
                    continue;
                }
                let r = coords
                    .get(AtomIdx(i as u32))
                    .distance(&coords.get(AtomIdx(j as u32)));
                if let Some((r0, well)) = self.combine(i, j, r) {
                    f(i, j, r, r0, well);
                }
            }
        }
    }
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
    let field = SpringField::generic(mol, &coords);
    let terms = field.atom_terms();
    minimize_gradient_descent(mol, coords, config, |c, grad| {
        field.local_gradient(c, &terms, grad)
    })
}

fn expanded_octet_targets(mol: &Molecule, coords: &Coords3D) -> Vec<(AtomIdx, AtomIdx, AtomIdx, f64)> {
    mol.atoms().flat_map(|(center, _)| {
        crate::dg::expanded_octet_angle_targets(mol, center, coords)
            .into_iter().map(move |(a, b, angle)| (a, center, b, angle))
    }).collect()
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
pub(crate) enum Hybridization {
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
pub(crate) fn ideal_angle_rad(sym: &str, hyb: Hybridization) -> f64 {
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

