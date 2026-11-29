//! RDKit-compatible force-field restraints and fixed points.
//!
//! These are the extra contributions RDKit adds to a prepared `ForceField`
//! through `ForceField::fixedPoints()`, `MMFFAdd*Constraint` /
//! `UFFAdd*Constraint` and `*AddPositionConstraint`
//! (`Code/ForceField/{Distance,Angle}Constraints.cpp`,
//! `TorsionConstraint.cpp`, `PositionConstraint.cpp`, RDKit 2026.09.2):
//!
//! - distance: `0.5 k (d - bound)^2` outside `[min, max]` (Å);
//! - angle: `k (theta - bound)^2` outside `[min, max]` (degrees, 0..=180);
//! - torsion: `k (phi - bound)^2` outside the wrapped `[min, max]` interval
//!   (degrees, normalized to -180..=180);
//! - position: `0.5 k max(|r - r0| - max_displ, 0)^2` (Å);
//! - fixed points: the gradient of the atom is zeroed after every
//!   contribution, so a BFGS minimization leaves it in place.
//!
//! The force constants use RDKit's units (kcal/mol/Å² for distance and
//! position, kcal/mol/deg² for angle and torsion). RDKit's "relative"
//! variants add the current distance, angle or dihedral to both bounds; here
//! the caller passes the reference coordinates explicitly. Unlike RDKit,
//! non-finite bounds or force constants are refused instead of producing
//! non-finite energies.

use core::f64::consts::PI;
use std::fmt;

const RAD2DEG: f64 = 180.0 / PI;

/// Why a restraint could not be added.
#[derive(Clone, Debug, PartialEq)]
pub enum RestraintError {
    /// An atom index is not below the force field's atom count.
    AtomIndexOutOfRange { index: usize, atom_count: usize },
    /// The same atom was named twice in one restraint.
    RepeatedAtom { index: usize },
    /// `max < min` (RDKit: "bad bounds").
    InvertedBounds { min: f64, max: f64 },
    /// An angle bound outside RDKit's `0..=180` degree range.
    AngleOutOfRange { value: f64 },
    /// A bound, displacement or force constant was NaN or infinite.
    NonFinite { name: &'static str },
    /// A negative position-restraint tolerance.
    NegativeDisplacement { value: f64 },
    /// Reference coordinates have the wrong length or are non-finite.
    BadReference { expected: usize, got: usize },
}

impl fmt::Display for RestraintError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::AtomIndexOutOfRange { index, atom_count } => {
                write!(f, "atom index {index} out of range for {atom_count} atoms")
            }
            Self::RepeatedAtom { index } => {
                write!(f, "atom {index} appears more than once in one restraint")
            }
            Self::InvertedBounds { min, max } => {
                write!(f, "minimum {min} must not exceed maximum {max}")
            }
            Self::AngleOutOfRange { value } => {
                write!(f, "angle bound {value} must be within 0 to 180 degrees")
            }
            Self::NonFinite { name } => write!(f, "{name} must be finite"),
            Self::NegativeDisplacement { value } => {
                write!(f, "maximum displacement {value} must not be negative")
            }
            Self::BadReference { expected, got } => write!(
                f,
                "reference coordinates must hold {expected} finite values, got {got}"
            ),
        }
    }
}

impl std::error::Error for RestraintError {}

#[derive(Clone, Debug, PartialEq)]
struct DistanceRestraint {
    i: usize,
    j: usize,
    min: f64,
    max: f64,
    k: f64,
}

#[derive(Clone, Debug, PartialEq)]
struct AngleRestraint {
    i: usize,
    j: usize,
    l: usize,
    min: f64,
    max: f64,
    k: f64,
}

#[derive(Clone, Debug, PartialEq)]
struct TorsionRestraint {
    atoms: [usize; 4],
    min: f64,
    max: f64,
    k: f64,
}

#[derive(Clone, Debug, PartialEq)]
struct PositionRestraint {
    i: usize,
    origin: [f64; 3],
    max_displ: f64,
    k: f64,
}

/// RDKit restraint contributions in insertion order, grouped by kind as
/// RDKit's `*ConstraintContribs` collections are.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ForceFieldRestraints {
    n: usize,
    fixed: Vec<usize>,
    distances: Vec<DistanceRestraint>,
    angles: Vec<AngleRestraint>,
    torsions: Vec<TorsionRestraint>,
    positions: Vec<PositionRestraint>,
}

/// Count of each kind of restraint held by a force field.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RestraintCounts {
    pub fixed_points: usize,
    pub distance: usize,
    pub angle: usize,
    pub torsion: usize,
    pub position: usize,
}

fn finite(name: &'static str, value: f64) -> Result<(), RestraintError> {
    if value.is_finite() {
        Ok(())
    } else {
        Err(RestraintError::NonFinite { name })
    }
}

fn sub(pos: &[f64], a: usize, b: usize) -> [f64; 3] {
    [
        pos[3 * a] - pos[3 * b],
        pos[3 * a + 1] - pos[3 * b + 1],
        pos[3 * a + 2] - pos[3 * b + 2],
    ]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn length(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// `RDKit::ForceFieldsHelper::normalizeAngleDeg`.
fn normalize_angle_deg(angle: f64) -> f64 {
    let a = angle % 360.0;
    if a < -180.0 {
        a + 360.0
    } else if a > 180.0 {
        a - 360.0
    } else {
        a
    }
}

/// `RDKit::ForceFieldsHelper::computeDihedral`: signed dihedral (radians)
/// plus the `r` vectors used by the torsion-constraint gradient.
fn compute_dihedral(pos: &[f64], a: [usize; 4]) -> (f64, [[f64; 3]; 4]) {
    let r0 = sub(pos, a[0], a[1]);
    let r1 = sub(pos, a[2], a[1]);
    let r2 = scale(r1, -1.0);
    let r3 = sub(pos, a[3], a[2]);
    let t0 = cross(r0, r1);
    let d0 = length(t0).max(1.0e-5);
    let t0 = scale(t0, 1.0 / d0);
    let t1 = cross(r2, r3);
    let d1 = length(t1).max(1.0e-5);
    let t1 = scale(t1, 1.0 / d1);
    let cos_phi = dot(t0, t1).clamp(-1.0, 1.0);
    let m = cross(t0, r1);
    let m_length = length(m).max(1.0e-5);
    let dihedral = -(dot(m, t1) / m_length).atan2(cos_phi);
    (dihedral, [r0, r1, r2, r3])
}

fn angle_deg(pos: &[f64], i: usize, j: usize, l: usize) -> (f64, [[f64; 3]; 2], [f64; 2]) {
    let r = [sub(pos, i, j), sub(pos, l, j)];
    let len_sq = [dot(r[0], r[0]).max(1.0e-5), dot(r[1], r[1]).max(1.0e-5)];
    let cos_theta = (dot(r[0], r[1]) / (len_sq[0] * len_sq[1]).sqrt()).clamp(-1.0, 1.0);
    (RAD2DEG * cos_theta.acos(), r, len_sq)
}

impl AngleRestraint {
    fn term(&self, angle: f64) -> f64 {
        if angle < self.min {
            angle - self.min
        } else if angle > self.max {
            angle - self.max
        } else {
            0.0
        }
    }
}

impl TorsionRestraint {
    /// `TorsionConstraintContrib::computeDihedralTerm`.
    fn term(&self, dihedral: f64) -> f64 {
        let (min, max) = (self.min, self.max);
        let mut target = dihedral;
        if !(dihedral > min && dihedral < max)
            && !(dihedral > min && min > max)
            && !(dihedral < max && min > max)
        {
            let to_min = normalize_angle_deg(dihedral - min);
            let to_max = normalize_angle_deg(dihedral - max);
            target = if to_min.abs() < to_max.abs() {
                min
            } else {
                max
            };
        }
        normalize_angle_deg(dihedral - target)
    }
}

impl ForceFieldRestraints {
    /// An empty restraint set for a field of `atom_count` atoms.
    pub fn new(atom_count: usize) -> Self {
        Self {
            n: atom_count,
            ..Self::default()
        }
    }

    /// Whether no restraint or fixed point has been added.
    pub fn is_empty(&self) -> bool {
        self.fixed.is_empty()
            && self.distances.is_empty()
            && self.angles.is_empty()
            && self.torsions.is_empty()
            && self.positions.is_empty()
    }

    /// Whether any energy contribution (not only fixed points) is present.
    pub(crate) fn has_contributions(&self) -> bool {
        !(self.distances.is_empty()
            && self.angles.is_empty()
            && self.torsions.is_empty()
            && self.positions.is_empty())
    }

    /// Number of restraints of each kind.
    pub fn counts(&self) -> RestraintCounts {
        RestraintCounts {
            fixed_points: self.fixed.len(),
            distance: self.distances.len(),
            angle: self.angles.len(),
            torsion: self.torsions.len(),
            position: self.positions.len(),
        }
    }

    /// Fixed atom indices in insertion order (duplicates are kept once).
    pub fn fixed_points(&self) -> &[usize] {
        &self.fixed
    }

    /// Remove every restraint and fixed point.
    pub fn clear(&mut self) {
        *self = Self::new(self.n);
    }

    fn check_atoms(&self, atoms: &[usize]) -> Result<(), RestraintError> {
        for (k, &index) in atoms.iter().enumerate() {
            if index >= self.n {
                return Err(RestraintError::AtomIndexOutOfRange {
                    index,
                    atom_count: self.n,
                });
            }
            if atoms[..k].contains(&index) {
                return Err(RestraintError::RepeatedAtom { index });
            }
        }
        Ok(())
    }

    fn check_reference(&self, reference: &[f64]) -> Result<(), RestraintError> {
        if reference.len() != 3 * self.n || reference.iter().any(|v| !v.is_finite()) {
            return Err(RestraintError::BadReference {
                expected: 3 * self.n,
                got: reference.len(),
            });
        }
        Ok(())
    }

    /// `ForceField::fixedPoints().push_back(idx)`.
    pub fn add_fixed_point(&mut self, index: usize) -> Result<(), RestraintError> {
        self.check_atoms(&[index])?;
        if !self.fixed.contains(&index) {
            self.fixed.push(index);
        }
        Ok(())
    }

    /// `*AddDistanceConstraint(i, j, relative, min, max, k)`. With
    /// `relative`, both bounds are offset by the `reference` distance and
    /// clamped at zero, as in RDKit.
    #[allow(clippy::too_many_arguments)]
    pub fn add_distance(
        &mut self,
        reference: &[f64],
        i: usize,
        j: usize,
        relative: bool,
        min: f64,
        max: f64,
        force_constant: f64,
    ) -> Result<(), RestraintError> {
        self.check_atoms(&[i, j])?;
        finite("minimum distance", min)?;
        finite("maximum distance", max)?;
        finite("force constant", force_constant)?;
        if max < min {
            return Err(RestraintError::InvertedBounds { min, max });
        }
        let (mut min, mut max) = (min, max);
        if relative {
            self.check_reference(reference)?;
            let d = length(sub(reference, i, j));
            min = (min + d).max(0.0);
            max = (max + d).max(0.0);
        }
        self.distances.push(DistanceRestraint {
            i,
            j,
            min,
            max,
            k: force_constant,
        });
        Ok(())
    }

    /// `*AddAngleConstraint(i, j, l, relative, min, max, k)`; `j` is the
    /// vertex. Absolute and offset bounds must stay within 0..=180 degrees.
    #[allow(clippy::too_many_arguments)]
    pub fn add_angle(
        &mut self,
        reference: &[f64],
        i: usize,
        j: usize,
        l: usize,
        relative: bool,
        min_deg: f64,
        max_deg: f64,
        force_constant: f64,
    ) -> Result<(), RestraintError> {
        self.check_atoms(&[i, j, l])?;
        finite("minimum angle", min_deg)?;
        finite("maximum angle", max_deg)?;
        finite("force constant", force_constant)?;
        if max_deg < min_deg {
            return Err(RestraintError::InvertedBounds {
                min: min_deg,
                max: max_deg,
            });
        }
        let (mut min, mut max) = (min_deg, max_deg);
        if relative {
            self.check_reference(reference)?;
            let (angle, _, _) = angle_deg(reference, i, j, l);
            min += angle;
            max += angle;
        }
        for value in [min, max] {
            if !(0.0..=180.0).contains(&value) {
                return Err(RestraintError::AngleOutOfRange { value });
            }
        }
        self.angles.push(AngleRestraint {
            i,
            j,
            l,
            min,
            max,
            k: force_constant,
        });
        Ok(())
    }

    /// `*AddTorsionConstraint(i, j, k, l, relative, min, max, k)`. Bounds are
    /// normalized to -180..=180 degrees after the relative offset, so an
    /// interval may wrap through 180.
    #[allow(clippy::too_many_arguments)]
    pub fn add_torsion(
        &mut self,
        reference: &[f64],
        atoms: [usize; 4],
        relative: bool,
        min_deg: f64,
        max_deg: f64,
        force_constant: f64,
    ) -> Result<(), RestraintError> {
        self.check_atoms(&atoms)?;
        finite("minimum dihedral", min_deg)?;
        finite("maximum dihedral", max_deg)?;
        finite("force constant", force_constant)?;
        if min_deg > max_deg {
            return Err(RestraintError::InvertedBounds {
                min: min_deg,
                max: max_deg,
            });
        }
        let (mut min, mut max) = (min_deg, max_deg);
        if relative {
            self.check_reference(reference)?;
            let dihedral = compute_dihedral(reference, atoms).0 * RAD2DEG;
            min += dihedral;
            max += dihedral;
        }
        self.torsions.push(TorsionRestraint {
            atoms,
            min: normalize_angle_deg(min),
            max: normalize_angle_deg(max),
            k: force_constant,
        });
        Ok(())
    }

    /// `*AddPositionConstraint(idx, maxDispl, k)`: restrain atom `index` to
    /// within `max_displ` Å of its `reference` position.
    pub fn add_position(
        &mut self,
        reference: &[f64],
        index: usize,
        max_displ: f64,
        force_constant: f64,
    ) -> Result<(), RestraintError> {
        self.check_atoms(&[index])?;
        finite("maximum displacement", max_displ)?;
        finite("force constant", force_constant)?;
        if max_displ < 0.0 {
            return Err(RestraintError::NegativeDisplacement { value: max_displ });
        }
        self.check_reference(reference)?;
        self.positions.push(PositionRestraint {
            i: index,
            origin: [
                reference[3 * index],
                reference[3 * index + 1],
                reference[3 * index + 2],
            ],
            max_displ,
            k: force_constant,
        });
        Ok(())
    }

    /// Restraint energy at `pos` (kcal/mol), summed in RDKit's contribution
    /// order: distance, angle, torsion, then position.
    pub fn energy(&self, pos: &[f64]) -> f64 {
        let mut res = 0.0;
        if !self.distances.is_empty() {
            let mut accum = 0.0;
            for c in &self.distances {
                let d2 = {
                    let v = sub(pos, c.i, c.j);
                    dot(v, v)
                };
                let diff = if d2 < c.min * c.min {
                    c.min - d2.sqrt()
                } else if d2 > c.max * c.max {
                    d2.sqrt() - c.max
                } else {
                    continue;
                };
                accum += 0.5 * c.k * diff * diff;
            }
            res += accum;
        }
        if !self.angles.is_empty() {
            let mut accum = 0.0;
            for c in &self.angles {
                let (angle, _, _) = angle_deg(pos, c.i, c.j, c.l);
                let term = c.term(angle);
                accum += c.k * term * term;
            }
            res += accum;
        }
        for c in &self.torsions {
            let term = c.term(compute_dihedral(pos, c.atoms).0 * RAD2DEG);
            res += c.k * term * term;
        }
        for c in &self.positions {
            let p = [pos[3 * c.i], pos[3 * c.i + 1], pos[3 * c.i + 2]];
            let dist = length([p[0] - c.origin[0], p[1] - c.origin[1], p[2] - c.origin[2]]);
            let term = (dist - c.max_displ).max(0.0);
            res += 0.5 * c.k * term * term;
        }
        res
    }

    /// Add the restraint gradient into `grad`. `pair_distance` supplies the
    /// central-bond length the torsion gradient takes from RDKit's distance
    /// cache. Fixed points are not applied here; see
    /// [`Self::zero_fixed_points`].
    pub(crate) fn add_gradient(
        &self,
        pos: &[f64],
        grad: &mut [f64],
        pair_distance: &mut impl FnMut(usize, usize) -> f64,
    ) {
        for c in &self.distances {
            let v = sub(pos, c.i, c.j);
            let d2 = dot(v, v);
            let (distance, pre) = if d2 < c.min * c.min {
                let d = d2.sqrt();
                (d, d - c.min)
            } else if d2 > c.max * c.max {
                let d = d2.sqrt();
                (d, d - c.max)
            } else {
                continue;
            };
            let pre = pre * c.k / distance.max(1.0e-8);
            for d in 0..3 {
                let g = pre * (pos[3 * c.i + d] - pos[3 * c.j + d]);
                grad[3 * c.i + d] += g;
                grad[3 * c.j + d] -= g;
            }
        }
        for c in &self.angles {
            let (angle, r, len_sq) = angle_deg(pos, c.i, c.j, c.l);
            let de_dtheta = 2.0 * RAD2DEG * c.k * c.term(angle);
            let rp = cross(r[1], r[0]);
            let prefactor = de_dtheta / length(rp).max(1.0e-5);
            let t = [-prefactor / len_sq[0], prefactor / len_sq[1]];
            let d0 = scale(cross(r[0], rp), t[0]);
            let d2 = scale(cross(r[1], rp), t[1]);
            for d in 0..3 {
                grad[3 * c.i + d] += d0[d];
                grad[3 * c.j + d] += -d0[d] - d2[d];
                grad[3 * c.l + d] += d2[d];
            }
        }
        for c in &self.torsions {
            let [a1, a2, a3, a4] = c.atoms;
            let (dihedral, r) = compute_dihedral(pos, c.atoms);
            let de_dphi = 2.0 * RAD2DEG * c.k * c.term(dihedral * RAD2DEG);
            let d23 = pair_distance(a2, a3);
            let r31 = sub(pos, a3, a1);
            let r42 = sub(pos, a4, a2);
            let prefactor = de_dphi / d23;
            let tt = [cross(r[0], r[1]), cross(r[2], r[3])];
            let dedt = [
                scale(cross(tt[0], r[2]), prefactor / dot(tt[0], tt[0])),
                scale(cross(tt[1], r[1]), prefactor / dot(tt[1], tt[1])),
            ];
            let c31 = cross(r31, dedt[0]);
            let c3_1 = cross(r[3], dedt[1]);
            let c0 = cross(r[0], dedt[0]);
            let c42 = cross(r42, dedt[1]);
            let dedp = [
                cross(r[2], dedt[0]),
                [c31[0] - c3_1[0], c31[1] - c3_1[1], c31[2] - c3_1[2]],
                [c0[0] + c42[0], c0[1] + c42[1], c0[2] + c42[2]],
                cross(r[2], dedt[1]),
            ];
            for (atom, g) in c.atoms.iter().zip(dedp) {
                for d in 0..3 {
                    grad[3 * atom + d] += g[d];
                }
            }
        }
        for c in &self.positions {
            let delta = [
                pos[3 * c.i] - c.origin[0],
                pos[3 * c.i + 1] - c.origin[1],
                pos[3 * c.i + 2] - c.origin[2],
            ];
            let dist = length(delta);
            if dist <= c.max_displ {
                continue;
            }
            let pre = (dist - c.max_displ) * c.k;
            for d in 0..3 {
                grad[3 * c.i + d] += pre * delta[d] / dist.max(1.0e-8);
            }
        }
    }

    /// Zero the gradient of every fixed atom (`ForceField::calcGrad`).
    pub(crate) fn zero_fixed_points(&self, grad: &mut [f64]) {
        for &i in &self.fixed {
            grad[3 * i..3 * i + 3].fill(0.0);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn numeric_gradient(r: &ForceFieldRestraints, pos: &[f64]) -> Vec<f64> {
        let h = 1e-6;
        (0..pos.len())
            .map(|k| {
                let mut p = pos.to_vec();
                p[k] += h;
                let up = r.energy(&p);
                p[k] -= 2.0 * h;
                (up - r.energy(&p)) / (2.0 * h)
            })
            .collect()
    }

    fn sample() -> Vec<f64> {
        vec![
            0.0, 0.0, 0.0, 1.5, 0.1, -0.2, 2.1, 1.4, 0.3, 3.4, 1.6, 1.1, -0.7, -1.1, 0.4,
        ]
    }

    #[test]
    fn analytic_gradient_matches_finite_differences() {
        let pos = sample();
        let mut r = ForceFieldRestraints::new(5);
        r.add_distance(&pos, 0, 3, false, 1.0, 2.0, 50.0).unwrap();
        r.add_distance(&pos, 1, 4, false, 4.0, 5.0, 20.0).unwrap();
        r.add_angle(&pos, 0, 1, 2, false, 150.0, 160.0, 0.5)
            .unwrap();
        r.add_angle(&pos, 1, 2, 3, false, 10.0, 20.0, 0.5).unwrap();
        r.add_torsion(&pos, [0, 1, 2, 3], false, 100.0, 110.0, 0.3)
            .unwrap();
        r.add_torsion(&pos, [4, 0, 1, 2], false, 170.0, 180.0, 0.3)
            .unwrap();
        let mut shifted = pos.clone();
        shifted[9] += 0.5;
        r.add_position(&shifted, 3, 0.1, 30.0).unwrap();
        let mut grad = vec![0.0; pos.len()];
        r.add_gradient(&pos, &mut grad, &mut |i, j| length(sub(&pos, i, j)));
        let numeric = numeric_gradient(&r, &pos);
        for (a, n) in grad.iter().zip(&numeric) {
            assert!((a - n).abs() < 1e-4 * (1.0 + n.abs()), "{a} vs {n}");
        }
        assert!(r.energy(&pos) > 0.0);
    }

    #[test]
    fn relative_bounds_are_zero_at_the_reference() {
        let pos = sample();
        let mut r = ForceFieldRestraints::new(5);
        r.add_distance(&pos, 0, 3, true, 0.0, 0.0, 100.0).unwrap();
        r.add_angle(&pos, 0, 1, 2, true, 0.0, 0.0, 100.0).unwrap();
        r.add_torsion(&pos, [0, 1, 2, 3], true, -5.0, 5.0, 100.0)
            .unwrap();
        r.add_position(&pos, 2, 0.0, 100.0).unwrap();
        assert!(r.energy(&pos).abs() < 1e-18);
    }

    #[test]
    fn torsion_interval_wraps_through_180() {
        let r = TorsionRestraint {
            atoms: [0, 1, 2, 3],
            min: normalize_angle_deg(170.0),
            max: normalize_angle_deg(190.0),
            k: 1.0,
        };
        assert_eq!(r.term(175.0), 0.0);
        assert_eq!(r.term(-175.0), 0.0);
        assert!((r.term(160.0) + 10.0).abs() < 1e-12);
        assert!((r.term(-160.0) - 10.0).abs() < 1e-12);
    }

    #[test]
    fn invalid_restraints_are_refused() {
        let pos = sample();
        let mut r = ForceFieldRestraints::new(5);
        assert!(matches!(
            r.add_fixed_point(5),
            Err(RestraintError::AtomIndexOutOfRange { .. })
        ));
        assert!(matches!(
            r.add_distance(&pos, 1, 1, false, 1.0, 2.0, 1.0),
            Err(RestraintError::RepeatedAtom { index: 1 })
        ));
        assert!(matches!(
            r.add_distance(&pos, 0, 1, false, 2.0, 1.0, 1.0),
            Err(RestraintError::InvertedBounds { .. })
        ));
        assert!(matches!(
            r.add_angle(&pos, 0, 1, 2, false, 100.0, 190.0, 1.0),
            Err(RestraintError::AngleOutOfRange { .. })
        ));
        assert!(matches!(
            r.add_torsion(&pos, [0, 1, 2, 3], false, 0.0, 1.0, f64::NAN),
            Err(RestraintError::NonFinite { .. })
        ));
        assert!(matches!(
            r.add_position(&pos, 0, -1.0, 1.0),
            Err(RestraintError::NegativeDisplacement { .. })
        ));
        assert!(matches!(
            r.add_position(&pos[..3], 0, 0.0, 1.0),
            Err(RestraintError::BadReference { .. })
        ));
        assert!(r.is_empty());
        r.add_fixed_point(2).unwrap();
        r.add_fixed_point(2).unwrap();
        assert_eq!(r.fixed_points(), &[2]);
        assert!(!r.has_contributions());
        let mut grad = vec![1.0; 15];
        r.zero_fixed_points(&mut grad);
        assert_eq!(&grad[6..9], &[0.0; 3]);
        r.clear();
        assert!(r.is_empty());
        for error in [
            RestraintError::AtomIndexOutOfRange {
                index: 9,
                atom_count: 5,
            },
            RestraintError::RepeatedAtom { index: 1 },
            RestraintError::InvertedBounds { min: 2.0, max: 1.0 },
            RestraintError::AngleOutOfRange { value: 190.0 },
            RestraintError::NonFinite { name: "x" },
            RestraintError::NegativeDisplacement { value: -1.0 },
            RestraintError::BadReference {
                expected: 15,
                got: 3,
            },
        ] {
            assert!(!error.to_string().is_empty());
        }
    }
}
