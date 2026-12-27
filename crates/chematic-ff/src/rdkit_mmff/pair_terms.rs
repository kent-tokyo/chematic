//! Read-only view of the prepared bond-stretch, nonbonded pair, angle,
//! stretch-bend, out-of-plane and torsion terms, for the Lean gradient checks
//! in `formal/geom` (not a stable API).
use super::RdkitMmffField;

/// One prepared nonbonded pair: atoms, optional van der Waals `(R*, ε)` and
/// optional electrostatic `(screened charge term, is 1-4)`.
#[doc(hidden)]
pub type FormalNonbondedTerm = (usize, usize, Option<(f64, f64)>, Option<(f64, bool)>);

impl RdkitMmffField {
    /// Prepared bond-stretch terms `(i, j, r0, kb)`.
    #[doc(hidden)]
    pub fn formal_bond_terms(&self) -> &[(usize, usize, f64, f64)] {
        &self.bonds
    }

    /// Prepared angle bends `(i, j, k, theta0, ka, linear)`.
    #[doc(hidden)]
    pub fn formal_angle_terms(&self) -> &[(usize, usize, usize, f64, f64, bool)] {
        &self.angles
    }

    /// Prepared stretch-bends `(i, j, k, r1, r2, theta0, k1, k2)`.
    #[doc(hidden)]
    #[allow(clippy::type_complexity)]
    pub fn formal_stretch_bend_terms(&self) -> &[(usize, usize, usize, f64, f64, f64, f64, f64)] {
        &self.stretch_bends
    }

    /// Prepared out-of-plane bends `(i, j, k, l, koop)`.
    #[doc(hidden)]
    pub fn formal_oop_terms(&self) -> &[(usize, usize, usize, usize, f64)] {
        &self.oops
    }

    /// Prepared torsions `(i, j, k, l, v1, v2, v3)`.
    #[doc(hidden)]
    #[allow(clippy::type_complexity)]
    pub fn formal_torsion_terms(&self) -> &[(usize, usize, usize, usize, f64, f64, f64)] {
        &self.torsions
    }

    /// Prepared nonbonded pairs, in evaluation order.
    #[doc(hidden)]
    pub fn formal_nonbonded_terms(&self) -> Vec<FormalNonbondedTerm> {
        self.nonbonded
            .iter()
            .map(|t| (t.i, t.j, t.vdw, t.ele.map(|(_, q, is14)| (q, is14))))
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::{COORDS, paracetamol};
    use super::super::{MmffVariant, RdkitMmffField};

    #[test]
    fn angle_and_torsion_terms_are_exposed() {
        let mol = paracetamol();
        let ff = RdkitMmffField::with_terms(
            &mol,
            &COORDS,
            MmffVariant::Mmff94,
            100.0,
            false,
            [false, true, true, true, true, false, false],
        )
        .unwrap();
        assert!(!ff.formal_angle_terms().is_empty());
        assert!(!ff.formal_stretch_bend_terms().is_empty());
        assert!(!ff.formal_oop_terms().is_empty());
        assert!(!ff.formal_torsion_terms().is_empty());
    }

    #[test]
    fn pair_terms_expose_bonds_and_nonbonded_pairs() {
        let mol = paracetamol();
        let ff = RdkitMmffField::with_terms(
            &mol,
            &COORDS,
            MmffVariant::Mmff94,
            100.0,
            false,
            [true, false, false, false, false, true, true],
        )
        .unwrap();
        assert_eq!(ff.formal_bond_terms().len(), mol.bond_count());
        let pairs = ff.formal_nonbonded_terms();
        assert!(pairs.iter().any(|t| t.2.is_some() && t.3.is_some()));
        assert!(pairs.iter().any(|t| t.3.is_some_and(|(_, is14)| is14)));
    }
}
