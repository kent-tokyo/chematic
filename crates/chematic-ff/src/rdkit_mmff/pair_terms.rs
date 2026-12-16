//! Read-only view of the prepared bond-stretch and nonbonded pair terms, for
//! the Lean gradient check in `formal/geom` (not a stable API).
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
