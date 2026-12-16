//! Neighbour count behind the `d` SMARTS primitive.

use chematic_core::{AtomIdx, Molecule};

/// Non-hydrogen degree for `[d<n>]`, as RDKit `queryAtomNonHydrogenDegree`:
/// a hydrogen neighbour counts when it carries an isotope label above 1
/// (deuterium, tritium), so `[2H]C([2H])Cl` has a `d3` carbon.
pub(crate) fn smarts_heavy_degree(mol: &Molecule, idx: AtomIdx) -> usize {
    mol.neighbors(idx)
        .filter(|(nb, _)| {
            let atom = mol.atom(*nb);
            atom.element.atomic_number() != 1 || atom.isotope.is_some_and(|mass| mass > 1)
        })
        .count()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn degrees(smiles: &str) -> Vec<usize> {
        let mol = chematic_smiles::parse(smiles).unwrap();
        (0..mol.atom_count())
            .map(|i| smarts_heavy_degree(&mol, AtomIdx(i as u32)))
            .collect()
    }

    #[test]
    fn isotopic_hydrogen_counts_like_rdkit() {
        assert_eq!(degrees("[2H]C([2H])Cl")[1], 3);
        assert_eq!(degrees("[3H]CCl")[1], 2);
        assert_eq!(degrees("[1H]C([1H])Cl")[1], 1);
        assert_eq!(degrees("[H]C([H])Cl")[1], 1);
    }
}
