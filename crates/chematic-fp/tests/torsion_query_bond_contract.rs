//! Topological torsions accept the bond orders that have no RDKit-SMILES form.

use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};
use chematic_fp::rdkit_torsion_counts;

#[test]
fn quadruple_and_query_bonds_still_give_one_torsion() {
    for order in [BondOrder::Quadruple, BondOrder::QueryDoubleOrAromatic] {
        let mut builder = MoleculeBuilder::new();
        let atoms: Vec<_> = (0..4)
            .map(|_| builder.add_atom(Atom::new(Element::C)))
            .collect();
        builder
            .add_bond(atoms[0], atoms[1], BondOrder::Single)
            .unwrap();
        builder.add_bond(atoms[1], atoms[2], order).unwrap();
        builder
            .add_bond(atoms[2], atoms[3], BondOrder::Single)
            .unwrap();
        let counts = rdkit_torsion_counts(&builder.build(), 2048);
        assert_eq!(counts.iter().map(|&(_, n)| n).sum::<u32>(), 1, "{order:?}");
    }
}
