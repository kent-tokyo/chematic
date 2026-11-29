use chematic_core::{Atom, BondOrder, Element, Molecule, MoleculeBuilder};
use chematic_fp::{rdkit_layered_fp, rdkit_morgan_ecfp4_bitvec, rdkit_rdk_fp};

fn pair(order: BondOrder) -> Molecule {
    let mut builder = MoleculeBuilder::new();
    let a = builder.add_atom(Atom::new(Element::C));
    let b = builder.add_atom(Atom::new(Element::C));
    let c = builder.add_atom(Atom::new(Element::O));
    builder.add_bond(a, b, order).unwrap();
    builder.add_bond(b, c, BondOrder::Single).unwrap();
    builder.build()
}

#[test]
fn quadruple_and_zero_order_bonds_hash_without_panicking() {
    let quadruple = chematic_smiles::parse("[Cr]$[Cr]").unwrap();
    for mol in [quadruple, pair(BondOrder::Zero)] {
        let _ = rdkit_morgan_ecfp4_bitvec(&mol);
        let _ = rdkit_layered_fp(&mol);
        let _ = rdkit_rdk_fp(&mol);
    }
}
