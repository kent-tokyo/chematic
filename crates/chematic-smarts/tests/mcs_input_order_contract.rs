//! An exhaustive MCS must not depend on which input comes first.
//!
//! The atom-objective search used to exclude a frontier atom for the rest of
//! a branch after trying to attach it to the current mapping. With
//! non-induced matching the atom can still join later through another atom,
//! when none of its edges to the current mapping is common, so the first
//! input's graph could hide a larger common substructure. Found by the Lean
//! differential test in `formal/graph`.

use chematic_core::{
    Atom, BondOrder, Element, Molecule,
    molecule::{AtomIdx, MoleculeBuilder},
};
use chematic_smarts::{McsConfig, McsOutcome, find_mcs_with_config_checked};

fn exhaustive_size(first: &Molecule, second: &Molecule) -> (usize, usize) {
    match find_mcs_with_config_checked(&[first, second], &McsConfig::default()) {
        McsOutcome::Exhaustive(q) => (q.atoms.len(), q.bonds.len()),
        other => panic!("search should finish: {other:?}"),
    }
}

fn graph(atoms: &[Element], bonds: &[(u32, u32, BondOrder)]) -> Molecule {
    let mut builder = MoleculeBuilder::new();
    for &element in atoms {
        builder.add_atom(Atom::new(element));
    }
    for &(a, b, order) in bonds {
        builder.add_bond(AtomIdx(a), AtomIdx(b), order).unwrap();
    }
    builder.build()
}

#[test]
fn frontier_atom_reached_through_a_later_atom() {
    use BondOrder::{Aromatic as Ar, Double as D, Single as S};
    use Element as E;
    // N0..C3 are pairwise bonded; the common path is C2=N0-C3:N1, where N1
    // is not commonly bonded to N0 or C2.
    let a = graph(
        &[E::N, E::N, E::C, E::C],
        &[
            (0, 1, Ar),
            (2, 3, D),
            (3, 1, Ar),
            (2, 0, D),
            (1, 2, S),
            (3, 0, S),
        ],
    );
    let b = graph(
        &[E::C, E::N, E::N, E::C, E::O, E::O, E::C, E::C, E::C],
        &[
            (0, 8, Ar),
            (0, 2, D),
            (2, 3, S),
            (1, 3, Ar),
            (1, 0, D),
            (8, 5, S),
            (8, 7, Ar),
            (6, 8, S),
            (1, 7, D),
            (3, 6, Ar),
            (8, 4, S),
            (7, 5, S),
        ],
    );
    assert_eq!(exhaustive_size(&a, &b), (4, 3));
    assert_eq!(exhaustive_size(&b, &a), (4, 3));
}

#[test]
fn real_molecule_pairs_are_order_independent() {
    // ChEMBL accuracy corpus lines 1391/1392 and 4646/4647: one order used
    // to return 9 and 13 atoms.
    for (left, right, expected) in [
        (
            "N=C(N)c1ccc2[nH]c(Cc3cccc(CCc4ccccc4)c3)cc2c1",
            "CN1CC=C(c2c[nH]c3ccc(NS(C)(=O)=O)cc23)CC1",
            (10, 9),
        ),
        (
            "CCCN1CCC2(c3cccc(O)c3)CC1Cc1[nH]c3ccccc3c12",
            "CC[C@@H](c1ccc(O)cc1)[C@H](CCCC(=O)N(CC)CC)c1ccc(O)cc1",
            (15, 14),
        ),
    ] {
        let a = chematic_smiles::parse(left).unwrap();
        let b = chematic_smiles::parse(right).unwrap();
        let (ab, ba) = (exhaustive_size(&a, &b), exhaustive_size(&b, &a));
        assert_eq!(ab, expected, "{left} / {right}");
        assert_eq!(ba, expected, "{right} / {left}");
    }
}
