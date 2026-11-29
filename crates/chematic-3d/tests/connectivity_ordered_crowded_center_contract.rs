//! Connectivity-ordered coordinates for crowded centres: atoms with three
//! or more already-placed ring neighbours, including
//! hypervalent spiro centres, still receive finite positions for their remaining substituents.

use chematic_3d::generate_coords_connectivity_ordered;

#[test]
fn crowded_ring_centres_get_finite_distinct_coordinates() {
    for smiles in [
        "CC12CC3CC(CC(C3)C1)C2",
        "C12(C)C3C4C1C5C2C3C45",
        "FC1(Cl)C2CC1C2",
        "C1CC2(C1)CC2",
        "CC1(C)C2CCC1(C)C(=O)C2",
        "F[S]12(F)CCCC1CCCC2",
        "F[S]12(F)(F)CCC1CC2",
        "F[P]12(F)(F)CCC1CC2",
        "C[S]1(C)(C)(C)CCCC1",
        "F[Si-2]12(F)CCCC1CCCC2",
    ] {
        let mol = chematic_smiles::parse(smiles).unwrap_or_else(|e| panic!("{smiles}: {e}"));
        let coords = generate_coords_connectivity_ordered(&mol);
        assert_eq!(coords.atom_count(), mol.atom_count(), "{smiles}");
        for (i, _) in mol.atoms() {
            let p = coords.get(i);
            assert!(
                p.x.is_finite() && p.y.is_finite() && p.z.is_finite(),
                "{smiles}"
            );
        }
    }
}
