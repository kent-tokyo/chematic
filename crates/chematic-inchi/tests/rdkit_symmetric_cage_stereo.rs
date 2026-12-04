//! RDKit 2026.09.3 legacy stereo cleanup on symmetric cages.
#![cfg(feature = "native-inchi")]
use chematic_inchi::standard_inchi;
use chematic_smiles::parse;

#[test]
fn nonstereogenic_tags_are_omitted_from_standard_inchi() {
    for (smiles, expected) in [
        (
            "C1[C@@H]2C[C@H]3C[C@@H]1C[C@H](C2)C3",
            "InChI=1S/C10H16/c1-7-2-9-4-8(1)5-10(3-7)6-9/h7-10H,1-6H2",
        ),
        (
            "C1C[C@]23CC[C@@]1(CC2)C3",
            "InChI=1S/C9H14/c1-2-9-5-3-8(1,7-9)4-6-9/h1-7H2",
        ),
        (
            "N[C@@]12CC[C@@H](CC1)CC2",
            "InChI=1S/C8H15N/c9-8-4-1-7(2-5-8)3-6-8/h7H,1-6,9H2",
        ),
        (
            "C[N@+]12CCC(CC1)CC2",
            "InChI=1S/C8H16N/c1-9-5-2-8(3-6-9)4-7-9/h8H,2-7H2,1H3/q+1",
        ),
    ] {
        assert_eq!(
            standard_inchi(&parse(smiles).unwrap()).unwrap(),
            expected,
            "{smiles}"
        );
    }
}

#[test]
fn genuine_cyclic_and_acyclic_stereo_survives() {
    for (smiles, expected) in [
        (
            "C[C@H]1CC[C@@H](C)CC1",
            "InChI=1S/C8H16/c1-7-3-5-8(2)6-4-7/h7-8H,3-6H2,1-2H3/t7-,8+",
        ),
        (
            "C[C@H]1CC[C@H](C)CC1",
            "InChI=1S/C8H16/c1-7-3-5-8(2)6-4-7/h7-8H,3-6H2,1-2H3/t7-,8-",
        ),
        ("C[C@H](O)F", "InChI=1S/C2H5FO/c1-2(3)4/h2,4H,1H3/t2-/m0/s1"),
        (
            "C[C@@H](O)F",
            "InChI=1S/C2H5FO/c1-2(3)4/h2,4H,1H3/t2-/m1/s1",
        ),
    ] {
        assert_eq!(
            standard_inchi(&parse(smiles).unwrap()).unwrap(),
            expected,
            "{smiles}"
        );
    }
}

#[test]
fn standard_inchi_does_not_mutate_source_stereo() {
    let mol = parse("C1[C@@H]2C[C@H]3C[C@@H]1C[C@H](C2)C3").unwrap();
    let before: Vec<_> = mol.atoms().map(|(_, atom)| atom.chirality).collect();
    standard_inchi(&mol).unwrap();
    let after: Vec<_> = mol.atoms().map(|(_, atom)| atom.chirality).collect();
    assert_eq!(before, after);
}

#[test]
fn unsupported_index_mapping_preserves_declared_stereo() {
    let mol = parse("[C@](Br)(Cl)(F)[H]").unwrap();
    assert!(chematic_smiles::rdkit_legacy_stereo(&mol).is_err());
    assert_eq!(
        standard_inchi(&mol).unwrap(),
        "InChI=1S/CHBrClF/c2-1(3)4/h1H/t1-/m1/s1"
    );
}
