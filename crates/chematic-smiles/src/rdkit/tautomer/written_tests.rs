use super::super::super::{parse, sanitize, stereo};
use super::*;

fn model(smiles: &str) -> Mol {
    let chematic = crate::parse(smiles).unwrap();
    let mut mol = parse::from_chematic(&chematic).unwrap();
    sanitize::remove_hs(&mut mol, true).unwrap();
    stereo::legacy_stereo_perception(&mut mol, true, true);
    mol
}

#[test]
fn hydrogen_storage_does_not_change_the_key() {
    let implicit = model("CC(=O)Nc1ccccc1");
    let mut explicit = implicit.clone();
    explicit.atoms[0].num_explicit_hs = 3;
    explicit.atoms[0].no_implicit = true;
    assert_eq!(key(&implicit), key(&explicit));
    assert_eq!(
        smiles(&implicit, false).unwrap(),
        smiles(&explicit, false).unwrap()
    );
}

#[test]
fn different_molecules_have_different_keys() {
    let base = model("CC(=O)Nc1ccccc1");
    for edit in [
        |mol: &mut Mol| mol.atoms[0].isotope = 13,
        |mol: &mut Mol| mol.atoms[0].charge = 1,
        |mol: &mut Mol| mol.atoms[0].map = Some(0),
        |mol: &mut Mol| mol.atoms[0].radicals = 1,
    ] {
        let mut other = base.clone();
        edit(&mut other);
        assert_ne!(key(&base), key(&other));
    }
}

#[test]
fn cached_smiles_is_the_writers() {
    let mol = model("C[C@H](O)/C=C/C(=O)c1ccc(O)cc1");
    let mut written = Written::default();
    for _ in 0..2 {
        assert_eq!(
            written.smiles(&mol, false, true).unwrap(),
            smiles(&mol, false).unwrap()
        );
    }
    assert_eq!(written.0.len(), 1);
    written.smiles(&mol, false, false).unwrap();
    assert_eq!(written.0.len(), 1);
}
