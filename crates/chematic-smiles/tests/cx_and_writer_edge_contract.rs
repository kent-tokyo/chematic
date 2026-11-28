//! CXSMILES field continuations and malformed entries, and writer stereo
//! remapping for three-ligand square-planar centres and allenes.
use chematic_core::{BondIdx, BondOrder};
use chematic_smiles::{canonical_smiles, parse, parse_cxsmiles, write};

#[test]
fn cx_multi_value_fields_continue_after_commas_and_skip_bad_items() {
    let cx = parse_cxsmiles("C=CC=CC=C |w:0,2,x,99|").unwrap();
    assert_eq!(cx.wavy_bonds, [BondIdx(0), BondIdx(2)]);
    let cx = parse_cxsmiles("CC.CC |Z:0,1,x,9|").unwrap();
    assert!(cx.mol.bonds().all(|(_, b)| b.order == BondOrder::Zero));
}

#[test]
fn cx_atom_props_skip_short_bad_and_out_of_range_entries() {
    let cx = parse_cxsmiles("CCC |atomProp:0.a:1.k.v:x.k.v:9.k.v|").unwrap();
    assert_eq!(cx.atom_props.len(), 1);
    assert_eq!(cx.atom_props[0].atom.0, 1);
    assert_eq!(
        (
            cx.atom_props[0].key.as_str(),
            cx.atom_props[0].value.as_str()
        ),
        ("k", "v")
    );
}

#[test]
fn cx_radicals_skip_bad_class_missing_atoms_and_out_of_range_atoms() {
    let radicals = |s: &str| parse_cxsmiles(s).unwrap().atom_radicals;
    assert_eq!(radicals("CCC |^1:0,x,9|"), [Some(1), None, None]);
    assert_eq!(radicals("CCC |^x:0|"), [None, None, None]);
    assert_eq!(radicals("CCC |^1|"), [None, None, None]);
}

#[test]
fn dangling_bond_before_dot_or_branch_close_is_an_error() {
    for s in ["C=.C", "C(C=)C"] {
        let Err(error) = parse(s) else {
            panic!("{s} parsed")
        };
        assert!(error.to_string().contains("unexpected end"), "{s}");
    }
}

#[track_caller]
fn assert_stable(smiles: &str) {
    let mol = parse(smiles).unwrap();
    assert_eq!(
        write(&parse(&write(&mol)).unwrap()),
        write(&mol),
        "{smiles}"
    );
    let canonical = canonical_smiles(&mol);
    assert_eq!(
        canonical_smiles(&parse(&canonical).unwrap()),
        canonical,
        "{smiles}"
    );
}

#[test]
fn three_ligand_square_planar_and_allene_stereo_round_trip() {
    for smiles in [
        "[Pt@SP1](F)(Cl)Br",
        "F[Pt@SP2](Cl)Br",
        "[Pt@SP3](Cl)(Br)F",
        "Cl[Pt@SP1]1(F)CC1",
        "[Pt@SP1]1(F)(Cl)CC1",
        "C[C@]1=C=C1",
        "C1=C=C=C1",
        "CC=[C@]=CC",
        "C/C=C=C=C/C",
        "[CH3]C=[C@]=C(C)C",
        "F/C=C=C=C/F",
        "F/C(Cl)=C=C=C(Br)/F",
        "C/C=C=C=C=C=C/C",
    ] {
        assert_stable(smiles);
    }
}
