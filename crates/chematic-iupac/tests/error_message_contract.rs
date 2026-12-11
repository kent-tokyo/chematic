use chematic_core::MoleculeBuilder;
use chematic_iupac::{IupacError, name};

#[test]
fn naming_errors_distinguish_empty_and_out_of_scope_structures() {
    let empty = name(&MoleculeBuilder::new().build()).unwrap_err();
    assert_eq!(empty, IupacError::Empty);
    assert_eq!(empty.to_string(), "empty molecule");
    let mixture = chematic_smiles::parse("C.O").unwrap();
    let unsupported = name(&mixture).unwrap_err();
    assert_eq!(unsupported, IupacError::NotSupported);
    assert!(unsupported.to_string().contains("not supported"));
}

#[test]
fn numbering_refuses_empty_and_long_alkyl_substituents() {
    let empty = chematic_iupac::name_with_numbering(&MoleculeBuilder::new().build()).unwrap_err();
    assert_eq!(empty, IupacError::Empty);
    // 6-pentylundecane: the specific namers stop at butyl; the general
    // namer spells any alkyl prefix (#1907).
    let branched = chematic_smiles::parse("CCCCCC(CCCCC)CCCCC").unwrap();
    assert_eq!(name(&branched).unwrap(), "6-pentylundecane");
    // A carbon-carbon double bond outside a ring stays out of scope.
    let alkene = chematic_smiles::parse("CC(C)C=CC(C)C").unwrap();
    assert_eq!(name(&alkene).unwrap_err(), IupacError::NotSupported);
}
