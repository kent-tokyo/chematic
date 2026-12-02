//! `AnnotatedMolecule` refusal messages, debug summary and the small
//! accessors around the metadata-preserving edit API.

use chematic_core::annotated::{AnnotatedMolecule, Conformer, EditError, SGroup, SourceRef};
use chematic_core::{
    Atom, AtomIdx, BondIdx, BondOrder, EditIndexMap, Element, Molecule, MoleculeBuilder,
    RenumberError,
};

fn ethanol() -> Molecule {
    let mut b = MoleculeBuilder::new();
    let c1 = b.add_atom(Atom::new(Element::C));
    let c2 = b.add_atom(Atom::new(Element::C));
    let o = b.add_atom(Atom::new(Element::O));
    b.add_bond(c1, c2, BondOrder::Single).unwrap();
    b.add_bond(c2, o, BondOrder::Single).unwrap();
    b.build()
}

fn sgroup(atoms: Vec<AtomIdx>, bonds: Vec<BondIdx>) -> SGroup {
    SGroup {
        kind: "DAT".into(),
        atoms,
        bonds,
        parent: None,
        fields: Vec::new(),
    }
}

#[test]
fn edit_errors_explain_what_was_refused() {
    let index = EditError::Index(RenumberError::DuplicateAtom(AtomIdx(1)));
    assert_eq!(
        index.to_string(),
        RenumberError::DuplicateAtom(AtomIdx(1)).to_string()
    );
    let size = EditError::SizeMismatch {
        field: "conformer",
        expected: 3,
        actual: 2,
    };
    assert_eq!(size.to_string(), "conformer has 2 entries, expected 3");
    let sgroup = EditError::InvalidSGroup {
        sgroup: 4,
        reason: "bond member out of range",
    };
    assert_eq!(sgroup.to_string(), "S-group 4: bond member out of range");
    assert_eq!(
        EditError::ConformerMismatch.to_string(),
        "inserted molecule has a different conformer layout"
    );
}

#[test]
fn sgroup_with_out_of_range_bond_is_refused() {
    let mut doc = AnnotatedMolecule::new(ethanol(), 0);
    let err = doc
        .add_sgroup(sgroup(vec![AtomIdx(0)], vec![BondIdx(9)]))
        .unwrap_err();
    assert_eq!(
        err,
        EditError::InvalidSGroup {
            sgroup: 0,
            reason: "bond member out of range",
        }
    );
}

#[test]
fn duplicate_removed_bond_is_refused_and_leaves_document_unchanged() {
    let mut doc = AnnotatedMolecule::new(ethanol(), 0);
    let err = doc
        .apply_remove_bonds(&[BondIdx(0), BondIdx(0)])
        .unwrap_err();
    assert!(matches!(err, EditError::Index(_)), "{err}");
    assert_eq!(doc.molecule().bond_count(), 2);
}

#[test]
fn property_set_twice_keeps_one_entry_with_the_latest_value() {
    let mut doc = AnnotatedMolecule::new(ethanol(), 0);
    doc.set_property("name", "first");
    doc.set_property("name", "second");
    assert_eq!(doc.properties().len(), 1);
    assert_eq!(doc.property("name"), Some("second"));
}

#[test]
fn bond_source_override_and_unwrapping() {
    let mut doc = AnnotatedMolecule::new(ethanol(), 0);
    let source = SourceRef { input: 7, index: 3 };
    doc.set_bond_source(BondIdx(1), Some(source));
    assert_eq!(doc.bond_source(BondIdx(1)), Some(source));
    doc.add_conformer(Conformer {
        is_3d: true,
        points: vec![[0.0; 3]; 3],
    })
    .unwrap();
    let debug = format!("{doc:?}");
    assert!(debug.starts_with("AnnotatedMolecule"), "{debug}");
    assert!(
        debug.contains("atoms: 3") && debug.contains("conformers: 1"),
        "{debug}"
    );
    assert_eq!(doc.into_molecule().atom_count(), 3);
}

#[test]
fn identity_index_map_keeps_every_index() {
    let map = EditIndexMap::identity(3, 2);
    assert_eq!(map.atom(AtomIdx(2)), Some(AtomIdx(2)));
    assert_eq!(map.bond(BondIdx(1)), Some(BondIdx(1)));
    assert_eq!(map.atom(AtomIdx(3)), None);
}

#[test]
fn index_fields_are_checked_against_the_molecule_and_sgroup() {
    use chematic_core::annotated::SGroupIndexField;
    let mut doc = AnnotatedMolecule::new(ethanol(), 0);
    let field = |atoms: Vec<Option<AtomIdx>>, bonds: Vec<Option<BondIdx>>| SGroupIndexField {
        key: "SAP".into(),
        atoms,
        bonds,
        text: "1".into(),
    };
    let reason = |result: Result<(), EditError>| match result {
        Err(EditError::InvalidSGroup { reason, .. }) => reason,
        other => panic!("expected InvalidSGroup, got {other:?}"),
    };
    assert_eq!(
        reason(doc.add_sgroup_index_field(0, field(vec![Some(AtomIdx(0))], vec![]))),
        "no such S-group"
    );
    let g = doc.add_sgroup(sgroup(vec![AtomIdx(0)], vec![])).unwrap();
    assert_eq!(
        reason(doc.add_sgroup_index_field(g, field(vec![Some(AtomIdx(3))], vec![]))),
        "index field atom out of range"
    );
    assert_eq!(
        reason(doc.add_sgroup_index_field(g, field(vec![None], vec![Some(BondIdx(2))]))),
        "index field bond out of range"
    );
    doc.add_sgroup_index_field(
        g,
        field(vec![Some(AtomIdx(0)), None], vec![Some(BondIdx(1))]),
    )
    .unwrap();
    assert_eq!(doc.sgroup_index_fields(g).len(), 1);
    doc.apply_replace_atom(AtomIdx(2), Atom::new(Element::N))
        .unwrap();
    assert_eq!(doc.molecule().atom(AtomIdx(2)).element, Element::N);
    assert_eq!(doc.sgroup_index_fields(g).len(), 1);
}
