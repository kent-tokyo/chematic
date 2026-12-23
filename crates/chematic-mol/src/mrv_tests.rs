
use super::*;
use chematic_core::BondIdx;

const ETHANOL: &str = r#"<cml><MDocument><MChemicalStruct><molecule molID="m1">
        <atomArray>
            <atom id="a1" elementType="C" x2="0.0" y2="0.0"/>
            <atom id="a2" elementType="C" x2="1.0" y2="0.0"/>
            <atom id="a3" elementType="O" x2="2.0" y2="0.0"/>
        </atomArray>
        <bondArray>
            <bond id="b1" atomRefs2="a1 a2" order="1"/>
            <bond id="b2" atomRefs2="a2 a3" order="1"/>
        </bondArray>
    </molecule></MChemicalStruct></MDocument></cml>"#;

#[test]
fn parses_basic_molecule_with_2d_coords() {
    let rec = parse_mrv(ETHANOL).unwrap();
    assert_eq!(rec.mol.atom_count(), 3);
    assert_eq!(rec.mol.bond_count(), 2);
    let coords = rec.coordinates_2d.unwrap();
    assert_eq!(coords.len(), 3);
    assert_eq!(coords[2], [2.0, 0.0]);
}

#[test]
fn parses_charge_isotope_atom_map() {
    let mrv = r#"<cml><MDocument><MChemicalStruct><molecule>
            <atomArray>
                <atom id="a1" elementType="N" formalCharge="1" isotope="15" mrvMap="7"/>
                <atom id="a2" elementType="C"/>
            </atomArray>
            <bondArray><bond atomRefs2="a1 a2" order="1"/></bondArray>
        </molecule></MChemicalStruct></MDocument></cml>"#;
    let rec = parse_mrv(mrv).unwrap();
    let (_, atom) = rec.mol.atoms().next().unwrap();
    assert_eq!(atom.charge, 1);
    assert_eq!(atom.isotope, Some(15));
    assert_eq!(atom.atom_map, Some(7));
}

#[test]
fn aromatic_bond_marks_both_atoms_aromatic() {
    let mrv = r#"<cml><MDocument><MChemicalStruct><molecule>
            <atomArray>
                <atom id="a1" elementType="C"/>
                <atom id="a2" elementType="C"/>
            </atomArray>
            <bondArray><bond atomRefs2="a1 a2" order="A"/></bondArray>
        </molecule></MChemicalStruct></MDocument></cml>"#;
    let rec = parse_mrv(mrv).unwrap();
    assert!(rec.mol.atoms().all(|(_, a)| a.aromatic));
}

#[test]
fn writer_kekulizes_benzene_by_default() {
    let rec = MoleculeRecord::new(chematic_smiles::parse("c1ccccc1").unwrap());
    let written = write_mrv(&rec, &MrvWriteOptions::default()).unwrap();
    assert!(!written.contains(r#"order="A""#));
    assert!(written.contains(r#"order="2""#));

    // kekulize=false preserves the aromatic bond order token instead.
    let opts = MrvWriteOptions {
        kekulize: false,
        ..MrvWriteOptions::default()
    };
    let written_aromatic = write_mrv(&rec, &opts).unwrap();
    assert!(written_aromatic.contains(r#"order="A""#));
}

#[test]
fn wedge_and_dash_bond_stereo_round_trip() {
    let mrv = r#"<cml><MDocument><MChemicalStruct><molecule>
            <atomArray>
                <atom id="a1" elementType="C"/>
                <atom id="a2" elementType="C"/>
                <atom id="a3" elementType="C"/>
            </atomArray>
            <bondArray>
                <bond atomRefs2="a1 a2" order="1"><bondStereo>W</bondStereo></bond>
                <bond atomRefs2="a1 a3" order="1"><bondStereo>H</bondStereo></bond>
            </bondArray>
        </molecule></MChemicalStruct></MDocument></cml>"#;
    let rec = parse_mrv(mrv).unwrap();
    let orders: Vec<BondOrder> = rec.mol.bonds().map(|(_, b)| b.order).collect();
    assert_eq!(orders, vec![BondOrder::Up, BondOrder::Down]);

    let written = write_mrv(&rec, &MrvWriteOptions::default()).unwrap();
    let reparsed = parse_mrv(&written).unwrap();
    let reparsed_orders: Vec<BondOrder> = reparsed.mol.bonds().map(|(_, b)| b.order).collect();
    assert_eq!(reparsed_orders, orders);
}

/// Issue #202: `parse_mrv` must convert a 2D wedge + coordinates into
/// `Atom.chirality`, the same wiring `mol2000.rs`/`cdxml.rs` already
/// have via `chematic_perception`. Coordinates and expected result
/// (`Chirality::CounterClockwise`) reused verbatim from
/// `chematic_perception::stereo2d_local`'s own RDKit-calibrated
/// `chfclbr`/`quad_positions` fixture (C-F wedge, F/Cl/Br/I at
/// `(-1.0,0.4)/(0.9,0.7)/(-0.5,-1.1)/(0.8,-0.6)`) -- independently
/// re-confirmed here against a live RDKit oracle
/// (`Chem.MolFromMrvBlock` on this exact MRV text, `rdkit==2026.03.3`):
/// `CHI_TETRAHEDRAL_CCW`, CIP `S`, canonical SMILES `F[C@](Cl)(Br)I`.
#[test]
fn wedge_2d_perceives_tetrahedral_chirality() {
    let mrv = r#"<cml><MDocument><MChemicalStruct><molecule>
            <atomArray>
                <atom id="a1" elementType="C" x2="0.0" y2="0.0"/>
                <atom id="a2" elementType="F" x2="-1.0" y2="0.4"/>
                <atom id="a3" elementType="Cl" x2="0.9" y2="0.7"/>
                <atom id="a4" elementType="Br" x2="-0.5" y2="-1.1"/>
                <atom id="a5" elementType="I" x2="0.8" y2="-0.6"/>
            </atomArray>
            <bondArray>
                <bond id="b1" atomRefs2="a1 a2" order="1"><bondStereo>W</bondStereo></bond>
                <bond id="b2" atomRefs2="a1 a3" order="1"/>
                <bond id="b3" atomRefs2="a1 a4" order="1"/>
                <bond id="b4" atomRefs2="a1 a5" order="1"/>
            </bondArray>
        </molecule></MChemicalStruct></MDocument></cml>"#;
    let rec = parse_mrv(mrv).unwrap();
    let (center, _) = rec.mol.atoms().next().unwrap();
    assert_eq!(
        rec.mol.atom(center).chirality,
        chematic_core::Chirality::CounterClockwise
    );
}

/// Issue #202: `parse_mrv` must convert a 2D double-bond geometry into
/// the `bond_direction` side channel, mirroring `mol2000.rs`/`cdxml.rs`.
/// Coordinates reused verbatim from
/// `chematic_perception::stereo2d_ez_direction`'s own
/// `z_but2ene_assigns_and_matches_legacy_cip_engine` fixture (cis-2-butene) --
/// independently re-confirmed here against a live RDKit oracle
/// (`Chem.MolFromMrvBlock` + `DetectBondStereochemistry` on this exact
/// MRV text): `STEREOZ`, canonical SMILES `C/C=C\C`.
#[test]
fn two_d_coords_perceive_ez_direction() {
    let mrv = r#"<cml><MDocument><MChemicalStruct><molecule>
            <atomArray>
                <atom id="a1" elementType="C" x2="-0.866" y2="0.5"/>
                <atom id="a2" elementType="C" x2="0.0" y2="0.0"/>
                <atom id="a3" elementType="C" x2="1.5" y2="0.0"/>
                <atom id="a4" elementType="C" x2="2.366" y2="0.5"/>
            </atomArray>
            <bondArray>
                <bond id="b1" atomRefs2="a1 a2" order="1"/>
                <bond id="b2" atomRefs2="a2 a3" order="2"/>
                <bond id="b3" atomRefs2="a3 a4" order="1"/>
            </bondArray>
        </molecule></MChemicalStruct></MDocument></cml>"#;
    let rec = parse_mrv(mrv).unwrap();
    let sub_bonds: Vec<BondIdx> = rec
        .mol
        .bonds()
        .filter(|(_, b)| b.order == BondOrder::Single)
        .map(|(bidx, _)| bidx)
        .collect();
    assert_eq!(sub_bonds.len(), 2, "two single (substituent) bonds");
    for &bidx in &sub_bonds {
        assert!(
            rec.mol.bond_direction(bidx).is_some(),
            "substituent bond {bidx:?} must carry a perceived E/Z direction"
        );
    }
}

#[test]
fn disconnected_fragments_share_one_atom_bond_array() {
    let mrv = r#"<cml><MDocument><MChemicalStruct><molecule>
            <atomArray>
                <atom id="a1" elementType="Na" formalCharge="1"/>
                <atom id="a2" elementType="Cl" formalCharge="-1"/>
            </atomArray>
            <bondArray/>
        </molecule></MChemicalStruct></MDocument></cml>"#;
    let rec = parse_mrv(mrv).unwrap();
    assert_eq!(rec.mol.atom_count(), 2);
    assert_eq!(rec.mol.bond_count(), 0);
}

#[test]
fn round_trip_write_then_read_preserves_atoms_and_bonds() {
    let rec = parse_mrv(ETHANOL).unwrap();
    let written = write_mrv(&rec, &MrvWriteOptions::default()).unwrap();
    let reparsed = parse_mrv(&written).unwrap();
    assert_eq!(reparsed.mol.atom_count(), rec.mol.atom_count());
    assert_eq!(reparsed.mol.bond_count(), rec.mol.bond_count());
}

#[test]
fn missing_cml_root_is_error() {
    assert!(matches!(
        parse_mrv("<notcml/>"),
        Err(MrvError::MissingMolecule)
    ));
}

#[test]
fn cml_with_no_molecule_is_lenient_empty_result() {
    let rec = parse_mrv("<cml><MDocument/></cml>").unwrap();
    assert_eq!(rec.mol.atom_count(), 0);
}

#[test]
fn sgroup_nested_molecule_is_unsupported_feature() {
    let mrv = r#"<cml><MDocument><MChemicalStruct><molecule>
            <atomArray><atom id="a1" elementType="C"/></atomArray>
            <bondArray/>
            <molecule role="SuperatomSgroup"><atomArray/></molecule>
        </molecule></MChemicalStruct></MDocument></cml>"#;
    assert!(matches!(
        parse_mrv(mrv),
        Err(MrvError::UnsupportedFeature { .. })
    ));
}

#[test]
fn query_bond_is_unsupported_feature() {
    let mrv = r#"<cml><MDocument><MChemicalStruct><molecule>
            <atomArray><atom id="a1" elementType="C"/><atom id="a2" elementType="C"/></atomArray>
            <bondArray><bond atomRefs2="a1 a2" queryType="SD"/></bondArray>
        </molecule></MChemicalStruct></MDocument></cml>"#;
    assert!(matches!(
        parse_mrv(mrv),
        Err(MrvError::UnsupportedFeature { .. })
    ));
}

#[test]
fn rgroup_placeholder_atom_is_unsupported_feature() {
    let mrv = r#"<cml><MDocument><MChemicalStruct><molecule>
            <atomArray><atom id="a1" elementType="R" rgroupRef="1"/></atomArray>
            <bondArray/>
        </molecule></MChemicalStruct></MDocument></cml>"#;
    assert!(matches!(
        parse_mrv(mrv),
        Err(MrvError::UnsupportedFeature { .. })
    ));
}

#[test]
fn enhanced_stereo_group_is_unsupported_feature() {
    let mrv = r#"<cml><MDocument><MChemicalStruct><molecule>
            <atomArray><atom id="a1" elementType="C" mrvStereoGroup="1"/></atomArray>
            <bondArray/>
        </molecule></MChemicalStruct></MDocument></cml>"#;
    assert!(matches!(
        parse_mrv(mrv),
        Err(MrvError::UnsupportedFeature { .. })
    ));
}

#[test]
fn reaction_list_is_unsupported_feature() {
    let mrv = r#"<cml><reactionList><reaction/></reactionList></cml>"#;
    assert!(matches!(
        parse_mrv(mrv),
        Err(MrvError::UnsupportedFeature { .. })
    ));
}

#[test]
fn duplicate_atom_id_is_error() {
    let mrv = r#"<cml><MDocument><MChemicalStruct><molecule>
            <atomArray>
                <atom id="a1" elementType="C"/>
                <atom id="a1" elementType="O"/>
            </atomArray>
            <bondArray/>
        </molecule></MChemicalStruct></MDocument></cml>"#;
    assert!(matches!(
        parse_mrv(mrv),
        Err(MrvError::DuplicateAtomId { .. })
    ));
}

#[test]
fn unknown_atom_ref_in_bond_is_error() {
    let mrv = r#"<cml><MDocument><MChemicalStruct><molecule>
            <atomArray><atom id="a1" elementType="C"/></atomArray>
            <bondArray><bond atomRefs2="a1 a99" order="1"/></bondArray>
        </molecule></MChemicalStruct></MDocument></cml>"#;
    assert!(matches!(
        parse_mrv(mrv),
        Err(MrvError::UnknownAtomRef { .. })
    ));
}

#[test]
fn unknown_element_symbol_is_error() {
    let mrv = r#"<cml><MDocument><MChemicalStruct><molecule>
            <atomArray><atom id="a1" elementType="Zz"/></atomArray>
            <bondArray/>
        </molecule></MChemicalStruct></MDocument></cml>"#;
    assert!(matches!(
        parse_mrv(mrv),
        Err(MrvError::UnknownElement { .. })
    ));
}

#[test]
fn unterminated_tag_is_malformed_xml_error() {
    assert!(matches!(
        parse_mrv("<cml><MDocument"),
        Err(MrvError::MalformedXml { .. })
    ));
}

#[test]
fn doctype_declaration_is_rejected() {
    let mrv = "<!DOCTYPE foo><cml/>";
    assert!(matches!(
        parse_mrv(mrv),
        Err(MrvError::DtdOrEntityNotAllowed)
    ));
}

#[test]
fn entity_declaration_is_rejected() {
    let mrv = "<cml><!ENTITY xxe SYSTEM \"file:///etc/passwd\"><MDocument/></cml>";
    assert!(matches!(
        parse_mrv(mrv),
        Err(MrvError::DtdOrEntityNotAllowed)
    ));
}

#[test]
fn unsupported_bond_order_writer_error() {
    let mut builder = MoleculeBuilder::new();
    let a = builder.add_atom(Atom::new(Element::C));
    let b = builder.add_atom(Atom::new(Element::C));
    builder.add_bond(a, b, BondOrder::QueryAny).unwrap();
    let rec = MoleculeRecord::new(builder.build());
    assert!(matches!(
        write_mrv(&rec, &MrvWriteOptions::default()),
        Err(MrvError::UnsupportedFeature { .. })
    ));
}
