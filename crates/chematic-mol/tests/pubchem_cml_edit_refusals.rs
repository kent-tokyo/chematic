//! Refusals of coordinate-preserving writers when an edit cannot be
//! represented in the source record, and of CML reactions whose molecules
//! cannot be expressed as reaction SMILES.

use chematic_mol::{parse_cml_reaction, parse_pubchem_json, write_pubchem_json};

#[test]
fn pubchem_json_refuses_non_finite_and_absent_axis_edits() {
    let input = r#"{"atoms":{"aid":[1,2],"element":[8,1]},"coords":[{"type":[2],"aid":[1,2],"conformers":[{"x":[0,1],"y":[0,0],"z":[0,0]}]}]}"#;
    let mut compound = parse_pubchem_json(input).unwrap().remove(0);
    compound.conformers[0].positions[1][0] = f64::NAN;
    assert!(write_pubchem_json(&[compound]).is_err());

    let flat = r#"{"atoms":{"aid":[1,2],"element":[8,1]},"coords":[{"type":[2],"aid":[1,2],"conformers":[{"x":[0,1],"y":[0,0]}]}]}"#;
    let Ok(mut parsed) = parse_pubchem_json(flat) else {
        return;
    };
    let mut compound = parsed.remove(0);
    compound.conformers[0].positions[1][2] = 1.5;
    assert!(write_pubchem_json(&[compound]).is_err());
}

#[test]
fn cml_reaction_refuses_zero_order_bonds() {
    let input = r#"<cml><moleculeList><molecule id="m0"><atomArray><atom id="a1" elementType="C"/><atom id="a2" elementType="O"/></atomArray><bondArray><bond atomRefs2="a1 a2" order="0"/></bondArray></molecule><molecule id="m1"><atomArray><atom id="b1" elementType="O"/></atomArray></molecule></moleculeList><reactionList><reaction><reactantList><reactant><molecule ref="m0"/></reactant></reactantList><productList><product><molecule ref="m1"/></product></productList></reaction></reactionList></cml>"#;
    let error = parse_cml_reaction(input).unwrap_err();
    assert!(error.contains("unsupported by reaction SMILES"), "{error}");
}
