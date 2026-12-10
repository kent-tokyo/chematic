use std::io::Read;

use chematic_core::Element;
use chematic_mol::{
    MMCIF_ENVIRONMENT_JSON_SCHEMA, MmcifEnvironmentOptions, MmcifMacromolecule, MmcifSelection,
    MmcifSelectionQuery, MmcifStructureError, parse_ccd_component, parse_mmcif_macromolecule,
    parse_mmcif_structure, parse_mol_with_coords_3d,
};
use flate2::read::GzDecoder;
use serde_json::Value;

fn text(bytes: &[u8]) -> String {
    let mut input = String::new();
    GzDecoder::new(bytes).read_to_string(&mut input).unwrap();
    input
}

fn flat(molecule: &chematic_core::Molecule) -> String {
    let mut copy = molecule.clone();
    for index in 0..copy.atom_count() {
        copy.set_chirality(
            chematic_core::AtomIdx(index as u32),
            chematic_core::Chirality::None,
        );
    }
    chematic_smiles::canonical_smiles(&copy)
}

fn read(bytes: &[u8]) -> MmcifMacromolecule {
    parse_mmcif_macromolecule(&text(bytes)).unwrap()
}

#[test]
fn ap5_sdf_round_trips_graph_and_observed_coordinates() {
    let input = text(include_bytes!("fixtures/mmcif_structure/1ake.cif.gz"));
    let structure = parse_mmcif_structure(&input).unwrap();
    let component = parse_ccd_component(include_str!("fixtures/mmcif_structure/AP5.cif")).unwrap();
    let document = structure.document();
    let residues: Vec<_> = document
        .residues
        .iter()
        .enumerate()
        .filter(|(_, r)| r.identity.label_comp_id.as_deref() == Some("AP5"))
        .map(|(i, _)| i)
        .collect();
    assert_eq!(residues.len(), 2);
    for (residue, alt) in residues.into_iter().zip([Some("A"), None]) {
        let output = structure
            .ligand_sdf(residue, &component, alt, true)
            .unwrap();
        assert!(output.stereo_lost);
        assert_eq!(output.source_atom_indices.len(), 57);
        assert_eq!(output.molecule.atom_count(), 57);
        assert!(
            output
                .omitted_hydrogen_ids
                .iter()
                .all(|id| id.starts_with('H'))
        );
        assert_eq!(
            output.omitted_hydrogen_ids.len() + 57,
            component.atoms.len()
        );
        assert!(output.sdf.ends_with("$$$$\n"));
        assert!(output.sdf.contains("> <mmcif_atom_rows>"));
        assert!(output.sdf.contains("> <mmcif_component>\nAP5"));
        let (reread, metadata, coordinates) = parse_mol_with_coords_3d(&output.sdf).unwrap();
        assert!(metadata.name.starts_with("AP5_"));
        // Graph: same elements, charges and bonds (atom order preserved).
        assert_eq!(reread.atom_count(), output.molecule.atom_count());
        for ((_, a), (_, b)) in reread.atoms().zip(output.molecule.atoms()) {
            assert_eq!(a.element, b.element);
            assert_eq!(a.charge, b.charge);
        }
        let bonds = |m: &chematic_core::Molecule| {
            let mut list: Vec<_> = m
                .bonds()
                .map(|(_, b)| {
                    let (x, y) = (b.atom1.0.min(b.atom2.0), b.atom1.0.max(b.atom2.0));
                    (x, y)
                })
                .collect();
            list.sort();
            list
        };
        // Same connectivity; aromatic CCD rings are written in Kekule form,
        // so bond orders are compared through canonical SMILES below.
        assert_eq!(bonds(&reread), bonds(&output.molecule));
        // The CCD stereo is not assignable here (stereo_lost), while the
        // reader perceives tetrahedral parity from the 3D coordinates, so the
        // graphs are compared without atom stereo.
        assert_eq!(flat(&reread), flat(&output.molecule));
        // The heavy-atom graph is the CCD graph without hydrogens.
        let ccd = component.to_molecule(true).unwrap();
        let heavy = chematic_chem::remove_hydrogens(&ccd);
        assert_eq!(flat(&reread), flat(&heavy));
        // Coordinates: the deposited observations, to V2000 precision.
        for ((x, y, z), &row) in coordinates.iter().zip(&output.source_atom_indices) {
            let atom = &document.parsed.atoms[row];
            assert!((x - atom.x).abs() <= 5e-5);
            assert!((y - atom.y).abs() <= 5e-5);
            assert!((z - atom.z).abs() <= 5e-5);
            assert_eq!(document.atom_to_residue[row], residue);
        }
        for (written, &row) in output.coordinates.iter().zip(&output.source_atom_indices) {
            let atom = &document.parsed.atoms[row];
            assert_eq!(*written, [atom.x, atom.y, atom.z]);
        }
        assert_eq!(output.ccd_atom_ids.len(), 57);
        assert!(output.covalent_connection_ids.is_empty());
    }
}

#[test]
fn ligand_with_an_unobserved_heavy_atom_is_refused() {
    let input = "data_x
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
HETATM 1 C C1 LIG A 1 0 0 0
HETATM 2 O O1 LIG A 1 1.4 0 0
";
    let ccd = "data_LIG
_chem_comp.id LIG
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
LIG C1 C 0
LIG O1 O 0
LIG O2 O 0
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
LIG C1 O1 SING
LIG C1 O2 SING
";
    let structure = parse_mmcif_structure(input).unwrap();
    let component = parse_ccd_component(ccd).unwrap();
    let error = structure
        .ligand_sdf(0, &component, None, false)
        .err()
        .unwrap();
    assert!(matches!(&error, MmcifStructureError::UnobservedHeavyAtoms(ids) if ids == &["O2"]));
    assert!(error.to_string().contains("O2"));
    assert!(
        !MmcifStructureError::Output("x".into())
            .to_string()
            .is_empty()
    );
}

#[test]
fn environment_and_selection_json_spell_out_identifiers() {
    let structure = read(include_bytes!("fixtures/mmcif_macromolecule/1stp.cif.gz"));
    let biotin = structure
        .select(&MmcifSelectionQuery::new().component("BTN"))
        .unwrap();
    let envs = structure
        .environments(&biotin, &MmcifEnvironmentOptions::new(4.0).assembly("1"))
        .unwrap();
    let env = &envs[2];
    let json: Value = serde_json::from_str(&structure.environment_json(env).unwrap()).unwrap();
    assert_eq!(json["schema"], MMCIF_ENVIRONMENT_JSON_SCHEMA);
    assert_eq!(json["assembly_id"], "1");
    assert_eq!(json["operation_ids"], serde_json::json!(["3"]));
    let atoms = json["atoms"].as_array().unwrap();
    let residues = json["residues"].as_array().unwrap();
    assert_eq!(atoms.len(), env.atoms.len());
    assert_eq!(residues.len(), env.residues.len());
    for (value, atom) in atoms.iter().zip(&env.atoms) {
        assert_eq!(value["atom_index"], atom.atom_index);
        assert_eq!(value["x"].as_f64().unwrap(), atom.coordinates[0]);
        let residue = &residues[value["residue"].as_u64().unwrap() as usize];
        assert_eq!(residue["instance"], atom.instance);
    }
    for (value, residue) in residues.iter().zip(&env.residues) {
        assert_eq!(value["kind"], residue.kind.as_str());
        match residue.nearest {
            Some((_, _, distance)) => {
                assert_eq!(
                    value["nearest"]["distance_angstrom"].as_f64().unwrap(),
                    distance
                )
            }
            None => assert!(value["nearest"].is_null()),
        }
    }
    let trp = residues
        .iter()
        .find(|r| r["label_comp_id"] == "TRP" && r["auth_seq_id"] == "120")
        .unwrap();
    assert_eq!(trp["polymer_type"], "protein");

    let selection: Value =
        serde_json::from_str(&structure.selection_json(&biotin).unwrap()).unwrap();
    assert_eq!(selection["atoms"].as_array().unwrap().len(), 16);
    let [residue] = selection["residues"].as_array().unwrap().as_slice() else {
        panic!("one biotin residue");
    };
    assert_eq!(residue["kind"], "ligand");
    assert_eq!(residue["in_query"], true);
    assert!(
        selection["atoms"]
            .as_array()
            .unwrap()
            .iter()
            .any(|atom| atom["element"] == Element::S.symbol())
    );

    let crambin = read(include_bytes!("fixtures/mmcif_macromolecule/1crn.cif.gz"));
    let cys = crambin
        .select(&MmcifSelectionQuery::new().residues(3..=4))
        .unwrap();
    let env = crambin.selection_environment(&cys).unwrap();
    assert!(env.connections.iter().any(|c| !c.is_complete()));
    let json: Value = serde_json::from_str(&crambin.selection_json(&cys).unwrap()).unwrap();
    assert!(
        json["residues"]
            .as_array()
            .unwrap()
            .iter()
            .any(|r| !r["secondary_structure"].as_array().unwrap().is_empty())
    );
    assert!(
        json["connections"]
            .as_array()
            .unwrap()
            .iter()
            .any(|c| c["kind"] == "disulf" && c["complete"] == false)
    );
    assert!(matches!(
        crambin.selection_json(&MmcifSelection::default()),
        Err(MmcifStructureError::EmptySelection)
    ));
    let mut broken = env.clone();
    broken.atoms[0].atom_index = usize::MAX;
    assert!(matches!(
        crambin.environment_json(&broken),
        Err(MmcifStructureError::AtomIndex(_))
    ));
    let mut broken = env;
    broken.residues[0].residue_index = usize::MAX;
    assert!(matches!(
        crambin.environment_json(&broken),
        Err(MmcifStructureError::ResidueIndex(_))
    ));
}

#[test]
fn non_organic_atoms_keep_dropped_hydrogens_as_explicit_counts() {
    let input = "data_x
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
HETATM 1 SI SI1 SIH A 1 0 0 0
";
    let ccd = "data_SIH
_chem_comp.id SIH
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
SIH SI1 SI 0
SIH H1 H 0
SIH H2 H 0
SIH H3 H 0
SIH H4 H 0
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
SIH SI1 H1 SING
SIH SI1 H2 SING
SIH SI1 H3 SING
SIH SI1 H4 SING
";
    let structure = parse_mmcif_structure(input).unwrap();
    let component = parse_ccd_component(ccd).unwrap();
    let output = structure.ligand_sdf(0, &component, None, false).unwrap();
    assert_eq!(output.omitted_hydrogen_ids, ["H1", "H2", "H3", "H4"]);
    let (_, silicon) = output.molecule.atoms().next().unwrap();
    assert_eq!(silicon.hydrogen_count, Some(4));
    assert_eq!(
        chematic_smiles::canonical_smiles(&output.molecule),
        "[SiH4]"
    );
}
