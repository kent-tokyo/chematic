use super::*;
use chematic_core::{Atom, MoleculeBuilder};

fn carbon(position: [f64; 3]) -> HubStructure {
    HubStructure::from_atoms(&[Element::C], vec![position], "")
}

fn write_pdb(s: HubStructure) -> Result<String, HubError> {
    hub_write(
        "pdb",
        &[s],
        &HubOptions {
            perceive_bonds: false,
            ..HubOptions::default()
        },
    )
}

#[test]
fn pdb_coordinates_fit_after_rounding_and_must_be_finite() {
    let text = write_pdb(carbon([9999.999, -999.999, 0.0])).unwrap();
    let line = text
        .lines()
        .find(|line| line.starts_with("HETATM"))
        .unwrap();
    assert_eq!(&line[30..38], "9999.999");
    assert_eq!(&line[38..46], "-999.999");
    for coordinate in [10_000.0, -1000.0, 9999.9999, f64::NAN, f64::INFINITY] {
        let err = write_pdb(carbon([coordinate, 0.0, 0.0])).unwrap_err();
        assert!(err.to_string().contains("coordinate"), "{err}");
    }
}

#[test]
fn pdb_refuses_unrepresentable_atom_and_model_serials() {
    let s = HubStructure::from_atoms(&vec![Element::C; 99_999], vec![[0.0; 3]; 99_999], "");
    let output = write_pdb(s).unwrap();
    let last_atom = output
        .lines()
        .filter(|line| line.starts_with("HETATM"))
        .last()
        .unwrap();
    assert_eq!(&last_atom[6..11], "99999");
    let s = HubStructure::from_atoms(&vec![Element::C; 100_000], vec![[0.0; 3]; 100_000], "");
    assert!(write_pdb(s).unwrap_err().to_string().contains("serial"));
    let models = vec![carbon([0.0; 3]); 10_000];
    assert!(
        hub_write("pdb", &models, &HubOptions::default())
            .unwrap_err()
            .to_string()
            .contains("MODEL")
    );
}

#[test]
fn pdb_rejects_graph_disagreement_and_unrepresentable_charge() {
    let mut builder = MoleculeBuilder::new();
    let mut atom = Atom::new(Element::C);
    atom.charge = -10;
    builder.add_atom(atom);
    let mut s = HubStructure::from_molecule(builder.build(), Some(vec![[0.0; 3]]), "");
    assert!(
        write_pdb(s.clone())
            .unwrap_err()
            .to_string()
            .contains("charge")
    );
    s.atomic_numbers[0] = 8;
    assert!(
        write_pdb(s.clone())
            .unwrap_err()
            .to_string()
            .contains("element")
    );
    s.atomic_numbers.push(6);
    s.positions.as_mut().unwrap().push([0.0; 3]);
    assert!(
        write_pdb(s)
            .unwrap_err()
            .to_string()
            .contains("graph atoms")
    );
}

#[test]
fn pdb_validates_residue_fields_before_writing() {
    let mut s = carbon([0.0; 3]);
    s.residues = Some(vec![HubResidueAtom {
        atom_name: " CA ".into(),
        residue_name: "ALA".into(),
        residue_number: 9999,
        chain: "A".into(),
        hetero: false,
    }]);
    let text = write_pdb(s.clone()).unwrap();
    let line = text
        .lines()
        .find(|line| line.starts_with("ATOM  "))
        .unwrap();
    assert_eq!(&line[12..16], " CA ");
    assert_eq!(&line[17..27], "ALA A9999 ");
    for update in 0..6 {
        let mut bad = s.clone();
        let residue = &mut bad.residues.as_mut().unwrap()[0];
        match update {
            0 => residue.atom_name = "ABCDE".into(),
            1 => residue.residue_name = "ABCD".into(),
            2 => residue.chain = "AB".into(),
            3 => residue.residue_number = -1000,
            4 => residue.chain = "é".into(),
            _ => residue.atom_name = "C\n".into(),
        }
        assert!(write_pdb(bad).is_err(), "invalid residue case {update}");
    }
    s.residues = Some(vec![]);
    assert!(
        write_pdb(s)
            .unwrap_err()
            .to_string()
            .contains("residue entries")
    );
}

#[test]
fn pdb_charge_boundaries_and_later_structure_errors() {
    for charge in [-9_i8, 9] {
        let mut builder = MoleculeBuilder::new();
        let mut atom = Atom::new(Element::C);
        atom.charge = charge;
        builder.add_atom(atom);
        let s = HubStructure::from_molecule(builder.build(), Some(vec![[0.0; 3]]), "");
        let text = write_pdb(s).unwrap();
        let line = text
            .lines()
            .find(|line| line.starts_with("HETATM"))
            .unwrap();
        assert_eq!(&line[78..80], if charge < 0 { "9-" } else { "9+" });
    }
    let structures = [carbon([0.0; 3]), carbon([10_000.0, 0.0, 0.0])];
    let err = hub_write("pdb", &structures, &HubOptions::default()).unwrap_err();
    assert!(err.to_string().contains("structure 2"), "{err}");
}
