//! Refusals of the CDJSON writer, DelPhi reader and checked conversions.

use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};
use chematic_mol::delphi_phi::parse_delphi_phi;
use chematic_mol::hub::{HubCheckSpec, HubOptions, hub_convert_checked_with_input_stereo};
use chematic_mol::{kekulize_mol2_record, write_cdjson_graph};

#[test]
fn cdjson_refuses_what_it_cannot_say() {
    let mol = chematic_smiles::parse("F/C=C/F").unwrap();
    let points = vec![[0.0; 3]; mol.atom_count()];
    assert!(write_cdjson_graph(&mol, &points).is_err());
    assert!(write_cdjson_graph(&mol, &points[1..]).is_err());

    let mut builder = MoleculeBuilder::new();
    let a = builder.add_atom(Atom::new(Element::C));
    let b = builder.add_atom(Atom::new(Element::C));
    builder.add_bond(a, b, BondOrder::Quadruple).unwrap();
    assert!(write_cdjson_graph(&builder.build(), &[[0.0; 3]; 2]).is_err());

    let grouped = chematic_smiles::parse_cxsmiles("C[C@H](O)F |&1:1|")
        .unwrap()
        .mol;
    assert!(write_cdjson_graph(&grouped, &[[0.0; 3]; 4]).is_err());
}

fn fortran(records: &[&[u8]]) -> Vec<u8> {
    let mut bytes = Vec::new();
    for record in records {
        let n = (record.len() as i32).to_le_bytes();
        bytes.extend_from_slice(&n);
        bytes.extend_from_slice(record);
        bytes.extend_from_slice(&n);
    }
    bytes
}

#[test]
fn delphi_maps_with_bad_records_are_refused() {
    let upper = [b' '; 20];
    let label = [b' '; 70];
    let data = [0u8; 32];
    let bottom = [b' '; 16];
    let mut meta = Vec::new();
    for value in [1.0f32, 0.0, 0.0, 0.0] {
        meta.extend_from_slice(&value.to_le_bytes());
    }
    let mut zero_scale = meta.clone();
    zero_scale[..4].fill(0);
    for records in [
        vec![&upper[..19], &label, &data, &bottom, &meta],
        vec![&upper[..], &label[..69], &data, &bottom, &meta],
        vec![&upper[..], &label, &data[..30], &bottom, &meta],
        vec![&upper[..], &label, &data, &bottom[..15], &meta],
        vec![&upper[..], &label, &data, &bottom, &meta[..12]],
        vec![&upper[..], &label, &data, &bottom, &zero_scale],
    ] {
        // The first record marker of a DelPhi map is 20 bytes.
        let bytes = fortran(&records);
        assert!(parse_delphi_phi(&bytes, 1 << 20, 1 << 20).is_err());
    }
}

#[test]
fn input_stereo_check_needs_a_2d_molfile() {
    let options = HubOptions::default();
    let run = |input: &[u8], format: &str| {
        hub_convert_checked_with_input_stereo(
            input,
            format,
            "smi",
            &options,
            HubCheckSpec::default(),
        )
    };
    assert!(run(b"CCO", "nothing").is_err());
    assert!(run(b"CCO", "smi").is_err());
    let flat = "\n\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0\n    1.5000    0.0000    1.2000 O   0  0\n  1  2  1  0\nM  END\n$$$$\n";
    assert!(run(flat.as_bytes(), "sdf").is_err());
}

#[test]
fn input_stereo_check_reports_wedges_it_cannot_use() {
    // A wedge on a centre with two explicit neighbours names no configuration.
    let wedge = "\n\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0\n    1.5000    0.0000    0.0000 O   0  0\n   -0.7500    1.2990    0.0000 N   0  0\n  1  2  1  1\n  1  3  1  0\nM  END\n$$$$\n";
    let options = HubOptions::default();
    let result = hub_convert_checked_with_input_stereo(
        wedge.as_bytes(),
        "sdf",
        "smi",
        &options,
        HubCheckSpec::default(),
    )
    .unwrap();
    assert_eq!(result.records.len(), 1);
}

#[test]
fn mol2_records_outside_the_neutral_profile_are_not_kekulized() {
    let ring = |atoms: &[&str]| {
        let n = atoms.len();
        let mut text =
            format!("@<TRIPOS>MOLECULE\nr\n {n} {n}\nSMALL\nNO_CHARGES\n@<TRIPOS>ATOM\n");
        for (i, a) in atoms.iter().enumerate() {
            text += &format!("{} A{} {}.0 0.0 0.0 {a}\n", i + 1, i + 1, i);
        }
        text += "@<TRIPOS>BOND\n";
        for i in 0..n {
            text += &format!("{} {} {} ar\n", i + 1, i + 1, (i + 1) % n + 1);
        }
        text
    };
    assert!(kekulize_mol2_record(&ring(&["C.ar"; 6])).is_ok());
    for atoms in [
        &["C.ar"; 5][..],
        &["N.ar", "C.ar", "C.ar", "C.ar", "C.ar"],
        &["P.3", "C.ar", "C.ar", "C.ar", "C.ar", "C.ar"],
    ] {
        assert!(kekulize_mol2_record(&ring(atoms)).is_err(), "{atoms:?}");
    }
}
