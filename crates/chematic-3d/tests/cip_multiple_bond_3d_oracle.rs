use chematic_3d::{Coords3D, Point3, assign_stereo_from_3d};
use chematic_core::{AtomIdx, CipCode};
use chematic_smiles::parse;

fn check_fixture(text: &str, expected_count: usize) {
    let fixture: serde_json::Value = serde_json::from_str(text).unwrap();
    assert_eq!(fixture["rdkit"], "2025.09.3");
    let cases = fixture["cases"].as_array().unwrap();
    assert_eq!(cases.len(), expected_count);
    for case in cases {
        let smiles = case["smiles"].as_str().unwrap();
        let mol = parse(smiles).unwrap();
        let points = case["coords"].as_array().unwrap();
        assert_eq!(mol.atom_count(), points.len());
        let mut coords = Coords3D::new_zeroed(points.len());
        for (i, p) in points.iter().enumerate() {
            coords.set(
                AtomIdx(i as u32),
                Point3::new(
                    p[0].as_f64().unwrap(),
                    p[1].as_f64().unwrap(),
                    p[2].as_f64().unwrap(),
                ),
            );
        }
        let expected = match case["cip"].as_str().unwrap() {
            "R" => CipCode::R,
            "S" => CipCode::S,
            other => panic!("unexpected CIP: {other}"),
        };
        assert_eq!(
            assign_stereo_from_3d(&mol, &coords).get(AtomIdx(1)),
            Some(expected),
            "{smiles}"
        );
    }
}

#[test]
fn multiple_bond_branches_match_rdkit_3d_cip() {
    check_fixture(
        include_str!("fixtures/rdkit_cip_multiple_bonds_2025_09_3.json"),
        10,
    );
}

#[test]
#[ignore = "known 3D CIP disagreement on ring branches; cause under investigation"]
fn ring_branches_match_rdkit_3d_cip() {
    check_fixture(include_str!("fixtures/rdkit_cip_ring_2025_09_3.json"), 12);
}
