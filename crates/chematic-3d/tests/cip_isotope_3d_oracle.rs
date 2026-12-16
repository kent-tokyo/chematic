use chematic_3d::{Coords3D, Point3, assign_stereo_from_3d};
use chematic_core::{Atom, AtomIdx, BondOrder, CipCode, Element, MoleculeBuilder};

#[test]
fn isotopic_3d_cip_matches_rdkit_on_twenty_cases() {
    let fixture: serde_json::Value =
        serde_json::from_str(include_str!("fixtures/rdkit_cip_isotope_2025_09_3.json")).unwrap();
    assert_eq!(fixture["rdkit"], "2025.09.3");
    let cases = fixture["cases"].as_array().unwrap();
    assert_eq!(cases.len(), 20);
    for case in cases {
        let z = case["atomic_number"].as_u64().unwrap() as u8;
        let isotope = case["isotope"].as_u64().unwrap() as u16;
        let mut b = MoleculeBuilder::new();
        for (i, atomic_number) in [9, 6, 17, z, z].into_iter().enumerate() {
            let mut atom = Atom::new(Element::from_atomic_number(atomic_number).unwrap());
            if i == 3 {
                atom.isotope = Some(isotope);
            }
            b.add_atom(atom);
        }
        for other in [0, 2, 3, 4] {
            b.add_bond(AtomIdx(1), AtomIdx(other), BondOrder::Single)
                .unwrap();
        }
        let molecule = b.build();
        let mut coords = Coords3D::new_zeroed(5);
        for (i, point) in fixture["coords"].as_array().unwrap().iter().enumerate() {
            coords.set(
                AtomIdx(i as u32),
                Point3::new(
                    point[0].as_f64().unwrap(),
                    point[1].as_f64().unwrap(),
                    point[2].as_f64().unwrap(),
                ),
            );
        }
        let expected = match case["cip"].as_str().unwrap() {
            "R" => CipCode::R,
            "S" => CipCode::S,
            other => panic!("unexpected CIP: {other}"),
        };
        assert_eq!(
            assign_stereo_from_3d(&molecule, &coords).get(AtomIdx(1)),
            Some(expected),
            "Z={z}, isotope={isotope}"
        );
    }
}
