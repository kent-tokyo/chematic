use chematic_core::AtomIdx;
use chematic_mol::{MolMetadata, parse_mol, write_mol};

#[test]
fn wildcard_hydrogens_survive_representable_v2000_valences() {
    for input in ["[*H]C", "[13*H-]C", "C[*H2]", "[*H]=O", "[*H]#N", "[*H13]C"] {
        let before = chematic_smiles::parse(input).unwrap();
        let output = write_mol(&before, &MolMetadata::default());
        let (after, _) = parse_mol(&output).unwrap();
        for i in 0..before.atom_count() {
            let a = before.atom(AtomIdx(i as u32));
            let b = after.atom(AtomIdx(i as u32));
            if a.wildcard {
                assert!(b.wildcard, "{input}\n{output}");
                assert_eq!(a.hydrogen_count, b.hydrogen_count, "{input}\n{output}");
                assert_eq!((a.charge, a.isotope), (b.charge, b.isotope));
            }
        }
    }
}

#[test]
fn unrepresentable_wildcard_valences_are_not_wrapped() {
    for input in ["[*H14]C", "[*H]1:c:c:c:c:c1"] {
        let mol = chematic_smiles::parse(input).unwrap();
        let output = write_mol(&mol, &MolMetadata::default());
        let line = output.lines().nth(4).unwrap();
        assert_eq!(line[48..51].trim(), "0", "{input}\n{output}");
    }
}

#[test]
fn wildcard_hydrogens_survive_coordinate_and_sdf_writers() {
    use chematic_core::{Coords3D, Point3};
    use chematic_mol::{
        parse_sdf_with_coords, write_mol_with_conformer, write_mol_with_conformer_checked,
        write_mol_with_coords, write_sdf_record_with_conformer,
    };
    use std::collections::HashMap;

    for input in ["[*H]C", "[13*H-]C", "[*H]=O"] {
        let mol = chematic_smiles::parse(input).unwrap();
        let meta = MolMetadata::default();
        let points: Vec<_> = (0..mol.atom_count())
            .map(|i| Point3::new(i as f64, 0.0, 0.5))
            .collect();
        let coords = Coords3D { points };
        let positions: Vec<_> = (0..mol.atom_count()).map(|i| (i as f64, 0.0)).collect();
        for block in [
            write_mol_with_coords(&mol, &meta, &positions),
            write_mol_with_conformer(&mol, &meta, &coords),
            write_mol_with_conformer_checked(&mol, &meta, &coords).unwrap(),
        ] {
            let (read, _) = parse_mol(&block).unwrap();
            assert_eq!(
                read.atom(AtomIdx(0)).hydrogen_count,
                mol.atom(AtomIdx(0)).hydrogen_count,
                "{input}"
            );
            assert!(read.atom(AtomIdx(0)).wildcard, "{input}");
        }
        let block = write_sdf_record_with_conformer(&mol, &meta, &coords, &HashMap::new());
        let parsed = parse_sdf_with_coords(&block).unwrap();
        assert_eq!(parsed.len(), 1);
        assert_eq!(
            parsed[0].0.atom(AtomIdx(0)).hydrogen_count,
            mol.atom(AtomIdx(0)).hydrogen_count,
            "{input}"
        );
        assert!(parsed[0].0.atom(AtomIdx(0)).wildcard, "{input}");
    }
}
