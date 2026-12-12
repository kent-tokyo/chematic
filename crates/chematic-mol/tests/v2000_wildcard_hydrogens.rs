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
