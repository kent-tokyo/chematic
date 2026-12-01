use chematic_mol::parse_pos;

const SAMPLE: &str = include_str!("data/pos-synthetic-crystal.pos");

#[test]
fn reads_basis_vectors_and_keeps_original_sections() {
    let record = parse_pos(SAMPLE).unwrap();
    assert_eq!(record.title, "Synthetic example #221");
    assert_eq!(
        record.primitive_vectors.unwrap(),
        [[4., 0., 0.], [0., 4., 0.], [0., 0., 4.]]
    );
    assert_eq!(
        record
            .atoms
            .iter()
            .map(|a| a.atomic_number)
            .collect::<Vec<_>>(),
        [14, 8, 8]
    );
    assert_eq!(record.atoms[1].fractional, [0.25, 0.25, 0.25]);
    assert_eq!(record.atoms[1].cartesian, [1., 1., 1.]);
    assert_eq!(record.source_text, SAMPLE);
    let without_cell = SAMPLE.replace(
        "Primitive vectors\na(1) = 4.0 0.0 0.0\na(2) = 0.0 4.0 0.0\na(3) = 0.0 0.0 4.0\n",
        "",
    );
    assert!(
        parse_pos(&without_cell)
            .unwrap()
            .primitive_vectors
            .is_none()
    );
}

#[test]
fn rejects_ambiguous_or_invalid_basis_tables() {
    for input in [
        SAMPLE.replacen("3\n", "2\n", 1),
        SAMPLE.replacen("3\n", "4\n", 1),
        SAMPLE.replacen("3\n", "100001\n", 1),
        SAMPLE.replace("Si 0.0 0.0", "Xx 0.0 0.0"),
        SAMPLE.replace("1.0 1.0 1.0", "NaN 1.0 1.0"),
        SAMPLE.replace("a(2) =", "a(3) ="),
        SAMPLE.replace("Basis Vectors:", "Basis Vectors:\nBasis Vectors:"),
        SAMPLE.replace(
            "Atom Lattice Coordinates Cartesian Coordinates",
            "Atom Coordinates",
        ),
        SAMPLE.replace("Volume =", "\u{1}Volume ="),
    ] {
        assert!(parse_pos(&input).is_err(), "accepted {input}");
    }
    assert!(parse_pos("3\nnot a POS\nC 0 0 0\n").is_err());
}

#[test]
fn agrees_with_open_babel_xyz_and_cif_for_synthetic_record() {
    let pos = parse_pos(SAMPLE).unwrap();
    let xyz = chematic_mol::parse_xyz(include_str!("data/pos-synthetic-openbabel.xyz")).unwrap();
    assert_eq!(xyz.comment, pos.title);
    assert_eq!(xyz.atoms.len(), pos.atoms.len());
    for (external, atom) in xyz.atoms.iter().zip(&pos.atoms) {
        assert_eq!(external.element.atomic_number(), atom.atomic_number);
        assert_eq!([external.x, external.y, external.z], atom.cartesian);
    }
    let cif = chematic_mol::parse_cif(include_str!("data/pos-synthetic-openbabel.cif")).unwrap();
    let cell = cif.cell.unwrap();
    assert_eq!([cell.a, cell.b, cell.c], [4.0, 4.0, 4.0]);
    assert_eq!([cell.alpha, cell.beta, cell.gamma], [90.0, 90.0, 90.0]);
    assert_eq!(cif.coords.len(), pos.atoms.len());
    for (actual, atom) in cif.coords.iter().zip(&pos.atoms) {
        for (a, b) in [actual.0, actual.1, actual.2].iter().zip(atom.cartesian) {
            assert!((a - b).abs() < 1e-9);
        }
    }
}
