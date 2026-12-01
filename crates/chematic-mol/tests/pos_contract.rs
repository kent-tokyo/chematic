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
