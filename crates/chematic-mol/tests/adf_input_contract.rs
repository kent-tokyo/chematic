use chematic_mol::{parse_adf_input, write_adf_input};

#[test]
fn reads_open_babel_adf_template_and_preserves_title_charge_and_geometry() {
    let text = "TITLE water\n\nCHARGE 0  0\n\nNumber of atoms\n 3\n\nATOMS Cartesian\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\nEnd\n\nBasis\nEnd\n\nGeometry\nEnd\n";
    let record = parse_adf_input(text).unwrap();
    assert_eq!(record.title, "water");
    assert_eq!(record.charge, 0);
    assert_eq!(record.multiplicity, 1);
    assert_eq!(record.atoms.len(), 3);
    assert_eq!(record.atoms[1].position, [0.96, 0., 0.]);
    assert_eq!(
        parse_adf_input(&write_adf_input(&record).unwrap()).unwrap(),
        record
    );
    assert!(parse_adf_input(&text.replace("Basis\nEnd", "Basis\nNested\nEnd\nEnd")).is_err());
    assert!(parse_adf_input(&text.replace("CHARGE 0  0", "CHARGE 0 -1")).is_err());
    assert!(parse_adf_input(&text.replace(" 3\n", " 4\n")).is_err());
    assert!(parse_adf_input(&text.replace("H 0.96", "H NaN")).is_err());
    assert!(parse_adf_input(&format!("{text}UNITS BOHR\n")).is_err());
}

#[test]
fn adf_input_retains_charge_spin_and_rejects_injected_titles() {
    let text = "TITLE radical\nCHARGE -1 1\nNumber of atoms\n1\nATOMS Cartesian\nC 1D0 -2d0 3.5\nEnd\nBasis\nEnd\nGeometry\nEnd\n";
    let mut input = parse_adf_input(text).unwrap();
    assert_eq!((input.charge, input.multiplicity), (-1, 2));
    assert_eq!(input.atoms[0].position, [1.0, -2.0, 3.5]);
    assert_eq!(
        parse_adf_input(&write_adf_input(&input).unwrap()).unwrap(),
        input
    );
    input.title = "title\nUNITS BOHR".into();
    assert!(write_adf_input(&input).is_err());
    assert!(parse_adf_input(&text.replace("1D0", "1D999")).is_err());
}

#[test]
fn adf_input_preserves_flat_basis_and_geometry_blocks() {
    let text = "TITLE water\nCHARGE 0 0\nNumber of atoms\n1\nATOMS Cartesian\nO 0 0 0\nEnd\nBasis\n Type TZP\n Core Small\nEnd\nGeometry\n Optim Deloc\nEnd\n";
    let mut record = parse_adf_input(text).unwrap();
    assert_eq!(record.basis_lines, ["Type TZP", "Core Small"]);
    assert_eq!(record.geometry_lines, ["Optim Deloc"]);
    assert_eq!(
        parse_adf_input(&write_adf_input(&record).unwrap()).unwrap(),
        record
    );
    record.basis_lines.push("End # break out".into());
    assert!(write_adf_input(&record).is_err());
    record.basis_lines.pop();
    record.geometry_lines.push("Optim\nEnd".into());
    assert!(write_adf_input(&record).is_err());
}
