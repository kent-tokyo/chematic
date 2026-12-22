//! Parse and draw with only `chematic-smiles` and `chematic-depict`.

#[test]
fn parse_and_draw() {
    let mol = chematic_smiles::parse("CC(=O)Nc1ccccc1").unwrap();
    let layout = chematic_depict::compute_layout(&mol);
    let svg = chematic_depict::render_svg(&mol, &layout);
    assert!(svg.starts_with("<svg") && !svg.contains("NaN"));
}
