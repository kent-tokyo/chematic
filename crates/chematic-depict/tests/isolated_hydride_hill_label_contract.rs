use chematic_core::AtomIdx;
use chematic_depict::svg::atom_display_label;

#[test]
fn isolated_heteroatoms_with_many_hydrogens_use_hill_labels() {
    for (smiles, label) in [("[SiH4]", "H₄Si"), ("[PH5]", "H₅P"), ("[SH6]", "H6S")] {
        let mol = chematic_smiles::parse(smiles).unwrap();
        assert_eq!(atom_display_label(&mol, AtomIdx(0)), label, "{smiles}");
    }
}
