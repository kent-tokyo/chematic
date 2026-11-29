use chematic_chem::bond_fragment::fragment_single_bonds_checked;
use chematic_core::BondIdx;

#[test]
fn oversized_cut_lists_are_refused() {
    let mol = chematic_smiles::parse("C").unwrap();
    let cuts: Vec<BondIdx> = (0..1025).map(BondIdx).collect();
    let Err(error) = fragment_single_bonds_checked(&mol, &cuts, None) else {
        panic!("oversized cut list must be refused");
    };
    assert!(error.to_string().contains("1024 cuts"), "{error}");
}
