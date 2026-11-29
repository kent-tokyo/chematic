//! MCS with a source molecule above 64 atoms uses the multi-word reach
//! bound; the answer must match the single-word case scaled up.

use chematic_smarts::find_mcs;

#[test]
fn chain_mcs_above_sixty_four_atoms_is_the_shorter_chain() {
    let long = chematic_smiles::parse(&"C".repeat(70)).unwrap();
    let short = chematic_smiles::parse(&"C".repeat(66)).unwrap();
    let mcs = find_mcs(&[&long, &short]);
    assert_eq!(mcs.atom_count(), 66);
}

#[test]
fn branched_mcs_above_sixty_four_atoms_keeps_the_common_core() {
    let a = chematic_smiles::parse(&format!("{}(O)N", "C".repeat(68))).unwrap();
    let b = chematic_smiles::parse(&format!("{}(O)S", "C".repeat(68))).unwrap();
    let mcs = find_mcs(&[&a, &b]);
    assert_eq!(mcs.atom_count(), 69);
}
