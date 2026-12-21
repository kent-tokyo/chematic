//! CXSMILES `^n:`, `c:`, `t:` and `ctu:` change the molecule, as in RDKit
//! 2026.09, whose reading each expected SMILES states.

use chematic_smiles::{canonical_smiles, parse, parse_cxsmiles};

#[track_caller]
fn reads(cxsmiles: &str, expected: &str) {
    let got = canonical_smiles(&parse_cxsmiles(cxsmiles).unwrap().mol);
    assert_eq!(
        got,
        canonical_smiles(&parse(expected).unwrap()),
        "{cxsmiles}"
    );
}

#[test]
fn radicals_take_hydrogens() {
    reads("CC |^1:0|", "[CH2]C");
    reads("C |^2:0|", "[CH2]");
    reads("C |^5:0|", "[CH]");
    reads("c1ccccc1 |^1:0|", "[c]1ccccc1");
    reads("CS |^1:1|", "C[S]");
    reads("CCO |^1:0,2|", "[CH2]C[O]");
    // A bracket atom states its own count.
    reads("[CH3]C |^1:0|", "CC");
    reads("[NH4+] |^1:0|", "[NH4+]");
}

#[test]
fn cis_and_trans_use_the_lowest_numbered_neighbors() {
    reads("CC=CC |c:1|", "C/C=C\\C");
    reads("CC=CC |t:1|", "C/C=C/C");
    reads("CC=CC |ctu:1|", "CC=CC");
    reads("FC(Cl)=C(Br)I |c:2|", "F/C(Cl)=C(\\Br)I");
    reads("FC(Cl)=C(Br)I |t:2|", "F/C(Cl)=C(/Br)I");
    reads("C(F)(Cl)=CC |c:2|", "C/C=C(\\F)Cl");
    reads("CC(F)=C(Cl)C |c:2|", "C/C(F)=C(/C)Cl");
    reads("CC=CC=CC |c:1,3|", "C/C=C\\C=C/C");
    reads("CC=CC=CC |c:1,t:3|", "C/C=C\\C=C\\C");
    reads("CC=NO |c:1|", "C/C=N\\O");
    reads("C(C)=CC |c:1|", "C/C=C\\C");
    reads("C1CCCC=CCCC1 |t:4|", "C1=C/CCCCCCC/1");
}

#[test]
fn the_block_overrides_slashes_and_wavy_bonds_override_the_block() {
    reads("C\\C=C\\C |c:1|", "C/C=C\\C");
    reads("F/C=C/C |c:1|", "C/C=C\\F");
    reads("CC=CC |w:1.0,c:1|", "CC=CC");
}

#[test]
fn configurations_without_meaning_are_ignored() {
    reads("C=CC |c:0|", "C=CC");
    reads("CC=CC |c:0|", "CC=CC");
    reads("C1CC=CCC1 |c:2|", "C1CC=CCC1");
    reads("c1ccccc1 |c:0|", "c1ccccc1");
    reads("CC=C(C)C |c:1|", "CC=C(C)C");
    reads("CC=CC |c:99|", "CC=CC");
}
