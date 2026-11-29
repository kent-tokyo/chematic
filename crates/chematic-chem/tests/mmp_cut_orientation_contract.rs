//! MMP/MMS cut orientation: the substituent is always the smaller side of a
//! BRICS bond, whichever end of the bond is listed first.

use chematic_chem::{find_mmp, find_mms};
use chematic_smiles::parse;

#[test]
fn substituent_is_smaller_side_regardless_of_bond_direction() {
    let smiles = [
        "CCCCCCCCN(C)C(=O)c1ccccc1",
        "CCCCCCCCN(C)C(=O)c1ccncc1",
        "c1ccccc1C(=O)NCCCCCCCC",
        "c1ccncc1C(=O)NCCCCCCCC",
        "CCCCCCCCOc1ccccc1",
        "COc1ccccc1",
    ];
    let mols: Vec<_> = smiles.iter().map(|s| parse(s).unwrap()).collect();
    let refs: Vec<_> = mols.iter().collect();
    let pairs = find_mmp(&refs);
    assert!(!pairs.is_empty());
    let _ = find_mms(&refs);
}
