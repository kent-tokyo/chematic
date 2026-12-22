//! A macrocyclic quinoid ring with two specified C=N and two unspecified C=C
//! double bonds. The canonical writer used to put a marker where it also
//! specified one of the C=C bonds, so the output changed on every rewrite.

use chematic_smiles::{canonical_smiles, parse};

fn canon(smiles: &str) -> String {
    canonical_smiles(&parse(smiles).unwrap())
}

#[test]
fn unspecified_exocyclic_double_bonds_stay_unspecified() {
    let expected = r"CC=2/N=c3\ccccc3=C(/N=c1c=2cccc/1)C";
    for input in [
        r"c1cc/c2c(c1)=C(C)/N=c1\ccccc1=C(C)/N=2",
        r"CC=2/N=c3\ccccc3=C(/N=c1c=2cccc/1)C",
    ] {
        assert_eq!(canon(input), expected, "{input}");
    }
}

#[test]
fn substituted_macrocycle_is_stable() {
    let input = r"O=[N+]([O-])c1cc/c2c(c1)=C(c1ccccc1)/N=c1\ccc([N+](=O)[O-])cc1=C(c1ccccc1)/N=2";
    let once = canon(input);
    assert_eq!(canon(&once), once);
}
