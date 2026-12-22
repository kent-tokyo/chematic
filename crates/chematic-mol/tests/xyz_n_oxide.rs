//! Perception of aromatic N-oxides from XYZ coordinates.

use chematic_mol::{HubOptions, hub_convert};

/// Pyridine N-oxide with the short (1.27 Å) N-O of an MMFF94 structure.
const PYRIDINE_N_OXIDE: &str = "12\n\nO      2.631457    0.191946    0.111798\nN      1.367689    0.099764    0.058100\nC      0.749845   -1.136438   -0.020456\nC     -0.638261   -1.253404   -0.080104\nC     -1.421758   -0.103708   -0.060386\nC     -0.817548    1.147213    0.018259\nC      0.572892    1.232923    0.076633\nH      1.443948   -1.962512   -0.029477\nH     -1.099376   -2.235315   -0.141329\nH     -2.506104   -0.182804   -0.106432\nH     -1.419537    2.051578    0.034317\nH      1.136753    2.150757    0.139078\n";

#[test]
fn short_n_o_bond_of_an_aromatic_n_oxide_is_an_oxide_anion() {
    let smiles = hub_convert(PYRIDINE_N_OXIDE, "xyz", "smi", &HubOptions::default()).unwrap();
    assert_eq!(smiles.split_whitespace().next(), Some("[O-][n+]1ccccc1"));
}

#[test]
fn formula_of_nitrous_oxide_drawn_with_a_pentavalent_nitrogen() {
    let molecule = chematic_smiles::parse("N#N=O").unwrap();
    assert_eq!(chematic_chem::calc_mol_formula(&molecule), "N2O");
    assert_eq!(
        chematic_chem::calc_mol_formula_with_isotopes(&molecule),
        "N2O"
    );
}
