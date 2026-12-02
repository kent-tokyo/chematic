use chematic_3d::etkdg_knowledge::get_torsion_preference;
use chematic_core::AtomIdx;

#[test]
fn legacy_torsion_preferences_preserve_nitrile_and_phosphate_rules() {
    // These are compatibility checks for the legacy heuristic, not measured energies.
    let cases = [
        ("CC[N+]#[C-]", [0, 1, 2, 3], 180., 0.15),
        ("c1ccccc1[N+]#[C-]", [4, 5, 6, 7], 0., 0.10),
        ("CC(=O)[N+]#[C-]", [0, 1, 3, 4], 180., 0.18),
        ("CP(=O)(O)OC", [0, 1, 4, 5], 180., 0.06),
        ("CP(=O)(O)OC", [5, 4, 1, 0], 180., 0.06),
        ("CC(=O)C(C)=O", [0, 1, 3, 4], 0., 0.10),
    ];
    for (smiles, indices, angle, penalty) in cases {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let [a, b, c, d] = indices.map(AtomIdx);
        let preference = get_torsion_preference(&mol, a, b, c, d).unwrap();
        assert_eq!(preference.angle_deg, angle, "{smiles}");
        assert_eq!(preference.penalty_per_degree, penalty, "{smiles}");
    }
}

/// Every 4-atom path through functional groups the heuristic table names
/// must yield either no preference or a finite one, in both directions.
#[test]
fn torsion_preference_table_covers_functional_group_paths() {
    use chematic_3d::etkdg_knowledge::get_torsion_preference;
    use chematic_core::AtomIdx;
    let smiles = [
        "CC(=O)N(C)C(=O)C", // imide
        "CC(=O)NC",         // amide
        "CN=C=O",           // isocyanate
        "c1ccccc1N=C=O",    // aryl isocyanate
        "CNC(=S)C",         // thioamide
        "CNC(C)=S",
        "CC=C(N(C)C)C=S",
        "Clc1ccc(Cl)cc1CCl",    // aryl / alkyl halide
        "COP(=O)(OC)OC",        // phosphate
        "CCP(=O)(O)OCC",        // phosphonate
        "c1ccccc1[N+](=O)[O-]", // nitro
        "CC=NO",                // oxime
        "CC(C)=NN",             // hydrazone
        "CC#N",
        "CSC(=O)C",
        "[H]C([H])([H])C([H])([H])F",
        "CC(F)(F)C(F)(F)F",
        "c1ccc(cc1)Oc1ccccc1",
        "c1ccc(cc1)C(=O)c1ccccc1",
        "CS(=O)(=O)NC",
        "CB(O)O",
        "C[Si](C)(C)OC",
    ];
    let mut seen = 0usize;
    for s in smiles {
        let mol = chematic_smiles::parse(s).unwrap();
        for (_, bond) in mol.bonds() {
            for (b, c) in [(bond.atom1, bond.atom2), (bond.atom2, bond.atom1)] {
                for (a, _) in mol.neighbors(b).filter(|(a, _)| *a != c) {
                    for (d, _) in mol.neighbors(c).filter(|(d, _)| *d != b && *d != a) {
                        let p = get_torsion_preference(
                            &mol,
                            AtomIdx(a.0),
                            AtomIdx(b.0),
                            AtomIdx(c.0),
                            AtomIdx(d.0),
                        );
                        if let Some(p) = p {
                            assert!(p.angle_deg.is_finite() && p.penalty_per_degree >= 0.0);
                            seen += 1;
                        }
                    }
                }
            }
        }
    }
    assert!(seen > 0);
}
