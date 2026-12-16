//! Run the RDKit-compatible SMILES entry points over a generated library of
//! small substituted scaffolds (charged groups, salts, stereo centres,
//! metals and heteroaromatics). Every call must return without panicking.

use chematic_smiles::*;

#[test]
fn generated_substituted_scaffolds_run_through_rdkit_entry_points() {
    let subs = [
        "C",
        "O",
        "N",
        "Cl",
        "C(=O)O",
        "C(=O)[O-]",
        "[NH3+]",
        "[N+](=O)[O-]",
        "C#N",
        "OC",
        "[O-]",
        "S(=O)(=O)O",
        "P(=O)(O)O",
        "[Si](C)(C)C",
        "B(O)O",
        "[Se]",
        "c1ccncc1",
        "N=[N+]=[N-]",
        "[C@H](F)Cl",
        "[C@@H](O)C",
        "/C=C/C",
        "C(=O)N",
        "[Na]",
        "[Fe]",
        "[nH]1cccc1",
    ];
    let mut n = 0;
    for a in subs {
        for b in subs {
            for parent in [
                "c1ccc({a})cc1{b}",
                "{a}CC({b})CC",
                "{a}C{b}",
                "C1CC({a})CC1{b}",
                "c1cc({a})[nH]c1{b}",
                "{a}.{b}",
            ] {
                let s = parent.replace("{a}", a).replace("{b}", b);
                let Ok(m) = parse(&s) else { continue };
                n += 1;
                let params = RdkitSmilesParams::default();
                let _ = rdkit_canonical_smiles(&m);
                let _ = rdkit_smiles(&m, &params);
                let _ = rdkit_cx_smiles(&m, &params);
                let _ = rdkit_stereoisomer_smiles(&m, 4);
                let _ = rdkit_pdb_block(&m, None);
                let _ = rdkit_smarts(&m, true, None);
                let _ = rdkit_mol_block(&m);
                let _ = rdkit_mol_block_2d(&m);
                let _ = rdkit_murcko_scaffold(&m);
                let _ = rdkit_chiral_centers(&m, true);
                let _ = rdkit_canonical_tautomer(&m);
                let _ = rdkit_detect_chemistry_problems(&m);
                let _ = rdkit_hybridizations(&m);
                let _ = random_smiles(&m, 7);
                let _ = rdkit_random_smiles(&m, 2, 7, &params);
                for f in [
                    RdkitHashFunction::AnonymousGraph,
                    RdkitHashFunction::ElementGraph,
                    RdkitHashFunction::MurckoScaffold,
                    RdkitHashFunction::ExtendedMurcko,
                ] {
                    let _ = rdkit_mol_hash(&m, f, false);
                }
                assert!(!canonical_smiles(&m).is_empty(), "{s}");
            }
        }
    }
    assert!(n > 3000, "{n}");
}
