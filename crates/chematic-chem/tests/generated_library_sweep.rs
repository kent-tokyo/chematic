//! Run the main chemistry entry points over a generated library of small
//! substituted scaffolds (charged groups, salts, stereo centres, metals and
//! heteroaromatics). Every call must return without panicking; the formula
//! must always be available.

use chematic_chem::*;

#[test]
fn generated_substituted_scaffolds_run_through_every_entry_point() {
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
                let Ok(m) = chematic_smiles::parse(&s) else {
                    continue;
                };
                n += 1;
                let _ = chematic_chem::bottcher::bottcher_complexity(&m);
                let _ = cleanup(&m);
                let _ = charge_parent(&m);
                let _ = fragment_parent(&m);
                let _ = canonical_tautomer(&m);
                let _ = assign_cip(&m);
                let _ = generic_murcko_scaffold(&m);
                assert!(!calc_mol_formula(&m).is_empty(), "{s}");
                let _ = brenk_matches(&m);
                let _ = gasteiger_charges(&m);
                let _ = add_hydrogens(&m);
                let _ = iupac_name_stereo(&m);
                let _ = murcko_scaffold(&m);
                let _ = enumerate_tautomers(&m);
                let _ = tpsa(&m);
                let _ = remove_hydrogens(&m);
                let _ = detect_named_functional_groups(&m);
                let _ = brics_fragments(&m);
                let _ = estate_indices(&m);
                let _ = bertz_ct(&m);
                let _ = has_zwitterion(&m);
                let _ = assign_ez_bonds(&m);
                let _ = enumerate_stereoisomers(&m);
            }
        }
    }
    assert!(n > 3000, "{n}");
}
