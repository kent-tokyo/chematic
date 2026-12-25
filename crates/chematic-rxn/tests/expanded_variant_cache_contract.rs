//! `run_reactants` remembers how a SMIRKS with atomic-number primitives is
//! spelled out; a repeated call gives the same answer as the first.

use chematic_rxn::run_reactants;
use chematic_smiles::{canonical_smiles, parse};

fn run(smirks: &str, smiles: &str) -> Result<Vec<Vec<String>>, String> {
    let mol = parse(smiles).unwrap();
    run_reactants(smirks, &[&mol])
        .map(|sets| {
            sets.iter()
                .map(|set| set.iter().map(canonical_smiles).collect())
                .collect()
        })
        .map_err(|e| e.to_string())
}

#[test]
fn repeated_templates_give_the_same_products() {
    for (smirks, smiles) in [
        ("[#6:1][OX2H:2]>>[#6:1][O:2]C", "Oc1ccccc1CCO"),
        // More spellings than are remembered.
        (
            "[#7:1][#6:2][#6:3][#6:4][#6:5][#6:6]>>[#7:1][#6:2].[#6:3][#6:4][#6:5][#6:6]",
            "NCCCCC",
        ),
    ] {
        let first = run(smirks, smiles).unwrap();
        assert!(!first.is_empty(), "{smirks}");
        assert_eq!(run(smirks, smiles).unwrap(), first, "{smirks}");
    }
    for bad in ["[C:1]", "[#x:1]>>[C:1]"] {
        assert_eq!(run(bad, "CC"), run(bad, "CC"), "{bad}");
        assert!(run(bad, "CC").is_err(), "{bad}");
    }
}
