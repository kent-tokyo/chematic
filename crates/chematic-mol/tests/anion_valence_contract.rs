//! RDKit types some anions with more hydrogens than the SMILES valence model
//! does, so the writers state their valence.
use chematic_mol::{HubOptions, hub_convert, parse_mol};
use chematic_smiles::{canonical_smiles, parse};

#[test]
fn anions_state_their_valence_in_every_writer() {
    for smiles in [
        "F[P-](F)(F)(F)F",
        "F[Sb-](F)(F)(F)F",
        "F[As-](F)(F)(F)F",
        "[Cs-]",
    ] {
        let mol = parse(smiles).expect("smiles");
        let v2000 = hub_convert(smiles, "smi", "mol", &HubOptions::default()).expect("mol");
        let back = parse_mol(&v2000).expect("own molfile").0;
        assert_eq!(canonical_smiles(&back), canonical_smiles(&mol), "{smiles}");
        let atom_line = v2000.lines().skip(4).find(|l| {
            let symbol = l.get(31..34).unwrap_or("").trim();
            ["P", "Sb", "As", "Cs"].contains(&symbol)
        });
        let valence = atom_line.and_then(|l| l.get(48..51)).map(str::trim);
        assert!(valence.is_some_and(|v| v != "0"), "{smiles}: {v2000}");
        let v3000 = chematic_mol::write_mol_v3000(&mol, &Default::default(), &[]);
        assert!(v3000.contains(" VAL="), "{smiles}: {v3000}");
        let mrv = hub_convert(smiles, "smi", "mrv", &HubOptions::default()).expect("mrv");
        assert!(mrv.contains("mrvValence="), "{smiles}: {mrv}");
    }
}
