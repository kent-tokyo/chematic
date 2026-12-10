//! PubChem rows where `rdkit_num_atoms` refuses because RDKit falls back to
//! its approximate ring finder (bis-strapped porphyrins, 10M-row PubChem
//! prefix rescan, benchmarks/2026-12-08-pubchem-residuals). Expected counts
//! are `Chem.MolFromSmiles(s).GetNumAtoms()` from RDKit 2026.09.3.

use chematic_smiles::rdkit::rdkit_num_atoms_approx_rings;
use chematic_smiles::{RdkitSmilesError, parse, rdkit_num_atoms};

const PUBCHEM: [(u32, &str, usize); 3] = [
    (
        10855309,
        "CC1(O[C@@H]2COC3=C4C(=CC=C3)OC[C@@H]5[C@@H](COC6=C7C(=CC=C6)OC[C@@H]8[C@@H](COC9=CC=CC3=C9C6=C9C=CC(=N9)C(=C9C=CC(=C4C4=NC(=C7C7=CC=C6[N-]7)C=C4)[N-]9)C4=C(C=CC=C4OC[C@@H]4[C@@H](CO3)OC(O4)(C)C)OC[C@H]2O1)OC(O8)(C)C)OC(O5)(C)C)C.[C-]#[O+].[Ru+2]",
        95,
    ),
    (
        10855310,
        "CC1(OC2COC3=C4C(=CC=C3)OCC5C(COC6=C7C(=CC=C6)OCC8C(COC9=CC=CC3=C9C6=C9C=CC(=N9)C7=C7C=CC(=N7)C4=C4C=CC(=C(C7=CC=C6N7)C6=C(C=CC=C6OCC6C(CO3)OC(O6)(C)C)OCC2O1)N4)OC(O8)(C)C)OC(O5)(C)C)C",
        92,
    ),
    (
        10975351,
        "CC1(O[C@H]2COC3=C4C(=CC=C3)OC[C@H]5[C@H](COC6=C7C(=CC=C6)OC[C@H]8[C@H](COC9=CC=CC3=C9C6=C9C=CC(=N9)C(=C9C=CC(=C4C4=NC(=C7C7=CC=C6[N-]7)C=C4)[N-]9)C4=C(C=CC=C4OC[C@H]4[C@H](CO3)OC(O4)(C)C)OC[C@@H]2O1)OC(O8)(C)C)OC(O5)(C)C)C.O=[Ru]=O",
        95,
    ),
];

fn is_approx_refusal(r: Result<usize, RdkitSmilesError>) -> bool {
    matches!(r, Err(RdkitSmilesError::Unsupported(w)) if w.contains("approximate ring finder"))
}

#[test]
fn pubchem_approximate_ring_rows_are_counted() {
    for (cid, smiles, expected) in PUBCHEM {
        let mol = parse(smiles).unwrap();
        assert!(is_approx_refusal(rdkit_num_atoms(&mol)), "CID {cid}");
        assert_eq!(
            rdkit_num_atoms_approx_rings(&mol).unwrap(),
            expected,
            "CID {cid}"
        );
    }
}

#[test]
fn explicit_hydrogens_are_removed_in_approximate_ring_graphs() {
    // The same graph with bracket hydrogens RDKit's removeHs drops; an
    // isotopic hydrogen stays a graph atom.
    let (_, smiles, expected) = PUBCHEM[1];
    let with_h = format!("{smiles}.[H]C([H])([H])[2H]");
    let mol = parse(&with_h).unwrap();
    assert_eq!(rdkit_num_atoms_approx_rings(&mol).unwrap(), expected + 2);
}

#[test]
fn aromatic_input_still_needs_ring_set() {
    // RDKit's own aromatic spelling of CID 10855310: Kekulize must read the
    // ring set, so the count stays refused.
    let aromatic = "CC1(C)OC2COc3cccc4c3-c3c5nc(c6c7ccc([nH]7)c7c8ccc([nH]8)c(c8nc3C=C8)-c3c(cccc3OCC3OC(C)(C)OC3COc3cccc(c3-7)OCC3OC(C)(C)OC3COc3cccc(c3-6)OCC2O1)OCC1OC(C)(C)OC1CO4)C=C5";
    let mol = parse(aromatic).unwrap();
    assert!(is_approx_refusal(rdkit_num_atoms_approx_rings(&mol)));
}

#[test]
fn ordinary_molecules_match_rdkit_num_atoms() {
    for smiles in ["CCO", "[H]OC([H])([H])C", "c1ccccc1[2H]", "C1CC1.[Na+]"] {
        let mol = parse(smiles).unwrap();
        assert_eq!(
            rdkit_num_atoms_approx_rings(&mol).unwrap(),
            rdkit_num_atoms(&mol).unwrap(),
            "{smiles}"
        );
    }
    // Errors other than the ring-finder refusal pass through unchanged.
    let bad = parse("C1=CC=CC=C1.c1cccc1").unwrap();
    assert_eq!(
        rdkit_num_atoms_approx_rings(&bad).is_err(),
        rdkit_num_atoms(&bad).is_err()
    );
}
