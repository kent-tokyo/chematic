//! Ring atoms whose exocyclic multiple bond points at a halogen or pnictogen
//! go through RDKit's electronegativity comparison.
use chematic_perception::aromaticity_rdkit_parity_only;

#[test]
fn exocyclic_halonium_ylidene_rings_stay_nonaromatic() {
    for smiles in [
        "C1=CC=CC1=[F+]",
        "C1=CC=CC1=[Cl+]",
        "C1=CC=CC1=[Br+]",
        "C1=CC=CC1=[I+]",
        "C1=CC=CS1=P",
    ] {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let perceived = aromaticity_rdkit_parity_only(&mol).unwrap();
        assert!(perceived.atoms().all(|(_, a)| !a.aromatic), "{smiles}");
    }
}

#[test]
fn heteroatom_ring_sweep_completes() {
    for smiles in [
        "FS1=CC=CC=C1",
        "ClS1=CC=CC=C1",
        "C1=CC=CP1=S",
        "C1=CC=CN1=P",
        "C1=CC=CC1=P",
        "C1=CC=CS1=[Se]",
        "C1=CC=C[Se]1=O",
        "c1ccc2c(c1)[i+]c1ccccc21",
        "C1=CC=C[Cl+]1",
        "C1=CC=C[S+]1=Cl",
        "C1=CC=C[Se]1",
        "C1=CC=C[As]1",
    ] {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let _ = aromaticity_rdkit_parity_only(&mol);
    }
}
