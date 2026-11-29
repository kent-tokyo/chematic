//! Contracts for explicit-hydrogen typing in the legacy MMFF94 bond-charge
//! increments, the Crippen per-atom contributions and Gasteiger element
//! parameters.

use chematic_chem::descriptors::{logp_and_mr, logp_crippen_per_atom, mr_per_atom};
use chematic_chem::gasteiger::gasteiger_charges;
use chematic_chem::mmff94_bci::{MmffType, assign_mmff94_type, mmff94_charges_typed};
use chematic_chem::topo_descriptors::{chi2, chi3, chi4, num_valence_electrons};
use chematic_chem::vsa::{slogp_vsa, smr_vsa};
use chematic_core::{AtomIdx, Molecule};

fn mol(smiles: &str) -> Molecule {
    chematic_smiles::parse(smiles).unwrap_or_else(|e| panic!("{smiles}: {e:?}"))
}

fn formal_charge(m: &Molecule) -> f64 {
    m.atoms().map(|(_, a)| f64::from(a.charge)).sum()
}

#[test]
fn mmff94_typed_charges_cover_explicit_hydrogen_and_hetero_pairs() {
    let cases = [
        "[H]C([H])([H])[H]",
        "[H]C([H])=C([H])[H]",
        "[H]C(C)=O",
        "[H]N(C)C",
        "[H]N(C)C(C)=O",
        "[H]SC",
        "[H]OC",
        "COc1ccccc1",
        "Oc1ccccc1",
        "Fc1ccccc1",
        "Clc1ccccc1",
        "Brc1ccccc1",
        "Ic1ccccc1",
        "CC(=O)OP(O)(O)=O",
        "COP(=O)(OC)OC",
        "c1ccoc1",
        "c1ccsc1",
    ];
    for smiles in cases {
        let m = mol(smiles);
        let q = mmff94_charges_typed(&m);
        assert_eq!(q.len(), m.atom_count(), "{smiles}");
        assert!(q.iter().all(|v| v.is_finite()), "{smiles}: {q:?}");
        let total: f64 = q.iter().sum();
        assert!(
            (total - formal_charge(&m)).abs() < 1e-9,
            "{smiles}: charge sum {total}"
        );
    }
}

#[test]
fn mmff94_heavy_atom_types_for_hydrogen_parents() {
    let amide = mol("[H]N(C)C(C)=O");
    assert_eq!(assign_mmff94_type(&amide, AtomIdx(0)), MmffType::Other);
    assert_eq!(assign_mmff94_type(&amide, AtomIdx(1)), MmffType::Namide);
    assert_eq!(
        assign_mmff94_type(&mol("[H]SC"), AtomIdx(1)),
        MmffType::Sthio
    );
    assert_eq!(
        assign_mmff94_type(&mol("c1ccoc1"), AtomIdx(3)),
        MmffType::Oaromatic
    );
    assert_eq!(
        assign_mmff94_type(&mol("c1ccsc1"), AtomIdx(3)),
        MmffType::Saromatic
    );
    assert_eq!(
        assign_mmff94_type(&mol("CC(=O)OP(O)(O)=O"), AtomIdx(3)),
        MmffType::Oester
    );
}

#[test]
fn crippen_graph_hydrogens_take_their_parent_type() {
    for smiles in ["[H]OC", "[H]C([H])([H])O", "[H]c1ccccc1", "[H][H]", "[H]"] {
        let m = mol(smiles);
        let per_atom = logp_crippen_per_atom(&m);
        let mr = mr_per_atom(&m);
        assert_eq!(per_atom.len(), m.atom_count(), "{smiles}");
        assert_eq!(mr.len(), m.atom_count(), "{smiles}");
        let (logp, total_mr) = logp_and_mr(&m);
        assert!(logp.is_finite() && total_mr.is_finite(), "{smiles}");
        let slogp = slogp_vsa(&m);
        let smr = smr_vsa(&m);
        assert!(slogp.iter().chain(&smr).all(|v| v.is_finite()), "{smiles}");
    }
    // An explicit graph hydrogen and an implicit one give the same totals.
    let (explicit, explicit_mr) = logp_and_mr(&mol("[H]OC"));
    let (implicit, implicit_mr) = logp_and_mr(&mol("OC"));
    assert!(
        (explicit - implicit).abs() < 1e-9,
        "{explicit} vs {implicit}"
    );
    assert!((explicit_mr - implicit_mr).abs() < 1e-9);
}

#[test]
fn gasteiger_covers_sulfur_oxidation_and_light_metals() {
    assert!(gasteiger_charges(&chematic_core::MoleculeBuilder::new().build()).is_empty());
    for smiles in [
        "C=S",
        "CS(C)=O",
        "CS(=O)(=O)C",
        "C[Be]C",
        "C=[Be]",
        "C[Mg]C",
        "CB(C)C",
        "C[Si](C)(C)C",
        "CP(C)C",
    ] {
        let m = mol(smiles);
        let q = gasteiger_charges(&m);
        assert_eq!(q.len(), m.atom_count(), "{smiles}");
    }
    let sulfone = mol("CS(=O)(=O)C");
    let q = gasteiger_charges(&sulfone);
    assert!(q[2] < 0.0 && q[1] > q[2], "sulfone S/O: {q:?}");
}

#[test]
fn higher_order_chi_and_valence_electrons_stay_consistent() {
    let m = mol("CC(C)CC(C)(C)CO");
    let (c2, c3, c4) = (chi2(&m), chi3(&m), chi4(&m));
    assert!(c2 > c3 && c3 > 0.0 && c4 >= 0.0, "{c2} {c3} {c4}");
    assert_eq!(chi4(&mol("CC")), 0.0);
    // He, Li, Be, B contribute their period-row valence electron counts.
    assert_eq!(num_valence_electrons(&mol("[He]")), 2);
    assert_eq!(num_valence_electrons(&mol("[Li]")), 1);
    assert_eq!(num_valence_electrons(&mol("[Be]")), 2);
    assert_eq!(num_valence_electrons(&mol("[B]")), 3);
}
