//! RDKit 2026.09.3 parity for PEOE_VSA, BertzCT, BalabanJ and Ipc on
//! inputs where chematic followed RDKit 2026.03 or its own molecule model:
//! explicit `[H]` atoms, radicals, aromatic boron, dative bonds, and Ipc of
//! large molecules (eigenvalue expansion). Expected values from RDKit
//! 2026.09.3.

use chematic_chem::descriptors::{balaban_j, ipc};
use chematic_chem::topo_descriptors::bertz_ct;
use chematic_chem::vsa::peoe_vsa;

fn mol(s: &str) -> chematic_core::Molecule {
    chematic_smiles::parse(s).unwrap()
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * b.abs().max(1.0)
}

fn assert_bins(smiles: &str, nonzero: &[(usize, f64)]) {
    let got = peoe_vsa(&mol(smiles));
    assert_eq!(got.len(), 14);
    for (i, &g) in got.iter().enumerate() {
        let want = nonzero.iter().find(|(k, _)| *k == i).map_or(0.0, |p| p.1);
        assert!(close(g, want), "{smiles} bin {i}: {g} != {want} ({got:?})");
    }
}

#[test]
fn peoe_vsa_matches_rdkit_2026_09() {
    // Radical CH2 has no pi electron to give: sp3, not conjugated.
    assert_bins(
        "[CH2]C=C",
        &[
            (4, 6.578935683598497),
            (5, 6.076020106833881),
            (6, 6.923737199690624),
        ],
    );
    // Aromatic boron is SP in RDKit, which has no Gasteiger parameters:
    // every charge is NaN and lands in the last bin.
    assert_bins("b1ccccc1", &[(13, 37.03278986673671)]);
    // Explicit hydrogen atoms are folded into their heavy atom.
    assert_bins("[H]O[H]", &[(0, 5.476191835881363)]);
    assert_bins("[H]c1ccccc1", &[(5, 36.39820241076966)]);
    // The donor end of a dative bond does not count toward hybridization.
    assert_bins(
        "C->C1=CC(N2CCC(=O)N2)=CC=C1",
        &[
            (1, 15.229241105136737),
            (5, 24.619922828310838),
            (6, 12.13273413692322),
            (7, 12.965578028838586),
            (8, 5.687386274683562),
            (11, 5.907179729351506),
        ],
    );
}

#[test]
fn bertz_ct_weighs_dative_bonds_as_single() {
    for (smiles, want) in [
        ("N->[Cu]<-N", 2.7548875021634682),
        ("[NH3][Pt]([NH3])(Cl)Cl", 23.11941547876375),
        ("C->C1=CC(N2CCC(=O)N2)=CC=C1", 335.45156003747087),
        ("[CH2]C=C", 7.5097750043269365),
    ] {
        let got = bertz_ct(&mol(smiles));
        assert!(close(got, want), "{smiles}: {got} != {want}");
    }
}

#[test]
fn balaban_j_ignores_explicit_hydrogens() {
    for (smiles, want) in [
        ("[H]O[H]", 0.0),
        ("[H]c1ccccc1", 3.000000000000001),
        ("N->[Cu]<-N", 1.6329931618554523),
    ] {
        let got = balaban_j(&mol(smiles));
        assert!(close(got, want), "{smiles}: {got} != {want}");
    }
}

#[test]
fn ipc_keeps_precision_for_large_molecules() {
    let got = ipc(&mol(&"C".repeat(120)));
    let want = 3.2592886384332892e25;
    assert!((got - want).abs() <= 1e-9 * want, "{got} != {want}");
    // Explicit hydrogen atoms are folded into their heavy atom.
    assert_eq!(ipc(&mol("[H]O[H]")), 0.0);
    assert!(close(ipc(&mol("[H]c1ccccc1")), 34.39946188043973));
}
