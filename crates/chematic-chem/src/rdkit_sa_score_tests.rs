use super::*;

fn mol(smiles: &str) -> Molecule {
    chematic_smiles::parse(smiles).unwrap()
}

/// A one-fragment table in RDKit's format.
fn rdkit_bin(scores: &[f32], keys: &[u32], index: &[u16]) -> Vec<u8> {
    let mut out = b"RDSASCR1".to_vec();
    out.extend((scores.len() as u32).to_le_bytes());
    out.extend((keys.len() as u32).to_le_bytes());
    for s in scores {
        out.extend(s.to_le_bytes());
    }
    for k in keys {
        out.extend(k.to_le_bytes());
    }
    for i in index {
        out.extend(i.to_le_bytes());
    }
    out
}

#[test]
fn reads_rdkit_and_compact_tables() {
    let table =
        SaScoreTable::from_rdkit_bin(&rdkit_bin(&[-1.5, 0.25], &[7, 300], &[1, 0])).unwrap();
    assert_eq!(table.len(), 2);
    assert!(!table.is_empty());
    assert_eq!(table.score(7), 0.25);
    assert_eq!(table.score(300), -1.5);
    assert_eq!(table.score(8), SA_SCORE_DEFAULT_FRAGMENT_SCORE);

    // Same table in the compact format: key deltas 7 and 293 as varints.
    let mut compact = b"CMSASC01".to_vec();
    compact.extend(2u32.to_le_bytes());
    compact.extend(2u32.to_le_bytes());
    compact.extend((-1.5f32).to_le_bytes());
    compact.extend(0.25f32.to_le_bytes());
    compact.extend([1, 0, 0, 0]);
    compact.extend([7, 0xA5, 0x02]);
    assert_eq!(SaScoreTable::from_compact(&compact).unwrap(), table);

    for bad in [
        b"XXXXXXXX".to_vec(),
        b"RDSASCR1\x01".to_vec(),
        rdkit_bin(&[0.0], &[2, 1], &[0, 0]),
        rdkit_bin(&[0.0], &[1], &[3]),
        rdkit_bin(&[0.0], &[1], &[0])[..20].to_vec(),
    ] {
        assert!(SaScoreTable::from_rdkit_bin(&bad).is_err());
    }
    let mut trailing = compact.clone();
    trailing.push(0);
    assert!(SaScoreTable::from_compact(&trailing).is_err());
    assert!(SaScoreTable::from_compact(&compact[..compact.len() - 1]).is_err());
    assert!(SaScoreTable::from_compact(&compact[..20]).is_err());
    assert!(SaScoreTable::from_compact(b"RDSASCR1").is_err());
    let mut overflow = compact[..24].to_vec();
    overflow.extend([0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0x01, 0]);
    assert!(SaScoreTable::from_compact(&overflow).is_err());
}

#[test]
fn smoothing_is_continuous_at_eight() {
    let terms = |fragment| SaTerms {
        fragment,
        atoms: 10,
        bits: 10,
        chiral: 0,
        spiro: 0,
        bridgeheads: 0,
        macrocycles: 0,
    };
    // Find the raw fragment score where the unsmoothed value is 8.
    let n = 10f64;
    let complexity = -(n.powf(1.005) - n);
    let at_eight = (11.0 - 8.0) / 9.0 * 6.5 - 1.0 - 4.0 - complexity;
    let below = terms(at_eight + 1e-6).score();
    let above = terms(at_eight - 1e-6).score();
    assert!((below - 8.0).abs() < 1e-5 && (above - 8.0).abs() < 1e-5);
    assert_eq!(terms(-100.0).score(), 10.0);
    assert_eq!(terms(100.0).score(), 1.0);
    let busy = SaTerms {
        chiral: 2,
        spiro: 1,
        bridgeheads: 2,
        macrocycles: 1,
        atoms: 20,
        bits: 10,
        ..terms(0.0)
    };
    assert!(busy.score() > terms(0.0).score() - 1.0);
}

#[test]
fn empty_molecule_is_an_error() {
    let table = SaScoreTable::from_rdkit_bin(&rdkit_bin(&[0.0], &[1], &[0])).unwrap();
    assert_eq!(
        rdkit_sa_score_with_table(&chematic_core::MoleculeBuilder::new().build(), &table),
        Err(RdkitSaScoreError::EmptyMolecule)
    );
    assert!(
        RdkitSaScoreError::EmptyMolecule
            .to_string()
            .contains("empty")
    );
    assert!(
        RdkitSaScoreError::NoBuiltInTable
            .to_string()
            .contains("feature")
    );
    assert!(invalid("x").to_string().contains("x"));
    assert!(
        RdkitSaScoreError::Unsupported("y".into())
            .to_string()
            .contains("y")
    );
}

#[test]
fn scores_with_an_explicit_table() {
    // Every fragment at the default contribution: only the complexity and
    // symmetry terms vary.
    let table = SaScoreTable::from_rdkit_bin(&rdkit_bin(&[0.0], &[1], &[0])).unwrap();
    let ethanol = rdkit_sa_score_with_table(&mol("CCO"), &table).unwrap();
    let pinanone =
        rdkit_sa_score_with_table(&mol("CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2"), &table).unwrap();
    assert!((1.0..=10.0).contains(&ethanol));
    assert!(pinanone > ethanol);
    // RDKit's upcoming C++ SA score semantics, independently evaluated on
    // RDKit 2026.09.3 with this synthetic table: the sanitized ferrocene
    // graph is now supported by the Morgan port.
    let ferrocene = mol("CN(C)C[C-]12C3=C4C5=C1[Fe++]23456789[C-]%10C6=C7C8=C9%10");
    let score = rdkit_sa_score_with_table(&ferrocene, &table).unwrap();
    assert!((score - 9.198_556_712_971_328).abs() < 1e-9, "{score}");
}

#[cfg(feature = "rdkit-sa-score-table")]
#[test]
fn matches_rdkit_reference_values() {
    // RDKit master CalcSAScore emulated on RDKit 2026.09.3
    // (scripts/validation/rdkit_sa_score.py).
    for (smiles, expected) in REFERENCE {
        let got = rdkit_sa_score(&mol(smiles)).unwrap();
        assert!(
            (got - expected).abs() < 1e-9,
            "{smiles}: {got} vs {expected}"
        );
    }
}

#[cfg(not(feature = "rdkit-sa-score-table"))]
#[test]
fn no_built_in_table_without_the_feature() {
    assert_eq!(
        rdkit_sa_score(&mol("CCO")),
        Err(RdkitSaScoreError::NoBuiltInTable)
    );
}

#[cfg(feature = "rdkit-sa-score-table")]
const REFERENCE: &[(&str, f64)] = &[
    ("CCO", 1.9802570083081399),
    ("CC(=O)Oc1ccccc1C(=O)O", 1.5800397680261966),
    ("C1CC2CCC1C2", 3.6530341457581637),
    ("C1CCC2(CC1)CCCC2", 2.529459776163648),
    ("CN1CCC[C@H]1c1cccnc1", 2.499925536038095),
    ("O=C1CCCCCCCCCCCN1", 2.3351956717207276),
    ("CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2", 4.120342499275498),
];
