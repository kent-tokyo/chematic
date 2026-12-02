//! Conjugated polyene stereo: RDKit-model canonical SMILES must equal
//! RDKit 2026.09.2 `MolToSmiles(MolFromSmiles(input))`. Inputs are random
//! spellings of every stereoisomer of branched / cross-conjugated skeletons,
//! which exercise the double-bond direction bookkeeping of `Canon.cpp`.

const CASES: &[(&str, &str)] = &[
    ("C(=C(C)\\C(C)=C\\C)/C", "C/C=C(C)/C(C)=C/C"),
    ("CC(/C(=C/C)C)=C/C", "C/C=C(C)\\C(C)=C\\C"),
    ("C(/C)=C(/C(C)=C\\C)C", "C/C=C(C)\\C(C)=C/C"),
    ("C(/C)=C\\C(=C\\C)C=C", "C=CC(/C=C/C)=C\\C"),
    ("C/C=C(C=C)\\C=C\\C", "C=CC(=C/C)/C=C/C"),
    ("C(=C\\C)(/C=C\\C)C=C", "C=CC(/C=C\\C)=C\\C"),
    ("C/C=C\\C(C=C)=C/C", "C=CC(/C=C\\C)=C/C"),
    ("C(/C)=C\\C(=CC)/C=C/C", "CC=C(/C=C/C)/C=C/C"),
    ("C(=C/C)(/C=C\\C)\\C=C\\C", "C\\C=C/C(=C\\C)/C=C/C"),
    ("C(/C=C\\C)(=C\\C)\\C=C\\C", "C\\C=C/C(/C=C/C)=C/C"),
    ("C/C=C\\C(=CC)/C=C\\C", "CC=C(/C=C\\C)/C=C\\C"),
    ("O/C=C/C(=CO)/C=C/O", "OC=C(/C=C/O)/C=C/O"),
    ("C(=C/C(=C\\O)/C=C/O)/O", "O\\C=C/C(=C\\O)/C=C/O"),
    ("O\\C=C/C(/C=C/O)=C/O", "O\\C=C/C(/C=C/O)=C/O"),
    ("O/C=C\\C(/C=C\\O)=CO", "OC=C(/C=C\\O)/C=C\\O"),
    ("CC=C1CCC(=CC)CC1", "CC=C1CCC(=CC)CC1"),
    ("C(=C\\C)/C(/C=C\\C)=C\\C=C\\C", "C\\C=C/C(/C=C/C)=C/C=C/C"),
    ("C/C=C\\C(=C/C=C/C)/C=C\\C", "C/C=C\\C(=C/C=C/C)/C=C\\C"),
    ("C(=C\\C)/C(=C/C=C\\C)/C=C/C", "C/C=C\\C=C(/C=C/C)/C=C/C"),
    ("C(=C/C(=C\\C=C\\C)/C=C/C)/C", "C\\C=C/C(=C\\C=C\\C)/C=C/C"),
    ("C/C=C\\C(/C=C\\C)=C/C=C\\C", "C/C=C\\C=C(/C=C\\C)/C=C\\C"),
    ("C\\C=C/C(=C\\C=C/C)/C=C/C", "C\\C=C/C=C(\\C=C/C)/C=C/C"),
    ("C\\C=C/C(/C=C/C)=C/C=C\\C", "C\\C=C/C=C(/C=C\\C)\\C=C\\C"),
    ("C(=C\\C=C(/C=C/C)/C=C/C)/C", "C/C=C/C=C(/C=C/C)/C=C/C"),
    (
        "C(=C/C)(/C=C/C)C(=C\\C)\\C=C\\C",
        "C/C=C/C(=C\\C)C(/C=C/C)=C/C",
    ),
    (
        "C\\C=C/C(C(=C\\C)/C=C/C)=C/C",
        "C\\C=C/C(=C/C)C(=C\\C)/C=C/C",
    ),
    (
        "C/C=C(\\C=C/C)C(/C=C\\C)=C\\C",
        "C\\C=C/C(=C/C)C(/C=C\\C)=C/C",
    ),
    (
        "C(=C\\C)(C(=C\\C)/C=C/C)\\C=C\\C",
        "C/C=C(/C=C/C)C(\\C=C\\C)=C\\C",
    ),
    (
        "C/C=C(C(/C=C\\C)=C/C)\\C=C\\C",
        "C\\C=C/C(=C\\C)C(/C=C/C)=C/C",
    ),
    (
        "C/C=C(C(\\C=C/C)=C/C)/C=C\\C",
        "C\\C=C/C(=C/C)C(/C=C\\C)=C\\C",
    ),
    (
        "C(C(/C=C/C)=C/C)(=C/C)\\C=C/C",
        "C\\C=C/C(=C/C)C(/C=C/C)=C/C",
    ),
    (
        "C(\\C=C/C)(C(=C\\C)/C=C/C)=C\\C",
        "C\\C=C/C(=C\\C)C(=C\\C)/C=C/C",
    ),
    (
        "C/C=C(C(=C/C)/C=C\\C)\\C=C/C",
        "C\\C=C/C(=C\\C)C(/C=C\\C)=C/C",
    ),
    (
        "C/C=C/C(=C/C)C(=C\\C)/C=C/C",
        "C/C=C(/C=C/C)C(=C/C)\\C=C\\C",
    ),
    (
        "C(=C/C(=C(/C(=C/F)Cl)Br)I)\\F",
        "F/C=C(Cl)/C(Br)=C(I)/C=C/F",
    ),
    ("F\\C=C(/C(=C(I)/C=C/F)Br)Cl", "F/C=C/C(I)=C(Br)/C(Cl)=C\\F"),
    (
        "C(=C\\F)/C(I)=C(Br)\\C(=C\\F)Cl",
        "F/C=C(Cl)/C(Br)=C(I)\\C=C\\F",
    ),
    (
        "ClC(=C/F)/C(Br)=C(I)\\C=C\\F",
        "F/C=C/C(I)=C(Br)\\C(Cl)=C/F",
    ),
    (
        "C(=C(/C(=C(/C=C\\F)I)Br)Cl)\\F",
        "F\\C=C/C(I)=C(Br)/C(Cl)=C/F",
    ),
    (
        "C(/C=C\\F)(I)=C(\\C(Cl)=C/F)Br",
        "F\\C=C/C(I)=C(Br)/C(Cl)=C\\F",
    ),
    (
        "C(=C/F)/C(=C(\\C(=C\\F)Cl)Br)I",
        "F\\C=C/C(I)=C(Br)\\C(Cl)=C\\F",
    ),
    (
        "BrC(=C(I)/C=C\\F)/C(=C\\F)Cl",
        "F\\C=C/C(I)=C(Br)\\C(Cl)=C/F",
    ),
    (
        "C(=C\\C(=C/C)\\C=C\\C)(C)\\C=C\\C",
        "C/C=C(\\C=C(C)/C=C/C)/C=C/C",
    ),
    (
        "C(=C/C(=C\\C(=C\\C)\\C=C/C)C)/C",
        "C\\C=C/C(C)=C\\C(\\C=C/C)=C\\C",
    ),
    (
        "C/C=C(\\C=C(C)/C=C\\C)/C=C\\C",
        "C\\C=C/C(C)=C\\C(\\C=C/C)=C/C",
    ),
    (
        "C(\\C=C\\C)(/C=C(\\C=C\\C)C)=C\\C",
        "C/C=C/C(C)=C\\C(\\C=C\\C)=C\\C",
    ),
    (
        "C/C=C(\\C=C/C)/C=C(\\C=C\\C)C",
        "C\\C=C/C(/C=C(C)\\C=C\\C)=C\\C",
    ),
    (
        "CC(=C/C(=C\\C)/C=C/C)/C=C\\C",
        "C\\C=C/C(C)=C\\C(=C/C)\\C=C\\C",
    ),
    (
        "C/C=C/C(C)=C\\C(=C/C)\\C=C/C",
        "C\\C=C/C(=C/C)/C=C(C)\\C=C\\C",
    ),
    (
        "C/C=C/C(=C\\C)/C=C(\\C=C/C)C",
        "C\\C=C/C(C)=C\\C(\\C=C\\C)=C\\C",
    ),
    ("C1/C(/C=C/C)=C/C=C/C=C\\C=1", "C/C=C/C1=C\\C=C\\C=C/C=C\\1"),
    (
        "C(=C\\C)/C1=C/C=C/C=C\\C=C\\1",
        "C/C=C/C1=C/C=C/C=C\\C=C\\1",
    ),
    (
        "C1=C/C(/C=C\\C)=C\\C=C\\C=C/1",
        "C\\C=C/C1=C/C=C/C=C\\C=C\\1",
    ),
    (
        "C1(/C=C\\C=C/C=C\\C=1)\\C=C\\C",
        "C/C=C/C1=C/C=C\\C=C/C=C\\1",
    ),
    (
        "C1/C=C\\C=C/C=C(\\C=C/C)/C=1",
        "C\\C=C/C1=C\\C=C/C=C\\C=C\\1",
    ),
    (
        "C1=C\\C=C/C=C(\\C=C\\C)/C=C/1",
        "C/C=C/C1=C\\C=C/C=C\\C=C\\1",
    ),
    ("C1=C\\C=C\\C=C/C(/C=C/C)=C\\1", "C/C=C/C1=C/C=C/C=C/C=C\\1"),
    (
        "C1/C=C/C(/C=C\\C)=C\\C=C/C=1",
        "C\\C=C/C1=C/C=C\\C=C\\C=C\\1",
    ),
    ("C1=C/C=C/C=C(/C=C\\C)\\C=C/1", "C\\C=C/C1=C/C=C/C=C/C=C\\1"),
    (
        "C1\\C=C/C=C/C=C(/C=1)\\C=C/C",
        "C\\C=C/C1=C\\C=C\\C=C/C=C\\1",
    ),
    (
        "C1/C=C/C=C/C=C(\\C=C/C)/C=1",
        "C\\C=C/C1=C\\C=C\\C=C\\C=C\\1",
    ),
    ("C1/C=C\\C=C/C=C\\C=1\\C=C/C", "C\\C=C/C1=C/C=C\\C=C/C=C\\1"),
    ("C/C=N/C(/C=N/C)=C/C", "C/C=N/C(/C=N/C)=C/C"),
    ("C(\\C)=N/C(=C\\C)/C=N/C", "C/C=C(/C=N/C)\\N=C\\C"),
    ("C(/C)=N/C(/C=N/C)=C/C", "C\\C=N/C(/C=N/C)=C/C"),
    ("N(=C/C(=C/C)/N=C\\C)\\C", "C\\C=N/C(=C\\C)/C=N/C"),
    ("C/C=C(\\C=N/C)/N=C/C", "C/C=N/C(/C=N\\C)=C/C"),
    ("C/C=N/C(/C=N\\C)=C\\C", "C/C=C(/C=N\\C)\\N=C\\C"),
    ("N(=C/C(/N=C\\C)=C\\C)/C", "C\\C=N/C(/C=N\\C)=C/C"),
    ("C(/N=C\\C)(=C/C)\\C=N/C", "C\\C=N/C(/C=N\\C)=C\\C"),
    ("N(=C\\C)/N=C/C", "C/C=N/N=C/C"),
    ("C(/C)=N/N=C/C", "C/C=N\\N=C\\C"),
    ("C(/C)=N/N=C\\C", "C/C=N\\N=C/C"),
    ("C(C)(\\C=C\\C)=C(C)/C=C/C", "C/C=C/C(C)=C(C)/C=C/C"),
    ("C(/C=C\\C)(C)=C(\\C=C\\C)C", "C\\C=C/C(C)=C(C)/C=C/C"),
    ("C(\\C)=C/C(=C(\\C=C\\C)C)C", "C/C=C/C(C)=C(C)\\C=C\\C"),
    ("C(=C/C(=C(\\C=C\\C)C)C)/C", "C\\C=C/C(C)=C(C)\\C=C\\C"),
    ("C\\C=C/C(=C(C)/C=C\\C)C", "C\\C=C/C(C)=C(C)/C=C\\C"),
    ("CC(/C=C\\C)=C(C)/C=C\\C", "C\\C=C/C(C)=C(C)\\C=C/C"),
    ("C/C=C/C(C(/C=C/C)=C/C)=C\\C", "C/C=C/C(=C\\C)C(/C=C/C)=C/C"),
    (
        "C(/C=C\\C)(=C\\C)C(\\C=C/C)=C\\C",
        "C\\C=C/C(=C/C)C(/C=C\\C)=C/C",
    ),
    (
        "C(=C/C)/C(=C/C)C(/C=C/C)=C\\C",
        "C\\C=C/C(=C/C)C(=C\\C)/C=C/C",
    ),
    (
        "C(/C(=C\\C)C(/C=C/C)=C/C)=C/C",
        "C\\C=C/C(=C\\C)C(/C=C/C)=C/C",
    ),
    (
        "C(\\C)=C/C(=C/C)C(=C/C)/C=C/C",
        "C/C=C(/C=C/C)C(\\C=C\\C)=C\\C",
    ),
    (
        "C(/C(C(/C=C\\C)=C\\C)=C/C)=C/C",
        "C\\C=C/C(=C/C)C(/C=C\\C)=C\\C",
    ),
    (
        "C(=C/C(=C/C)C(=C/C)/C=C/C)/C",
        "C\\C=C/C(=C/C)C(/C=C/C)=C/C",
    ),
    (
        "C(=C/C)/C(=C\\C)C(/C=C\\C)=C/C",
        "C\\C=C/C(=C\\C)C(/C=C\\C)=C/C",
    ),
    (
        "C(=C\\C)/C(=C/C)C(=C\\C)/C=C/C",
        "C/C=C(/C=C/C)C(=C/C)\\C=C\\C",
    ),
    (
        "C(/C)=C(\\C=C\\C)C(=C/C)/C=C\\C",
        "C\\C=C/C(=C\\C)C(=C\\C)/C=C/C",
    ),
    ("c1(ccc(cc1)/C=C/C)/C=C/C", "C/C=C/c1ccc(/C=C/C)cc1"),
    ("c1(ccc(cc1)/C=C\\C)/C=C/C", "C/C=C\\c1ccc(/C=C/C)cc1"),
    ("c1cc(ccc1/C=C\\C)/C=C\\C", "C/C=C\\c1ccc(/C=C\\C)cc1"),
    ("CC=c1ccc(cc1)=CC", "CC=c1ccc(=CC)cc1"),
];

#[test]
fn polyene_stereo_canonical_smiles_match_rdkit() {
    let mut failures = Vec::new();
    for (input, want) in CASES {
        let mol = chematic_smiles::parse(input).unwrap();
        let got = chematic_smiles::rdkit_canonical_smiles(&mol).unwrap();
        if got != *want {
            failures.push(format!("{input}: got {got}, want {want}"));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
