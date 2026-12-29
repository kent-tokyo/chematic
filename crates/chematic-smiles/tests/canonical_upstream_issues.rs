//! Canonical SMILES found wrong while checking other toolkits' reports.

use chematic_smiles::{canonical_smiles, parse};

fn one_spelling(spellings: &[&str]) -> String {
    let first = canonical_smiles(&parse(spellings[0]).unwrap());
    for smiles in spellings {
        assert_eq!(canonical_smiles(&parse(smiles).unwrap()), first, "{smiles}");
    }
    first
}

#[test]
fn cross_conjugated_alkenes_have_one_spelling() {
    let out = one_spelling(&[
        "O=C(/C=C/c1ccccc1)/C=C/c1ccccc1",
        "c1ccc(cc1)/C=C/C(=O)/C=C/c1ccccc1",
        "C(\\C=C\\c1ccccc1)(/C=C/c1ccccc1)=O",
    ]);
    assert_eq!(out.matches("=C").count(), 2, "{out}");
}

#[test]
fn exocyclic_alkenes_on_a_five_membered_ring_have_one_spelling() {
    // The ring double bond cannot be E/Z, whether or not the input marks both
    // of its ends.
    let out = one_spelling(&[
        "C/C=C/C(=C1\\C/C(=C\\C)/C=C\\1)/C",
        "C/C=C/C(C)=C1C=C/C(=C/C)C/1",
        "C(=C/C(=C1/C=CC(=C/C)/C/1)/C)\\C",
    ]);
    assert_eq!(canonical_smiles(&parse(&out).unwrap()), out);
}

#[test]
fn an_unspecified_double_bond_between_alkenes_stays_unspecified() {
    let out = canonical_smiles(&parse("COC(\\C(C)=C/Br)=C1C(O)\\C1=C(\\C)CO").unwrap());
    assert!(out.contains("=C1C("), "{out}");
    assert_eq!(canonical_smiles(&parse(&out).unwrap()), out);
}

#[test]
fn many_look_alike_rings_finish() {
    let rings: Vec<String> = (3..12)
        .map(|n| format!("C1{}1", "C".repeat(n - 1)))
        .collect();
    let forward = rings.join(".");
    let backward: Vec<&str> = rings.iter().rev().map(String::as_str).collect();
    let out = one_spelling(&[&forward, &backward.join(".")]);
    assert_eq!(out.matches('.').count(), 8, "{out}");
}

#[test]
fn equivalent_atoms_told_apart_by_map_numbers_finish() {
    // Tetrakis(triphenylphosphine)palladium with every atom mapped.
    let mut map = 0;
    let mut atom = |symbol: &str| {
        map += 1;
        format!("[{symbol}:{map}]")
    };
    let phenyl = |atom: &mut dyn FnMut(&str) -> String| {
        let first = atom("c");
        let rest: String = (0..4).map(|_| atom("cH")).collect();
        format!("{first}1{rest}{}1", atom("cH"))
    };
    let phosphine = |atom: &mut dyn FnMut(&str) -> String| {
        let p = atom("P");
        format!("{p}({})({}){}", phenyl(atom), phenyl(atom), phenyl(atom))
    };
    let ligands: Vec<String> = (0..4).map(|_| phosphine(&mut atom)).collect();
    let smiles = format!(
        "{}({})({})({}){}",
        atom("Pd"),
        ligands[0],
        ligands[1],
        ligands[2],
        ligands[3]
    );
    let out = canonical_smiles(&parse(&smiles).unwrap());
    assert_eq!(canonical_smiles(&parse(&out).unwrap()), out);
}

#[test]
fn plain_smiles_keeps_a_charged_sulfoxide_written_from_the_sulfur() {
    for smiles in [
        "[S@@+]([O-])(C)CC",
        "[S@+]([O-])(C)CC",
        "C[S@+]([O-])CC",
        "CC1COCC[S@+]1[O-]",
        "[S@+]1([O-])CC(C)OCC1",
    ] {
        let mol = parse(smiles).unwrap();
        let written = chematic_smiles::write(&mol);
        assert_eq!(
            canonical_smiles(&parse(&written).unwrap()),
            canonical_smiles(&mol),
            "{smiles} -> {written}"
        );
    }
}
