//! RDKit-port reaction SMARTS parser edges: dangling bonds, bad ring
//! numbers, unclosed recursion, isotope-only brackets, ranges and trailing
//! input.

use chematic_smiles::rdkit_reaction_to_smarts;

#[test]
fn malformed_reaction_smarts_are_refused() {
    for rxn in [
        "[C:1]->>[C:1]",
        "[C:1]%>>[C:1]",
        "[C:1]%(x)>>[C:1]",
        "[$(C:1]>>[C:1]",
        "[C:1]>>[C:1])",
        "[C:1]>>[C:1]]",
        "[C{1-x}:1]>>[C:1]",
        "[C:1]-.[O:2]>>[C:1].[O:2]",
        "[C:1](-)[O:2]>>[C:1].[O:2]",
        "[C:1]%(12>>[C:1]",
        "[C:1]%(12x)>>[C:1]",
        "[$([C:1]>>[C:1]",
        "[C;$(C=O:1]>>[C:1]",
        "[CD{2}:1]>>[C:1]",
        "[CD{2-3:1]>>[C:1]",
        "[C:1]C)>>[C:1]",
        "[C:1]>>[C:1]-",
    ] {
        assert!(rdkit_reaction_to_smarts(rxn).is_err(), "{rxn}");
    }
}

#[test]
fn isotope_bond_direction_and_bond_logic_spellings_write() {
    for rxn in [
        "[13:1]>>[13:1]",
        "[13H:1]>>[13H2:1]",
        "[C:1]\\[C:2]=[C:3]/[C:4]>>[C:1]\\[C:2]=[C:3]\\[C:4]",
        "[C:1]-;!@[C:2]>>[C:1].[C:2]",
        "[C:1]=,#[C:2]>>[C:1]-[C:2]",
        "[C:1]-/[C:2]=[C:3]>>[C:1].[C:2]=[C:3]",
        "[C:1]1\\[C:2]=[C:3]/[C:4]CCCCCC1>>[C:1].[C:2]=[C:3][C:4]",
        "[C:1]-!@=[C:2]>>[C:1].[C:2]",
    ] {
        let out = rdkit_reaction_to_smarts(rxn).unwrap_or_else(|e| panic!("{rxn}: {e}"));
        assert!(out.contains(">>"), "{rxn} -> {out}");
    }
}

#[test]
fn mixed_precedence_and_negated_queries_round_trip_as_rdkit_writes_them() {
    // Expected strings are RDKit 2026.09.2 `MolToSmarts(MolFromSmarts(q))`.
    for (query, expected) in [
        ("[!C,N]", "[!C,N]"),
        ("[!C;!N]", "[!C&!N]"),
        ("[C,N;!O]", "[C,N;!O]"),
        ("[C;N,O&S]", "[C;N,O&S]"),
        ("[C,N&O;S]", "[C,N&O;S]"),
        ("[!#6&!#7,O]", "[!#6&!#7,O]"),
        ("[C&!N,O;!S]", "[C&!N,O;!S]"),
        ("C!-,=C", "C!-,=C"),
        ("C!-!=C", "C!-&!=C"),
        ("C-,=;!@C", "C-,=;!@C"),
        ("C!@;-,=C", "C!@;-,=C"),
        ("C-;=,#C", "C-;=,#C"),
        ("[C,N]!-;=,#[O]", "[C,N]!-;=,#O"),
        ("[CH2;R,!R2]", "[C&H2;R,!R2]"),
        ("C-&@,=C", "C-&@,=C"),
        ("[#6;X4&H2,X3&H1]", "[#6;X4&H2,X3&H1]"),
        ("[C,c;!$(C=O)&!$(C#N)]", "[C,c;!$(C=O)&!$(C#N)]"),
    ] {
        assert_eq!(
            chematic_smiles::rdkit_smarts_to_smarts(query).unwrap(),
            expected,
            "{query}"
        );
    }
}
