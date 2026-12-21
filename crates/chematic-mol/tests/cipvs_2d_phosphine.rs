//! Wedge-defined trivalent phosphorus stereo in three 2D formats.
use chematic_mol::{parse_cdxml, parse_mol, parse_mol_v3000};
use chematic_smiles::canonical_smiles;

const DIR: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/cipvs-2d-phosphine/"
);

#[test]
fn phosphine_wedges_survive_atom_orders_formats_and_reflection() {
    for order in ["orig", "perm"] {
        for format in ["mol", "v3000", "cdxml", "mirror"] {
            let suffix = match format {
                "mol" => ".mol",
                "v3000" => "-v3000.mol",
                "cdxml" => ".cdxml",
                _ => "-mirror.mol",
            };
            let input = std::fs::read_to_string(format!("{DIR}VS138-{order}{suffix}")).unwrap();
            let mol = match format {
                "v3000" => parse_mol_v3000(&input).unwrap().0,
                "cdxml" => parse_cdxml(&input).unwrap().0,
                _ => parse_mol(&input).unwrap().0,
            };
            let expected = if format == "mirror" {
                "C=1C=C(C=CC=1)[P@@](C)CCC"
            } else {
                "C=1C=C(C=CC=1)[P@](C)CCC"
            };
            assert_eq!(canonical_smiles(&mol), expected, "{order} {format}");
        }
    }
}

#[test]
fn independent_small_phosphine_wedges_match_reference_smiles() {
    for (name, smiles) in [
        ("methyl-fluorochloro-at", "C[P@](F)Cl"),
        ("methyl-fluorochloro-atat", "C[P@@](F)Cl"),
        ("methyl-fluorobromo-at", "C[P@](F)Br"),
        ("methyl-fluorobromo-atat", "C[P@@](F)Br"),
    ] {
        let input = std::fs::read_to_string(format!("{DIR}{name}.mol")).unwrap();
        let actual = parse_mol(&input).unwrap().0;
        let reference = chematic_smiles::parse(smiles).unwrap();
        assert_eq!(
            canonical_smiles(&actual),
            canonical_smiles(&reference),
            "{name}"
        );
    }
}

#[test]
fn asymmetric_ring_arms_are_distinguished_without_tagging_symmetric_rings() {
    for order in ["0", "4"] {
        for (suffix, source) in [
            (".mol", "C1C[P@](C=C1)C2=CC=CC=C2"),
            ("-mirror.mol", "C1C[P@@](C=C1)C2=CC=CC=C2"),
        ] {
            let input =
                std::fs::read_to_string(format!("{DIR}pubchem-565349-{order}{suffix}")).unwrap();
            let actual = parse_mol(&input).unwrap().0;
            let reference = chematic_smiles::parse(source).unwrap();
            assert_eq!(
                canonical_smiles(&actual),
                canonical_smiles(&reference),
                "{order}{suffix}"
            );
        }
    }
    let input = std::fs::read_to_string(format!("{DIR}symmetric-ring-wedge.mol")).unwrap();
    let actual = parse_mol(&input).unwrap().0;
    let (_, phosphorus) = actual
        .atoms()
        .find(|(_, atom)| atom.element == chematic_core::Element::P)
        .unwrap();
    assert_eq!(phosphorus.chirality, chematic_core::Chirality::None);
}

#[test]
fn unknown_and_incoming_wedges_do_not_specify_phosphorus() {
    let input = std::fs::read_to_string(format!("{DIR}VS138-orig.mol")).unwrap();
    let original: Vec<String> = input.lines().map(str::to_owned).collect();
    let atoms: usize = original[3][..3].trim().parse().unwrap();
    let bonds: usize = original[3][3..6].trim().parse().unwrap();
    let p = (0..atoms)
        .find(|&i| original[4 + i][31..34].trim() == "P")
        .unwrap()
        + 1;
    let bond_lines = 4 + atoms..4 + atoms + bonds;
    let endpoints = |line: &str| -> (usize, usize, usize) {
        (
            line[..3].trim().parse().unwrap(),
            line[3..6].trim().parse().unwrap(),
            line[9..12].trim().parse().unwrap(),
        )
    };
    let wedge = bond_lines
        .clone()
        .find(|&i| {
            let (a, _, stereo) = endpoints(&original[i]);
            a == p && (stereo == 1 || stereo == 6)
        })
        .unwrap();
    let plain = bond_lines
        .clone()
        .find(|&i| {
            let (a, b, stereo) = endpoints(&original[i]);
            (a == p || b == p) && stereo == 0
        })
        .unwrap();
    for mode in ["unknown", "incoming"] {
        let mut lines = original.clone();
        if mode == "unknown" {
            lines[plain].replace_range(9..12, "  4");
        } else {
            let (a, b, _) = endpoints(&lines[wedge]);
            lines[wedge].replace_range(..6, &format!("{b:3}{a:3}"));
        }
        let mol = parse_mol(&(lines.join("\n") + "\n")).unwrap().0;
        assert!(
            !mol.atom(chematic_core::AtomIdx((p - 1) as u32))
                .chirality
                .is_tetrahedral(),
            "{mode}"
        );
    }
}
