use chematic_mol::mol2_tripos::audit::{Mol2AuditKind as K, audit_mol2};
use chematic_mol::{
    Mol2Error, Mol2ParseLimits, parse_mol2_record_with_limits, parse_mol2_source_record_with_limits,
};

const VALID: &str = "@<TRIPOS>MOLECULE\nexample\n2 1 0 0 0\nSMALL\nNO_CHARGES\n@<TRIPOS>ATOM\n1 C1 0 0 0 C.3 1 LIG 0.0\n2 O1 1 0 0 O.2 1 LIG 0.0\n@<TRIPOS>BOND\n1 1 2 1\n";

fn audit(input: &str) -> Vec<K> {
    audit_mol2(input, &Mol2ParseLimits::default(), 100)
        .unwrap()
        .issues
        .into_iter()
        .map(|x| x.kind)
        .collect()
}

#[test]
fn valid_source_has_no_findings_and_parses() {
    assert!(audit(VALID).is_empty());
    assert!(parse_mol2_record_with_limits(VALID, &Default::default()).is_ok());
    assert!(parse_mol2_source_record_with_limits(VALID, &Default::default()).is_ok());
}

#[test]
fn detects_header_and_section_problems() {
    let cases = [
        (
            VALID.replace("@<TRIPOS>MOLECULE", "@<TRIPOS>UNKNOWN"),
            K::MissingMolecule,
        ),
        (format!("{VALID}{VALID}"), K::MultipleMolecules),
        (
            VALID.replace("@<TRIPOS>ATOM", "@<TRIPOS>UNKNOWN"),
            K::MissingAtomSection,
        ),
        (
            VALID.replace("@<TRIPOS>ATOM", "@<TRIPOS>ATOM\n@<TRIPOS>ATOM"),
            K::DuplicateAtomSection,
        ),
        (
            VALID.replace("@<TRIPOS>BOND", "@<TRIPOS>BOND\n@<TRIPOS>BOND"),
            K::DuplicateBondSection,
        ),
        (VALID.replace("2 1 0 0 0", "bad counts"), K::InvalidCounts),
        (
            VALID.replace("2 1 0 0 0", "3 1 0 0 0"),
            K::AtomCountMismatch,
        ),
        (
            VALID.replace("2 1 0 0 0", "2 2 0 0 0"),
            K::BondCountMismatch,
        ),
    ];
    for (input, expected) in cases {
        assert!(audit(&input).contains(&expected), "{expected:?}");
    }
}

#[test]
fn detects_atom_row_id_and_numeric_problems() {
    let atom = "1 C1 0 0 0 C.3 1 LIG 0.0";
    let cases = [
        ("1 C1 0 0", K::ShortAtomRow),
        ("0 C1 0 0 0 C.3 1 LIG 0.0", K::InvalidAtomId),
        ("2 C1 0 0 0 C.3 1 LIG 0.0", K::DuplicateAtomId),
        ("1 C1 nope 0 0 C.3 1 LIG 0.0", K::InvalidCoordinate),
        ("1 C1 NaN 0 0 C.3 1 LIG 0.0", K::NonFiniteCoordinate),
        ("1 C1 0 0 0 C.3 nope LIG 0.0", K::InvalidSubstructureId),
        ("1 C1 0 0 0 C.3 1 LIG nope", K::InvalidPartialCharge),
        ("1 C1 0 0 0 C.3 1 LIG inf", K::NonFinitePartialCharge),
    ];
    for (replacement, expected) in cases {
        assert!(
            audit(&VALID.replace(atom, replacement)).contains(&expected),
            "{expected:?}"
        );
    }
}

#[test]
fn detects_bond_row_id_and_graph_problems() {
    let cases = [
        ("1 1 2", K::ShortBondRow),
        ("0 1 2 1", K::InvalidBondId),
        ("1 1 nope 1", K::InvalidBondEndpoint),
        ("1 1 9 1", K::MissingBondAtom),
        ("1 1 1 1", K::SelfBond),
        ("1 1 2 mystery", K::UnknownBondType),
        ("1 1 2 1\n1 2 1 1", K::DuplicateBondId),
        ("1 1 2 1\n2 2 1 1", K::DuplicateBond),
    ];
    for (replacement, expected) in cases {
        assert!(
            audit(&VALID.replace("1 1 2 1\n", &format!("{replacement}\n"))).contains(&expected),
            "{expected:?}"
        );
    }
}

#[test]
fn errors_have_line_and_are_bounded() {
    let input = VALID.replace("1 C1 0 0 0", "1 C1 NaN 0 0");
    let result = audit_mol2(&input, &Default::default(), 20).unwrap();
    assert_eq!(result.issues[0].kind, K::NonFiniteCoordinate);
    assert_eq!(result.issues[0].line, 7);
    assert!(matches!(
        audit_mol2(&input, &Default::default(), 0),
        Err(Mol2Error::ResourceLimit {
            resource: "audit issues",
            ..
        })
    ));
    assert!(
        audit_mol2(VALID, &Default::default(), 0)
            .unwrap()
            .issues
            .is_empty()
    );
    let limits = Mol2ParseLimits {
        max_atoms: 1,
        ..Default::default()
    };
    assert!(matches!(
        audit_mol2(VALID, &limits, 100),
        Err(Mol2Error::ResourceLimit {
            resource: "atom records",
            ..
        })
    ));
}

#[test]
fn existing_parsers_enforce_line_limits_before_line_vector_allocation() {
    let input = "\n".repeat(100_000);
    let limits = Mol2ParseLimits {
        max_lines: 4,
        ..Default::default()
    };
    for result in [
        parse_mol2_record_with_limits(&input, &limits).map(|_| ()),
        parse_mol2_source_record_with_limits(&input, &limits).map(|_| ()),
    ] {
        assert!(matches!(
            result,
            Err(Mol2Error::ResourceLimit {
                resource: "lines",
                actual: 100_000,
                limit: 4
            })
        ));
    }
}

#[test]
fn audit_preserves_input_limit_boundaries_and_source() {
    let variants = [
        (
            Mol2ParseLimits {
                max_input_bytes: VALID.len() - 1,
                ..Default::default()
            },
            "input bytes",
        ),
        (
            Mol2ParseLimits {
                max_line_bytes: 3,
                ..Default::default()
            },
            "line bytes",
        ),
        (
            Mol2ParseLimits {
                max_lines: 3,
                ..Default::default()
            },
            "lines",
        ),
        (
            Mol2ParseLimits {
                max_sections: 2,
                ..Default::default()
            },
            "sections",
        ),
        (
            Mol2ParseLimits {
                max_bonds: 0,
                ..Default::default()
            },
            "bond records",
        ),
    ];
    for (limits, name) in variants {
        assert!(
            matches!(audit_mol2(VALID, &limits, 100), Err(Mol2Error::ResourceLimit { resource, .. }) if resource == name)
        );
    }
    let exact = Mol2ParseLimits {
        max_input_bytes: VALID.len(),
        ..Default::default()
    };
    assert!(audit_mol2(VALID, &exact, 0).unwrap().issues.is_empty());
    assert!(audit(&VALID.replace('\n', "\r\n")).is_empty());
    let with_comments = VALID.replace("@<TRIPOS>ATOM\n", "@<TRIPOS>ATOM\n# comment\n\n");
    assert!(audit(&with_comments).is_empty());
}
