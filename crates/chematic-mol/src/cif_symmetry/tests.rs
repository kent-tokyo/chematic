use super::*;
use chematic_core::Element;
use chematic_crystal::{Occupancy, SiteSpecies};

fn op(text: &str) -> CifSymmetryOperation {
    parse_operation(text, None).unwrap_or_else(|e| panic!("failed to parse '{text}': {e}"))
}

fn site(el: Element, frac: [f64; 3], label: Option<&str>) -> PeriodicSite {
    PeriodicSite::new(
        vec![SiteSpecies::full(el)],
        FractionalCoord::new(frac),
        label.map(str::to_string),
    )
    .unwrap()
}

// -- Rational -----------------------------------------------------

#[test]
fn rational_reduces_to_lowest_terms() {
    let r = Rational::new(2, 4, "2/4").unwrap();
    assert_eq!(r, Rational::new(1, 2, "1/2").unwrap());
}

#[test]
fn rational_normalizes_sign_onto_numerator() {
    let r = Rational::new(1, -2, "1/-2").unwrap();
    assert_eq!(r, Rational::new(-1, 2, "-1/2").unwrap());
}

#[test]
fn rational_zero_denominator_is_rejected() {
    assert_eq!(
        Rational::new(1, 0, "1/0"),
        Err(CifSymmetryError::ZeroDenominator {
            text: "1/0".to_string()
        })
    );
}

#[test]
fn rational_mod1_wraps_negative_and_over_one() {
    let r = Rational::new(-1, 3, "-1/3").unwrap();
    assert_eq!(r.mod1(), Rational::new(2, 3, "2/3").unwrap());
    let r2 = Rational::new(4, 3, "4/3").unwrap();
    assert_eq!(r2.mod1(), Rational::new(1, 3, "1/3").unwrap());
}

#[test]
fn rational_sum_reduces_before_narrowing_intermediates() {
    let a = Rational::new(1, 4_294_967_296, "").unwrap();
    assert_eq!(
        a.checked_add(a, "").unwrap(),
        Rational::new(1, 2_147_483_648, "").unwrap()
    );
    assert_eq!(
        a.checked_add(a.checked_neg("").unwrap(), "").unwrap(),
        Rational::ZERO
    );
    assert!(
        Rational::new(i64::MAX, 1, "")
            .unwrap()
            .checked_add(Rational::new(1, 1, "").unwrap(), "")
            .is_err()
    );
}

#[test]
fn parses_large_reducible_translation_sum() {
    let parsed = op("x+1/4294967296+1/4294967296,y,z");
    assert_eq!(
        parsed.translation[0],
        Rational::new(1, 2_147_483_648, "").unwrap()
    );
}

// -- parse_operation: accepted grammar ----------------------------

#[test]
fn parses_identity() {
    let o = op("x,y,z");
    assert_eq!(o.rotation, IDENTITY_ROTATION);
    assert!(o.translation.iter().all(|t| *t == Rational::ZERO));
}

#[test]
fn parses_inversion_case_and_whitespace_insensitive() {
    let a = op("-x,-y,-z");
    let b = op(" -X , -Y , -Z ");
    assert_eq!(a.rotation, b.rotation);
    assert_eq!(a.translation, b.translation);
    assert_eq!(a.rotation, [[-1, 0, 0], [0, -1, 0], [0, 0, -1]]);
}

#[test]
fn parses_half_translation_and_leading_sign() {
    let o = op("x+1/2,y,z");
    assert_eq!(o.rotation, IDENTITY_ROTATION);
    assert_eq!(o.translation[0], Rational::new(1, 2, "").unwrap());
    assert_eq!(o.translation[1], Rational::ZERO);
}

#[test]
fn parses_leading_fraction_before_variable() {
    let o = op("1/2-x,-y,1/2+z");
    assert_eq!(o.rotation[0], [-1, 0, 0]);
    assert_eq!(o.translation[0], Rational::new(1, 2, "").unwrap());
}

#[test]
fn parses_combined_variable_terms_and_rational_translation() {
    let o = op("-y+x,-y,1/3+z");
    assert_eq!(o.rotation, [[1, -1, 0], [0, -1, 0], [0, 0, 1]]);
    assert_eq!(o.translation[2], Rational::new(1, 3, "").unwrap());
    assert_eq!(determinant3(&o.rotation), -1);
}

#[test]
fn parses_x_minus_y_two_thirds() {
    let o = op("x-y,x,z+2/3");
    assert_eq!(o.rotation, [[1, -1, 0], [1, 0, 0], [0, 0, 1]]);
    assert_eq!(o.translation[2], Rational::new(2, 3, "").unwrap());
}

// -- parse_operation: rejections ----------------------------------

#[test]
fn rejects_wrong_comma_count() {
    assert!(matches!(
        parse_operation("x,y", None),
        Err(CifSymmetryError::MalformedSymmetryOperation { .. })
    ));
    assert!(matches!(
        parse_operation("x,y,z,w", None),
        Err(CifSymmetryError::MalformedSymmetryOperation { .. })
    ));
}

#[test]
fn rejects_unknown_variable() {
    assert!(matches!(
        parse_operation("x,y,w", None),
        Err(CifSymmetryError::UnsupportedSymmetryExpression { .. })
    ));
}

#[test]
fn rejects_malformed_double_slash_fraction() {
    assert!(matches!(
        parse_operation("x,y,1/2/3", None),
        Err(CifSymmetryError::MalformedSymmetryOperation { .. })
    ));
}

#[test]
fn rejects_zero_denominator() {
    assert_eq!(
        parse_operation("x,y,1/0", None),
        Err(CifSymmetryError::ZeroDenominator {
            text: "x,y,1/0".to_string()
        })
    );
}

#[test]
fn rejects_repeated_variable_as_unsupported_coefficient() {
    assert!(matches!(
        parse_operation("x+x,y,z", None),
        Err(CifSymmetryError::UnsupportedSymmetryExpression { .. })
    ));
}

#[test]
fn rejects_doubled_operator() {
    assert!(matches!(
        parse_operation("x+-y,y,z", None),
        Err(CifSymmetryError::MalformedSymmetryOperation { .. })
    ));
}

#[test]
fn rejects_dangling_operator() {
    assert!(matches!(
        parse_operation("x+,y,z", None),
        Err(CifSymmetryError::MalformedSymmetryOperation { .. })
    ));
}

#[test]
fn rejects_parentheses_and_multiplication() {
    assert!(matches!(
        parse_operation("(x),y,z", None),
        Err(CifSymmetryError::UnsupportedSymmetryExpression { .. })
    ));
    assert!(matches!(
        parse_operation("2*x,y,z", None),
        Err(CifSymmetryError::UnsupportedSymmetryExpression { .. })
    ));
}

#[test]
fn decimal_translations_snap_to_space_group_fractions() {
    // COD 1559960 writes its operations this way; 0.37 is no fraction.
    for (dec, frac) in [
        ("-x,y+0.5,-z+.5", "-x,y+1/2,-z+1/2"),
        ("x-0.3333,y+0.16667,z+1.", "x-1/3,y+1/6,z+1"),
    ] {
        assert_eq!(op(dec).translation, op(frac).translation);
    }
    for text in ["x+0.37,y,z", "x+0.5.5,y,z", "x+.,y,z"] {
        assert!(parse_operation(text, None).is_err(), "{text}");
    }
}

#[test]
fn rejects_singular_rotation_matrix() {
    // Two rows both encode "x" (row0 == row1): determinant 0.
    match parse_operation("x,x,z", None) {
        Err(CifSymmetryError::InvalidRotationMatrix { determinant, .. }) => {
            assert_eq!(determinant, 0);
        }
        other => panic!("expected InvalidRotationMatrix, got {other:?}"),
    }
}

// -- resolve_symmetry_operations ------------------------------------

#[test]
fn missing_identity_is_rejected() {
    let tokens: Vec<String> = "loop_ _symmetry_equiv_pos_as_xyz -x,-y,-z"
        .split_whitespace()
        .map(str::to_string)
        .collect();
    assert_eq!(
        resolve_symmetry_operations(&tokens),
        Err(CifSymmetryError::MissingIdentityOperation)
    );
}

#[test]
fn single_identity_operation_resolves_successfully() {
    let tokens: Vec<String> = vec![
        "_symmetry_equiv_pos_as_xyz".to_string(),
        "x,y,z".to_string(),
    ];
    let ops = resolve_symmetry_operations(&tokens).unwrap().unwrap();
    assert_eq!(ops.len(), 1);
    assert!(is_identity(&ops[0]));
}

#[test]
fn duplicate_operation_within_one_source_is_rejected() {
    let tokens: Vec<String> = vec![
        "loop_".to_string(),
        "_symmetry_equiv_pos_as_xyz".to_string(),
        "x,y,z".to_string(),
        "-x,-y,-z".to_string(),
        "-x,-y,-z".to_string(),
    ];
    assert!(matches!(
        resolve_symmetry_operations(&tokens),
        Err(CifSymmetryError::DuplicateSymmetryOperation { .. })
    ));
}

#[test]
fn no_operation_tag_present_returns_none() {
    let tokens: Vec<String> = vec!["_cell_length_a".to_string(), "5.0".to_string()];
    assert_eq!(resolve_symmetry_operations(&tokens), Ok(None));
}

#[test]
fn conflicting_alias_lists_are_rejected() {
    let tokens: Vec<String> = vec![
        "_symmetry_equiv_pos_as_xyz".to_string(),
        "x,y,z".to_string(),
        "_space_group_symop_operation_xyz".to_string(),
        "-x,-y,-z".to_string(),
    ];
    // Two standalone single-operation sources: [x,y,z] vs [-x,-y,-z] --
    // both individually valid (each contains no identity issue on its
    // own duplicate check), but genuinely different content.
    assert_eq!(
        resolve_symmetry_operations(&tokens),
        Err(CifSymmetryError::ConflictingSymmetryOperationLists)
    );
}

#[test]
fn equivalent_alias_lists_collapse_to_one_without_error() {
    let tokens: Vec<String> = vec![
        "loop_".to_string(),
        "_symmetry_equiv_pos_as_xyz".to_string(),
        "x,y,z".to_string(),
        "-x,-y,-z".to_string(),
        "loop_".to_string(),
        "_space_group_symop_operation_xyz".to_string(),
        "-x,-y,-z".to_string(),
        "x,y,z".to_string(),
    ];
    let ops = resolve_symmetry_operations(&tokens).unwrap().unwrap();
    assert_eq!(ops.len(), 2);
}

#[test]
fn multi_column_loop_with_id_column_is_parsed() {
    let tokens: Vec<String> = vec![
        "loop_".to_string(),
        "_space_group_symop_id".to_string(),
        "_space_group_symop_operation_xyz".to_string(),
        "1".to_string(),
        "x,y,z".to_string(),
        "2".to_string(),
        "-x,-y,-z".to_string(),
    ];
    let sources = scan_operation_sources(&tokens);
    assert_eq!(sources.len(), 1);
    assert_eq!(sources[0].len(), 2);
    assert_eq!(sources[0][0], (Some("1".to_string()), "x,y,z".to_string()));
    assert_eq!(
        sources[0][1],
        (Some("2".to_string()), "-x,-y,-z".to_string())
    );

    // The id survives all the way into the parsed CifSymmetryOperation,
    // not just the raw scan.
    let ops = resolve_symmetry_operations(&tokens).unwrap().unwrap();
    assert_eq!(ops[0].source_id.as_deref(), Some("1"));
    assert_eq!(ops[1].source_id.as_deref(), Some("2"));
}

// -- expand_sites -----------------------------------------------------

fn cubic() -> Lattice {
    Lattice::cubic(10.0).unwrap()
}

#[test]
fn expand_special_position_at_origin_is_not_duplicated() {
    let ops = vec![op("x,y,z"), op("-x,-y,-z")];
    let sites = vec![site(Element::C, [0.0, 0.0, 0.0], Some("C1"))];
    let out = expand_sites(&sites, &ops, &cubic()).unwrap();
    assert_eq!(out.len(), 1);
    assert_eq!(out[0].label.as_deref(), Some("C1"));
}

#[test]
fn expand_general_position_produces_one_site_per_operation() {
    let ops = vec![op("x,y,z"), op("-x,-y,-z")];
    let sites = vec![site(Element::C, [0.1, 0.2, 0.3], Some("C1"))];
    let out = expand_sites(&sites, &ops, &cubic()).unwrap();
    assert_eq!(out.len(), 2);
    assert_eq!(out[0].label.as_deref(), Some("C1"));
    assert_eq!(out[1].label.as_deref(), Some("C1@sym2"));
    let f = out[1].fractional.0;
    assert!((f[0] - 0.9).abs() < 1e-9);
    assert!((f[1] - 0.8).abs() < 1e-9);
    assert!((f[2] - 0.7).abs() < 1e-9);
}

#[test]
fn identity_not_first_in_declared_order_still_produces_identity_image_first() {
    // Inversion declared BEFORE identity in the source list.
    let ops = vec![op("-x,-y,-z"), op("x,y,z")];
    let sites = vec![site(Element::C, [0.1, 0.2, 0.3], Some("C1"))];
    let out = expand_sites(&sites, &ops, &cubic()).unwrap();
    assert_eq!(out.len(), 2);
    // Identity's image is first in output and keeps the label
    // unchanged; the inversion op (declared list position 1) produced
    // the second output site, suffixed by its ORIGINAL declared index.
    assert_eq!(out[0].label.as_deref(), Some("C1"));
    let f0 = out[0].fractional.0;
    assert!((f0[0] - 0.1).abs() < 1e-9 && (f0[1] - 0.2).abs() < 1e-9 && (f0[2] - 0.3).abs() < 1e-9);
    assert_eq!(out[1].label.as_deref(), Some("C1@sym1"));
}

#[test]
fn expand_preserves_unlabeled_site_as_unlabeled_throughout() {
    let ops = vec![op("x,y,z"), op("-x,-y,-z")];
    let sites = vec![site(Element::C, [0.1, 0.2, 0.3], None)];
    let out = expand_sites(&sites, &ops, &cubic()).unwrap();
    assert_eq!(out.len(), 2);
    assert!(out.iter().all(|s| s.label.is_none()));
}

#[test]
fn expand_wraps_translated_coordinate_into_unit_cell() {
    let ops = vec![op("x,y,z"), op("x+1/2,y,z")];
    let sites = vec![site(Element::C, [0.8, 0.1, 0.1], Some("C1"))];
    let out = expand_sites(&sites, &ops, &cubic()).unwrap();
    assert_eq!(out.len(), 2);
    let f = out[1].fractional.0;
    assert!(
        (f[0] - 0.3).abs() < 1e-9,
        "expected wrap to 0.3, got {}",
        f[0]
    );
}

#[test]
fn expand_preserves_disorder_composition_across_every_image() {
    let ops = vec![op("x,y,z"), op("-x,-y,-z")];
    let disordered = PeriodicSite::new(
        vec![
            SiteSpecies {
                element: Element::FE,
                occupancy: Occupancy::new(0.6).unwrap(),
            },
            SiteSpecies {
                element: Element::NI,
                occupancy: Occupancy::new(0.4).unwrap(),
            },
        ],
        FractionalCoord::new([0.1, 0.2, 0.3]),
        Some("Fe1".to_string()),
    )
    .unwrap();
    let out = expand_sites(&[disordered], &ops, &cubic()).unwrap();
    assert_eq!(out.len(), 2);
    for s in &out {
        assert_eq!(s.species.len(), 2);
        let fe = s
            .species
            .iter()
            .find(|sp| sp.element == Element::FE)
            .unwrap();
        let ni = s
            .species
            .iter()
            .find(|sp| sp.element == Element::NI)
            .unwrap();
        assert!((fe.occupancy.value() - 0.6).abs() < 1e-9);
        assert!((ni.occupancy.value() - 0.4).abs() < 1e-9);
    }
}

#[test]
fn expand_different_species_colliding_at_same_position_is_a_typed_error() {
    let ops = vec![op("x,y,z"), op("-x,-y,-z")];
    // Both sites sit exactly at the origin, an inversion-invariant
    // special position, but hold different elements -- must not
    // silently pick one.
    let sites = vec![
        site(Element::FE, [0.0, 0.0, 0.0], Some("Fe1")),
        site(Element::NI, [0.0, 0.0, 0.0], Some("Ni1")),
    ];
    match expand_sites(&sites, &ops, &cubic()) {
        Err(CifPeriodicError::Symmetry(CifSymmetryError::SymmetrySiteCollision { .. })) => {}
        other => panic!("expected SymmetrySiteCollision, got {other:?}"),
    }
}

#[test]
fn expansion_too_large_is_rejected_before_doing_the_work() {
    // operation_count (1) * asymmetric_site_count (MAX_EXPANSION_PRODUCT+1)
    // exceeds the cap -- the guard fires before the O(n^2) dedup scan
    // runs, so constructing the (cheap) oversized site list is fine;
    // this proves the actual `expand_sites` entry point rejects it, not
    // just the arithmetic in isolation.
    let ops: Vec<CifSymmetryOperation> = vec![op("x,y,z")];
    let too_many_sites: Vec<PeriodicSite> = (0..(MAX_EXPANSION_PRODUCT + 1))
        .map(|i| site(Element::C, [i as f64 / 1e6, 0.0, 0.0], None))
        .collect();
    match expand_sites(&too_many_sites, &ops, &cubic()) {
        Err(CifPeriodicError::Symmetry(CifSymmetryError::ExpansionTooLarge {
            operation_count,
            asymmetric_site_count,
            limit,
        })) => {
            assert_eq!(operation_count, 1);
            assert_eq!(asymmetric_site_count, MAX_EXPANSION_PRODUCT + 1);
            assert_eq!(limit, MAX_EXPANSION_PRODUCT);
        }
        other => panic!("expected ExpansionTooLarge, got {other:?}"),
    }

    // Sanity: the ordinary tiny case still succeeds (guard isn't
    // over-tight).
    let tiny_sites = vec![site(Element::C, [0.1, 0.2, 0.3], None)];
    assert!(expand_sites(&tiny_sites, &ops, &cubic()).is_ok());
}
