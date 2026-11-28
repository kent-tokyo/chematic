//! Error reporting of the square-planar embedding entry points.
use chematic_3d::rdkit_embed::RdkitEmbedOptions;
use chematic_3d::square_planar_checked::{
    SquarePlanarCheckedConfig, SquarePlanarCheckedError, rdkit_embed_square_planar_checked,
};
use chematic_3d::square_planar_embedding::{
    SquarePlanarEmbedConfig, SquarePlanarEmbedError, SquarePlanarRetryError,
    rdkit_embed_square_planar, rdkit_embed_square_planar_with_retry,
};
use chematic_3d::stereo_constraints::{StereoElement, StereoRejectionReason};
use chematic_core::AtomIdx;

#[test]
fn embed_error_messages_name_the_failure() {
    let cases: Vec<(SquarePlanarEmbedError, &str)> = vec![
        (
            SquarePlanarEmbedError::InvalidThreshold,
            "invalid or overlapping",
        ),
        (
            SquarePlanarEmbedError::NoDeclaration,
            "no square-planar declaration",
        ),
        (
            SquarePlanarEmbedError::UnsupportedCenter {
                center: 3,
                reason: "why",
            },
            "center 3: why",
        ),
        (
            SquarePlanarEmbedError::ValidationUnavailable {
                center: 1,
                reason: "r",
            },
            "output validation unavailable: r",
        ),
        (
            SquarePlanarEmbedError::InvalidCoordinates,
            "invalid coordinates",
        ),
        (
            SquarePlanarEmbedError::AngleOutOfRange {
                center: 0,
                atoms: [1, 2],
                degrees: 120.0,
                trans: true,
            },
            "trans pair 1-2 has angle 120.000",
        ),
        (
            SquarePlanarEmbedError::AngleOutOfRange {
                center: 0,
                atoms: [1, 3],
                degrees: 45.0,
                trans: false,
            },
            "cis pair 1-3",
        ),
    ];
    for (error, needle) in cases {
        assert!(error.to_string().contains(needle), "{error}");
    }
    let both = SquarePlanarRetryError::Both {
        initial: Box::new(SquarePlanarEmbedError::InvalidCoordinates),
        retry: Box::new(SquarePlanarEmbedError::NoDeclaration),
    };
    assert!(both.to_string().starts_with("initial attempt: "), "{both}");
    assert!(
        both.to_string().contains("tightened-bounds retry"),
        "{both}"
    );
}

#[test]
fn checked_error_messages_name_the_failure() {
    let cases: Vec<(SquarePlanarCheckedError, &str)> = vec![
        (
            SquarePlanarCheckedError::InvalidPlanarityLimit,
            "between 0 and 1",
        ),
        (
            SquarePlanarCheckedError::Embedding(SquarePlanarRetryError::Initial(
                SquarePlanarEmbedError::NoDeclaration,
            )),
            "no square-planar declaration",
        ),
        (
            SquarePlanarCheckedError::InvalidCoordinates,
            "invalid generated coordinates",
        ),
        (
            SquarePlanarCheckedError::PlanarityUnavailable { center: 2 },
            "center 2: planarity unavailable",
        ),
        (
            SquarePlanarCheckedError::PlanarityExceeded {
                center: 0,
                measured: 0.5,
                limit: 0.25,
            },
            "0.500000 exceeds 0.250000",
        ),
        (
            SquarePlanarCheckedError::OtherStereo {
                violated: vec![StereoElement::Tetrahedral(AtomIdx(4))],
                unevaluable: vec![(
                    StereoElement::Tetrahedral(AtomIdx(5)),
                    StereoRejectionReason::UnsupportedCoordination,
                )],
            },
            "other declared stereo rejected",
        ),
    ];
    for (error, needle) in cases {
        assert!(error.to_string().contains(needle), "{error}");
    }
}

#[test]
fn entry_points_reject_bad_inputs_before_embedding() {
    let options = RdkitEmbedOptions::default();
    let plain = chematic_smiles::parse("CCO").unwrap();
    assert!(matches!(
        rdkit_embed_square_planar(&plain, &options, SquarePlanarEmbedConfig::default()),
        Err(SquarePlanarEmbedError::NoDeclaration)
    ));
    let overlapping = SquarePlanarEmbedConfig {
        trans_min_degrees: 100.0,
        cis_tolerance_degrees: 30.0,
    };
    let pt = chematic_smiles::parse("[Pt@SP1](F)(Cl)(Br)I").unwrap();
    assert!(matches!(
        rdkit_embed_square_planar_with_retry(&pt, &options, overlapping),
        Err(SquarePlanarRetryError::Initial(
            SquarePlanarEmbedError::InvalidThreshold
        ))
    ));
    for limit in [f64::NAN, -0.1, 1.5] {
        let config = SquarePlanarCheckedConfig {
            angles: SquarePlanarEmbedConfig::default(),
            max_unit_triple_product: limit,
        };
        assert!(matches!(
            rdkit_embed_square_planar_checked(&pt, &options, config),
            Err(SquarePlanarCheckedError::InvalidPlanarityLimit)
        ));
    }
}

#[test]
fn strictest_bounds_are_not_retried() {
    // With trans >= 180 and cis tolerance 0 the tightened bounds equal the
    // original ones, so an angle rejection is returned without a retry.
    let pt = chematic_smiles::parse("[Pt@SP1](F)(Cl)(Br)I").unwrap();
    let strict = SquarePlanarEmbedConfig {
        trans_min_degrees: 180.0,
        cis_tolerance_degrees: 0.0,
    };
    match rdkit_embed_square_planar_with_retry(&pt, &RdkitEmbedOptions::default(), strict) {
        Ok(result) => assert_eq!(result.attempts, 1),
        Err(SquarePlanarRetryError::Initial(_)) => {}
        Err(other) => panic!("unexpected retry: {other}"),
    }
}
