use std::error::Error;

use crate::coordinate_comparison::{
    CoordinateComparisonError, MAX_COMPARISON_ATOMS, MAX_COMPARISON_THRESHOLDS, compare_coordinates,
};
use crate::geometry_check::ensemble::{EnsembleScreenError, EnsembleScreenLimits, screen_ensemble};
use crate::geometry_check::{GeometryCheckConfig, GeometryCheckError, MAX_GEOMETRY_CHECK_ATOMS};
use crate::pdb::write_pdb_checked;
use crate::torsion_motif::checked::{
    MAX_HISTOGRAM_BINS, TorsionDiagnosticError, torsion_distance_checked,
};
use crate::xyz::{CoordinateField, CoordinateWriteError, write_xyz_checked};
use chematic_core::{Atom, Coords3D, Element, Molecule, MoleculeBuilder};
use chematic_smiles::parse;

fn carbon_atoms(count: usize) -> Molecule {
    let mut builder = MoleculeBuilder::new();
    for _ in 0..count {
        builder.add_atom(Atom::new(Element::C));
    }
    builder.build()
}

#[test]
fn torsion_diagnostics_explain_rejected_inputs() {
    use TorsionDiagnosticError::*;
    let bins = format!("histogram bin count must be in 1..={MAX_HISTOGRAM_BINS}");
    for (error, message) in [
        (InvalidBinCount, bins.as_str()),
        (NonFiniteAngle { index: 7 }, "angle 7 is non-finite"),
        (
            BinCountOverflow { index: 8 },
            "observation 8 would overflow its bin",
        ),
        (EmptyHistogram, "histogram has no observations"),
        (
            IncompatibleHistograms,
            "histograms must have the same bin count",
        ),
        (InvalidComponentCount, "fit component count is invalid"),
        (InvalidIterationCount, "fit iteration count is invalid"),
        (FitWorkLimit, "fit exceeds the work limit"),
        (EmptyFit, "fit has no components"),
        (InvalidComponent { index: 9 }, "fit component 9 is invalid"),
        (ZeroTotalWeight, "fit has zero total weight"),
        (NumericOverflow, "numeric calculation is not finite"),
        (
            MoleculeLimit,
            "molecule exceeds the 512 atom or 4096 bond search limit",
        ),
        (
            CoordinateCount {
                expected: 7,
                actual: 4,
            },
            "expected 7 coordinates, got 4",
        ),
        (
            NonFiniteCoordinate { atom: 8 },
            "atom 8 has a non-finite coordinate",
        ),
        (
            UnsupportedBond { bond: 3 },
            "bond 3 has an unsupported order for exact self-matching",
        ),
        (InvalidSearchLimit, "torsion search limits are invalid"),
        (InvalidMotifAtom { atom: 5 }, "motif atom 5 is out of range"),
        (DuplicateMotifAtom, "motif atoms must be distinct"),
        (DisconnectedMotif, "consecutive motif atoms must be bonded"),
        (
            ConformerCoordinateCount {
                conformer: 2,
                expected: 5,
                actual: 4,
            },
            "conformer 2 has 4 coordinates, expected 5",
        ),
        (
            NonFiniteConformerCoordinate {
                conformer: 6,
                atom: 1,
            },
            "conformer 6 atom 1 is non-finite",
        ),
    ] {
        assert_eq!(error.to_string(), message);
    }
}

#[test]
fn torsion_search_distinguishes_no_motif_from_a_resource_limit() {
    let coordinates = Coords3D::new_zeroed(3);
    let result =
        torsion_distance_checked(&parse("CCC").unwrap(), &coordinates, &coordinates, 4, 100)
            .unwrap();
    assert!(result.exhaustive);
    assert_eq!(result.distance, None);
    assert_eq!(result.mappings_examined, 0);

    let too_large = carbon_atoms(513);
    assert_eq!(
        torsion_distance_checked(&too_large, &coordinates, &coordinates, 4, 100).unwrap_err(),
        TorsionDiagnosticError::MoleculeLimit
    );
}

#[test]
fn coordinate_comparison_diagnostics_name_indices_and_limits() {
    use CoordinateComparisonError::*;
    let atom_limit = format!("coordinate count exceeds {MAX_COMPARISON_ATOMS}");
    let cutoff_limit = format!("threshold count exceeds {MAX_COMPARISON_THRESHOLDS}");
    for (error, message) in [
        (Empty, "coordinate sets must not be empty"),
        (
            LengthMismatch {
                reference: 3,
                candidate: 2,
            },
            "coordinate counts differ: 3 and 2",
        ),
        (AtomLimit, atom_limit.as_str()),
        (EmptySelection, "atom selection must not be empty"),
        (
            SelectionTooLarge,
            "atom selection is longer than the coordinate set",
        ),
        (
            IndexOutOfBounds { index: 9 },
            "atom index 9 is out of bounds",
        ),
        (DuplicateIndex { index: 7 }, "atom index 7 is repeated"),
        (
            WeightCount {
                expected: 3,
                actual: 2,
            },
            "expected 3 weights, got 2",
        ),
        (
            InvalidWeight { index: 4 },
            "weight for atom 4 must be finite and positive",
        ),
        (
            NonFiniteCoordinate { index: 8 },
            "atom 8 has a non-finite coordinate",
        ),
        (TooManyThresholds, cutoff_limit.as_str()),
        (
            InvalidThreshold { index: 1 },
            "threshold 1 must be finite and nonnegative",
        ),
        (NumericOverflow, "coordinate arithmetic overflowed"),
    ] {
        assert_eq!(error.to_string(), message);
    }
    // A one-point fit can translate these coordinates while their raw difference overflows.
    assert_eq!(
        compare_coordinates(&[[1e308, 0., 0.]], &[[-1e308, 0., 0.]], None, &[]).unwrap_err(),
        NumericOverflow
    );
}

#[test]
fn ensemble_preflight_errors_preserve_their_cause() {
    use EnsembleScreenError::*;
    let config = GeometryCheckConfig::default();
    let limits = EnsembleScreenLimits {
        max_frames: 1,
        max_coordinate_points: 4,
        max_pairs_per_frame: 6,
        max_total_pairs: 6,
    };
    let mol = carbon_atoms(MAX_GEOMETRY_CHECK_ATOMS + 1);
    let frame = Coords3D::new_zeroed(1);
    let error = screen_ensemble(&mol, &[frame], &config, limits).unwrap_err();
    assert_eq!(error, Geometry(GeometryCheckError::AtomLimit));
    assert_eq!(
        error
            .source()
            .and_then(|source| source.downcast_ref::<GeometryCheckError>()),
        Some(&GeometryCheckError::AtomLimit)
    );
    assert!(error.to_string().starts_with("ensemble geometry: "));
    for (error, message) in [
        (EmptyFrames, "ensemble requires at least one frame"),
        (
            Limit {
                resource: "frames",
                actual: 3,
                limit: 2,
            },
            "ensemble frames 3 exceeds 2",
        ),
        (ArithmeticOverflow, "ensemble work estimate overflows"),
        (Allocation, "cannot allocate ensemble summaries"),
    ] {
        assert_eq!(error.to_string(), message);
        assert!(error.source().is_none());
    }
}

#[test]
fn coordinate_writer_diagnostics_identify_the_unrepresentable_field() {
    use CoordinateWriteError::*;
    let mol = parse("C").unwrap();
    let mut coords = Coords3D::new_zeroed(1);
    coords.points[0].y = 0.0001;
    let rounding = write_pdb_checked(&mol, &coords, &[CoordinateField::Coordinates]).unwrap_err();
    assert_eq!(rounding, PdbCoordinatePrecision { atom: 0, axis: 1 });
    coords.points[0].y = 100_000.0;
    let out_of_range = write_pdb_checked(&mol, &coords, &[]).unwrap_err();
    assert_eq!(out_of_range, PdbCoordinateOutOfRange { atom: 0, axis: 1 });
    let comment = write_xyz_checked(&mol, &coords, "two\nlines", &[]).unwrap_err();
    assert_eq!(comment, InvalidComment);
    for (error, message) in [
        (
            CoordinateCount {
                expected: 3,
                actual: 2,
            },
            "expected 3 coordinates, got 2",
        ),
        (
            NonFiniteCoordinate { atom: 5 },
            "atom 5 has a non-finite coordinate",
        ),
        (
            Wildcard { atom: 6 },
            "atom 6 is a wildcard that cannot be represented",
        ),
        (comment, "XYZ comment must not contain CR, LF or NUL"),
        (
            RequiredFieldLost(CoordinateField::Connectivity),
            "required field Connectivity would be lost",
        ),
        (TooManyPdbAtoms, "PDB serial numbers exceed five columns"),
        (
            out_of_range,
            "PDB coordinate for atom 0, axis 1 exceeds eight columns",
        ),
        (
            rounding,
            "PDB coordinate for atom 0, axis 1 would be rounded",
        ),
    ] {
        assert_eq!(error.to_string(), message);
    }
}

#[test]
fn legacy_pdb_limit_rejects_the_first_excess_model_or_atom() {
    use crate::pdb::{PdbParseLimits, PdbResourceLimitError, parse_pdb_atoms_with_limits};

    let mut builder = MoleculeBuilder::new();
    builder.add_atom(Atom::new(Element::CL));
    let mol = builder.build();
    let atom = write_pdb_checked(&mol, &Coords3D::new_zeroed(1), &[])
        .unwrap()
        .text;
    let atoms = parse_pdb_atoms_with_limits(&atom, &PdbParseLimits::default()).unwrap();
    assert_eq!(atoms.len(), 1);
    assert_eq!(atoms[0].element, "Cl");
    let limits = PdbParseLimits {
        max_models: 1,
        max_atoms: 1,
        ..Default::default()
    };
    assert_eq!(
        parse_pdb_atoms_with_limits("MODEL        1\nENDMDL\nMODEL        2\nENDMDL\n", &limits)
            .unwrap_err(),
        PdbResourceLimitError {
            resource: "models",
            actual: 2,
            limit: 1
        },
    );
    assert_eq!(
        parse_pdb_atoms_with_limits(&atom.repeat(2), &limits).unwrap_err(),
        PdbResourceLimitError {
            resource: "atoms",
            actual: 2,
            limit: 1
        },
    );
}

#[test]
fn torsion_profile_rejects_more_than_the_supported_component_count() {
    use crate::torsion_motif::checked::{MAX_COMPONENTS, normalized_fit};
    use crate::torsion_motif::{TorsionProfileFit, VonMisesComponent};

    let mut profile = TorsionProfileFit {
        components: vec![
            VonMisesComponent {
                weight: 1.,
                mu_deg: 0.,
                kappa: 0.
            };
            MAX_COMPONENTS
        ],
    };
    let normalized = normalized_fit(&profile).unwrap();
    assert_eq!(normalized.components.len(), MAX_COMPONENTS);
    assert_eq!(
        normalized.components.iter().map(|c| c.weight).sum::<f64>(),
        1.
    );
    profile.components.push(profile.components[0]);
    assert_eq!(
        normalized_fit(&profile),
        Err(TorsionDiagnosticError::InvalidComponentCount)
    );
}

#[test]
fn strict_pdb_reports_a_partial_optional_field_on_its_source_line() {
    use crate::pdb::{PdbParseError, PdbParseLimits, PdbStrictError, parse_pdb_atoms_strict};

    let atom = write_pdb_checked(&parse("C").unwrap(), &Coords3D::new_zeroed(1), &[])
        .unwrap()
        .text;
    let atom = atom.lines().next().unwrap();
    let input = format!("REMARK valid header\n{}\n", &atom[..58]);
    assert!(matches!(
        parse_pdb_atoms_strict(&input, &PdbParseLimits::default()),
        Err(PdbStrictError::Parse(PdbParseError {
            line: 2,
            field: "occupancy"
        }))
    ));
}

#[test]
fn ensemble_rejects_out_of_range_coordinates_without_hiding_later_frames() {
    use crate::geometry_check::ensemble::FrameScreenOutcome;
    use chematic_core::{AtomIdx, Point3};

    let mol = parse("CC").unwrap();
    let mut overflow = Coords3D::new_zeroed(2);
    overflow.set(AtomIdx(0), Point3::new(f64::MAX, 0.0, 0.0));
    overflow.set(AtomIdx(1), Point3::new(-f64::MAX, 0.0, 0.0));
    let invalid = Coords3D::new_zeroed(1);
    let valid = Coords3D::new_zeroed(2);
    let limits = EnsembleScreenLimits {
        max_frames: 3,
        max_coordinate_points: 5,
        max_pairs_per_frame: 1,
        max_total_pairs: 3,
    };
    let report = screen_ensemble(
        &mol,
        &[overflow, invalid, valid],
        &GeometryCheckConfig::default(),
        limits,
    )
    .unwrap();
    assert_eq!(report.invalid, 2);
    assert!(matches!(
        report.frames[0],
        FrameScreenOutcome::Invalid {
            index: 0,
            error: GeometryCheckError::CoordinateRange { atom: AtomIdx(0) }
        }
    ));
    assert!(matches!(
        report.frames[1],
        FrameScreenOutcome::Invalid { index: 1, .. }
    ));
    assert!(matches!(
        report.frames[2],
        FrameScreenOutcome::Checked { index: 2, .. }
    ));
}
