//! Validated torsion analysis, with limits on profile fitting and self-matching.
//!
//! These helpers operate on torsion angles or existing histograms. They do not
//! infer chemistry, guarantee fit quality, or establish dataset independence.
use super::{
    MAX_KAPPA, TorsionHistogram, TorsionProfileFit, VonMisesComponent, fit_von_mises_mixture,
    jensen_shannon_divergence, wrap_deg,
};

/// Resource limits for checked profile work, independent of the legacy API.
pub const MAX_HISTOGRAM_BINS: usize = 4096;
pub const MAX_COMPONENTS: usize = 128;
pub const MAX_FIT_ITERATIONS: usize = 10_000;
pub const MAX_FIT_WORK: usize = 20_000_000;

#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum TorsionDiagnosticError {
    InvalidBinCount,
    NonFiniteAngle {
        index: usize,
    },
    BinCountOverflow {
        index: usize,
    },
    EmptyHistogram,
    IncompatibleHistograms,
    InvalidComponentCount,
    InvalidIterationCount,
    FitWorkLimit,
    EmptyFit,
    InvalidComponent {
        index: usize,
    },
    ZeroTotalWeight,
    NumericOverflow,
    MoleculeLimit,
    CoordinateCount {
        expected: usize,
        actual: usize,
    },
    NonFiniteCoordinate {
        atom: usize,
    },
    UnsupportedBond {
        bond: u32,
    },
    InvalidSearchLimit,
    InvalidMotifAtom {
        atom: u32,
    },
    DuplicateMotifAtom,
    DisconnectedMotif,
    ConformerCoordinateCount {
        conformer: usize,
        expected: usize,
        actual: usize,
    },
    NonFiniteConformerCoordinate {
        conformer: usize,
        atom: usize,
    },
}
impl std::fmt::Display for TorsionDiagnosticError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InvalidBinCount => {
                write!(f, "histogram bin count must be in 1..={MAX_HISTOGRAM_BINS}")
            }
            Self::NonFiniteAngle { index } => write!(f, "angle {index} is non-finite"),
            Self::BinCountOverflow { index } => {
                write!(f, "observation {index} would overflow its bin")
            }
            Self::EmptyHistogram => write!(f, "histogram has no observations"),
            Self::IncompatibleHistograms => write!(f, "histograms must have the same bin count"),
            Self::InvalidComponentCount => write!(f, "fit component count is invalid"),
            Self::InvalidIterationCount => write!(f, "fit iteration count is invalid"),
            Self::FitWorkLimit => write!(f, "fit exceeds the work limit"),
            Self::EmptyFit => write!(f, "fit has no components"),
            Self::InvalidComponent { index } => write!(f, "fit component {index} is invalid"),
            Self::ZeroTotalWeight => write!(f, "fit has zero total weight"),
            Self::NumericOverflow => write!(f, "numeric calculation is not finite"),
            Self::MoleculeLimit => {
                write!(f, "molecule exceeds the 512 atom or 4096 bond search limit")
            }
            Self::CoordinateCount { expected, actual } => {
                write!(f, "expected {expected} coordinates, got {actual}")
            }
            Self::NonFiniteCoordinate { atom } => {
                write!(f, "atom {atom} has a non-finite coordinate")
            }
            Self::UnsupportedBond { bond } => write!(
                f,
                "bond {bond} has an unsupported order for exact self-matching"
            ),
            Self::InvalidSearchLimit => write!(f, "torsion search limits are invalid"),
            Self::InvalidMotifAtom { atom } => write!(f, "motif atom {atom} is out of range"),
            Self::DuplicateMotifAtom => write!(f, "motif atoms must be distinct"),
            Self::DisconnectedMotif => write!(f, "consecutive motif atoms must be bonded"),
            Self::ConformerCoordinateCount {
                conformer,
                expected,
                actual,
            } => write!(
                f,
                "conformer {conformer} has {actual} coordinates, expected {expected}"
            ),
            Self::NonFiniteConformerCoordinate { conformer, atom } => {
                write!(f, "conformer {conformer} atom {atom} is non-finite")
            }
        }
    }
}
impl std::error::Error for TorsionDiagnosticError {}

fn validate_histogram(histogram: &TorsionHistogram) -> Result<u64, TorsionDiagnosticError> {
    if histogram.bin_counts.is_empty() || histogram.n_bins() > MAX_HISTOGRAM_BINS {
        return Err(TorsionDiagnosticError::InvalidBinCount);
    }
    let total = histogram.n_observations_u64();
    if total == 0 {
        return Err(TorsionDiagnosticError::EmptyHistogram);
    }
    Ok(total)
}

/// Build a circular histogram while rejecting invalid angles and allocation
/// sizes. Finite values are wrapped into `[-180, 180)`.
///
/// ```
/// use chematic_3d::torsion_motif::checked::{histogram_checked, histogram_summary_checked};
/// let hist = histogram_checked(&[179.0, -179.0], 36).unwrap();
/// let summary = histogram_summary_checked(&hist).unwrap();
/// assert_eq!(summary.observations, 2);
/// assert!(summary.circular_mean_deg.unwrap().abs() > 170.0);
/// ```
pub fn histogram_checked(
    angles: &[f64],
    bins: usize,
) -> Result<TorsionHistogram, TorsionDiagnosticError> {
    if bins == 0 || bins > MAX_HISTOGRAM_BINS {
        return Err(TorsionDiagnosticError::InvalidBinCount);
    }
    let mut counts = vec![0u32; bins];
    let width = 360.0 / bins as f64;
    for (index, &angle) in angles.iter().enumerate() {
        if !angle.is_finite() {
            return Err(TorsionDiagnosticError::NonFiniteAngle { index });
        }
        let bin = (((wrap_deg(angle) + 180.0) / width) as usize).min(bins - 1);
        counts[bin] = counts[bin]
            .checked_add(1)
            .ok_or(TorsionDiagnosticError::BinCountOverflow { index })?;
    }
    Ok(TorsionHistogram { bin_counts: counts })
}

/// Interpretable summary of an observed histogram. A near-zero resultant has
/// no stable circular mean; the tolerance is relative to observation count.
#[derive(Debug, Clone, PartialEq)]
pub struct HistogramSummary {
    pub observations: u64,
    pub occupied_bins: usize,
    pub probabilities: Vec<f64>,
    pub circular_mean_deg: Option<f64>,
    pub mean_resultant_length: f64,
}

pub fn histogram_summary_checked(
    histogram: &TorsionHistogram,
) -> Result<HistogramSummary, TorsionDiagnosticError> {
    let total = validate_histogram(histogram)?;
    let (sin, cos) = histogram.resultant_vector();
    let resultant = sin.hypot(cos) / total as f64;
    if !resultant.is_finite() {
        return Err(TorsionDiagnosticError::NumericOverflow);
    }
    let mean = (resultant > 1e-12).then(|| sin.atan2(cos).to_degrees());
    Ok(HistogramSummary {
        observations: total,
        occupied_bins: histogram
            .bin_counts
            .iter()
            .filter(|&&count| count != 0)
            .count(),
        probabilities: histogram
            .bin_counts
            .iter()
            .map(|&count| count as f64 / total as f64)
            .collect(),
        circular_mean_deg: mean,
        mean_resultant_length: resultant.clamp(0.0, 1.0),
    })
}

/// Fit an observed histogram with explicit limits on bins, components,
/// iterations and their product. Requires at least one iteration.
pub fn fit_checked(
    histogram: &TorsionHistogram,
    components: usize,
    iterations: usize,
) -> Result<TorsionProfileFit, TorsionDiagnosticError> {
    validate_histogram(histogram)?;
    if components == 0 || components > MAX_COMPONENTS || components > histogram.n_bins() {
        return Err(TorsionDiagnosticError::InvalidComponentCount);
    }
    if iterations == 0 || iterations > MAX_FIT_ITERATIONS {
        return Err(TorsionDiagnosticError::InvalidIterationCount);
    }
    let work = histogram
        .n_bins()
        .checked_mul(components)
        .and_then(|v| v.checked_mul(iterations))
        .ok_or(TorsionDiagnosticError::FitWorkLimit)?;
    if work > MAX_FIT_WORK {
        return Err(TorsionDiagnosticError::FitWorkLimit);
    }
    let fit = fit_von_mises_mixture(histogram, components, iterations);
    normalized_fit(&fit)
}

/// Validate a fit and normalize its nonnegative component weights. Input
/// angles are wrapped before trigonometry; kappa is bounded to avoid overflow.
pub fn normalized_fit(
    fit: &TorsionProfileFit,
) -> Result<TorsionProfileFit, TorsionDiagnosticError> {
    if fit.components.is_empty() {
        return Err(TorsionDiagnosticError::EmptyFit);
    }
    if fit.components.len() > MAX_COMPONENTS {
        return Err(TorsionDiagnosticError::InvalidComponentCount);
    }
    for (index, c) in fit.components.iter().enumerate() {
        if !c.weight.is_finite()
            || c.weight < 0.0
            || !c.mu_deg.is_finite()
            || !c.kappa.is_finite()
            || !(0.0..=MAX_KAPPA).contains(&c.kappa)
        {
            return Err(TorsionDiagnosticError::InvalidComponent { index });
        }
    }
    let scale = fit.components.iter().map(|c| c.weight).fold(0.0, f64::max);
    if scale == 0.0 {
        return Err(TorsionDiagnosticError::ZeroTotalWeight);
    }
    let total: f64 = fit.components.iter().map(|c| c.weight / scale).sum();
    if !total.is_finite() || total <= 0.0 {
        return Err(TorsionDiagnosticError::NumericOverflow);
    }
    if fit
        .components
        .iter()
        .any(|c| c.weight > 0.0 && (c.weight / scale) / total == 0.0)
    {
        return Err(TorsionDiagnosticError::NumericOverflow);
    }
    let components = fit
        .components
        .iter()
        .map(|c| VonMisesComponent {
            weight: (c.weight / scale) / total,
            mu_deg: wrap_deg(c.mu_deg),
            kappa: c.kappa,
        })
        .collect();
    Ok(TorsionProfileFit { components })
}

/// Normalized profile density per radian at a finite angle in degrees.
pub fn density_checked(
    fit: &TorsionProfileFit,
    theta_deg: f64,
) -> Result<f64, TorsionDiagnosticError> {
    if !theta_deg.is_finite() {
        return Err(TorsionDiagnosticError::NonFiniteAngle { index: 0 });
    }
    let value = normalized_fit(fit)?.density_deg(wrap_deg(theta_deg));
    if value.is_finite() && value >= 0.0 {
        Ok(value)
    } else {
        Err(TorsionDiagnosticError::NumericOverflow)
    }
}

/// Discretize a validated profile into normalized probabilities.
pub fn probabilities_checked(
    fit: &TorsionProfileFit,
    bins: usize,
) -> Result<Vec<f64>, TorsionDiagnosticError> {
    if bins == 0 || bins > MAX_HISTOGRAM_BINS {
        return Err(TorsionDiagnosticError::InvalidBinCount);
    }
    let values = normalized_fit(fit)?.probabilities(bins);
    let sum: f64 = values.iter().sum();
    if !sum.is_finite() || sum <= 0.0 || values.iter().any(|v| !v.is_finite() || *v < 0.0) {
        return Err(TorsionDiagnosticError::NumericOverflow);
    }
    Ok(values)
}

/// Jensen-Shannon divergence in nats between observed histograms with the
/// same bin boundaries. Both must contain observations.
pub fn histogram_distance_checked(
    a: &TorsionHistogram,
    b: &TorsionHistogram,
) -> Result<f64, TorsionDiagnosticError> {
    let left = histogram_summary_checked(a)?;
    let right = histogram_summary_checked(b)?;
    if a.n_bins() != b.n_bins() {
        return Err(TorsionDiagnosticError::IncompatibleHistograms);
    }
    let value = jensen_shannon_divergence(&left.probabilities, &right.probabilities);
    if value.is_finite() {
        Ok(value.max(0.0))
    } else {
        Err(TorsionDiagnosticError::NumericOverflow)
    }
}

/// Jensen-Shannon divergence in nats over the existing 360-bin profile grid.
pub fn profile_distance_checked(
    a: &TorsionProfileFit,
    b: &TorsionProfileFit,
) -> Result<f64, TorsionDiagnosticError> {
    let p = probabilities_checked(a, 360)?;
    let q = probabilities_checked(b, 360)?;
    let value = jensen_shannon_divergence(&p, &q);
    if value.is_finite() {
        Ok(value.max(0.0))
    } else {
        Err(TorsionDiagnosticError::NumericOverflow)
    }
}

/// Result of a bounded fixed-molecule self-mapping search. `distance=None`
/// means no pair of defined torsions was found, not that the distance is zero.
#[derive(Debug, Clone, PartialEq)]
pub struct CheckedTorsionDistance {
    pub distance: Option<f64>,
    pub mappings_examined: usize,
    /// False when the search hit the visit budget or may have hit the match cap.
    pub exhaustive: bool,
}

/// Compare torsions with finite coordinates and bounded topology self-matching.
///
/// The mapping preserves element/wildcard, isotope, charge, aromaticity,
/// explicit hydrogen-count annotations and ordinary bond order. It does not
/// enforce atom chirality, bond stereo, or wildcard labels. A non-exhaustive
/// value is only an upper bound on the minimum. Degenerate angles are omitted;
/// when none remain, `distance` is `None` even if the search was exhaustive.
pub fn torsion_distance_checked(
    mol: &chematic_core::Molecule,
    a: &chematic_core::Coords3D,
    b: &chematic_core::Coords3D,
    max_matches: usize,
    max_visits: u64,
) -> Result<CheckedTorsionDistance, TorsionDiagnosticError> {
    use chematic_core::{AtomIdx, BondOrder};
    use chematic_smarts::{MatchConfig, find_matches_with_rings_and_config_checked};
    if mol.atom_count() > 512 || mol.bond_count() > 4096 {
        return Err(TorsionDiagnosticError::MoleculeLimit);
    }
    if max_matches == 0 || max_matches > 10_000 || max_visits == 0 || max_visits > 10_000_000 {
        return Err(TorsionDiagnosticError::InvalidSearchLimit);
    }
    for coords in [a, b] {
        if coords.atom_count() != mol.atom_count() {
            return Err(TorsionDiagnosticError::CoordinateCount {
                expected: mol.atom_count(),
                actual: coords.atom_count(),
            });
        }
        for (atom, point) in coords.points.iter().enumerate() {
            if !point.is_finite() {
                return Err(TorsionDiagnosticError::NonFiniteCoordinate { atom });
            }
        }
    }
    for (idx, bond) in mol.bonds() {
        if !matches!(
            bond.order,
            BondOrder::Single
                | BondOrder::Up
                | BondOrder::Down
                | BondOrder::Double
                | BondOrder::Triple
                | BondOrder::Aromatic
        ) {
            return Err(TorsionDiagnosticError::UnsupportedBond { bond: idx.0 });
        }
    }
    let motifs = super::extract_torsion_motifs(mol, a);
    if motifs.is_empty() {
        return Ok(CheckedTorsionDistance {
            distance: None,
            mappings_examined: 0,
            exhaustive: true,
        });
    }
    let query = super::molecule_self_query(mol);
    let rings = chematic_perception::find_sssr(mol);
    let config = MatchConfig {
        uniquify: false,
        max_matches: Some(max_matches),
        max_visit_budget: Some(max_visits),
        ..Default::default()
    };
    let (matches, exhausted) =
        find_matches_with_rings_and_config_checked(&query, mol, &rings, &config);
    let exhaustive = !exhausted && matches.len() < max_matches;
    let mut best: Option<f64> = None;
    for mapping in &matches {
        if mol.atoms().any(|(idx, atom)| {
            atom.hydrogen_count != mol.atom(mapping[&(idx.0 as usize)]).hydrogen_count
        }) {
            continue;
        }
        let mut total = 0.0;
        let mut count = 0usize;
        for motif in &motifs {
            let [i, j, k, l] = motif.atoms;
            let Some(left) = super::get_dihedral_deg(a, i, j, k, l).filter(|v| v.is_finite())
            else {
                continue;
            };
            let lookup = |idx: AtomIdx| mapping[&(idx.0 as usize)];
            let Some(right) =
                super::get_dihedral_deg(b, lookup(i), lookup(j), lookup(k), lookup(l))
                    .filter(|v| v.is_finite())
            else {
                continue;
            };
            total += super::circular_angle_difference_deg(left, right);
            count += 1;
        }
        if count != 0 {
            let value = (total / count as f64 / 180.0).min(1.0);
            best = Some(best.map_or(value, |previous| previous.min(value)));
        }
    }
    Ok(CheckedTorsionDistance {
        distance: best,
        mappings_examined: matches.len(),
        exhaustive,
    })
}

/// Torsion observations with the original conformer indices retained.
#[derive(Debug, Clone, PartialEq)]
pub struct CheckedTorsionAngles {
    pub conformer_indices: Vec<usize>,
    pub angles_deg: Vec<f64>,
    /// Conformers with a degenerate or numerically undefined dihedral.
    pub undefined_indices: Vec<usize>,
}

/// Measure a bonded four-atom motif in an ensemble without dropping the
/// identity of undefined conformers. Coordinates outside the selected four
/// atoms are not inspected; mutated conformers with mismatched lengths fail.
pub fn motif_angles_checked(
    ensemble: &super::ConformerEnsemble,
    motif: &super::TorsionMotif,
) -> Result<CheckedTorsionAngles, TorsionDiagnosticError> {
    let mol = ensemble.mol();
    let atoms = motif.atoms;
    for (i, atom) in atoms.iter().enumerate() {
        if atom.0 as usize >= mol.atom_count() {
            return Err(TorsionDiagnosticError::InvalidMotifAtom { atom: atom.0 });
        }
        if atoms[..i].contains(atom) {
            return Err(TorsionDiagnosticError::DuplicateMotifAtom);
        }
    }
    if atoms
        .windows(2)
        .any(|pair| mol.bond_between(pair[0], pair[1]).is_none())
    {
        return Err(TorsionDiagnosticError::DisconnectedMotif);
    }
    let mut result = CheckedTorsionAngles {
        conformer_indices: Vec::new(),
        angles_deg: Vec::new(),
        undefined_indices: Vec::new(),
    };
    for conformer in 0..ensemble.conformer_count() {
        let coords = ensemble
            .get_conformer(conformer)
            .expect("valid ensemble index");
        if coords.atom_count() != mol.atom_count() {
            return Err(TorsionDiagnosticError::ConformerCoordinateCount {
                conformer,
                expected: mol.atom_count(),
                actual: coords.atom_count(),
            });
        }
        for atom in atoms {
            if !coords.get(atom).is_finite() {
                return Err(TorsionDiagnosticError::NonFiniteConformerCoordinate {
                    conformer,
                    atom: atom.0 as usize,
                });
            }
        }
        match super::get_dihedral_deg(coords, atoms[0], atoms[1], atoms[2], atoms[3])
            .filter(|v| v.is_finite())
        {
            Some(angle) => {
                result.conformer_indices.push(conformer);
                result.angles_deg.push(angle);
            }
            None => result.undefined_indices.push(conformer),
        }
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_core::{AtomIdx, BondIdx, BondOrder, Coords3D, Point3};
    use chematic_smarts::{MatchConfig, find_matches_with_config};
    use chematic_smiles::parse;

    fn component(weight: f64, mu_deg: f64, kappa: f64) -> VonMisesComponent {
        VonMisesComponent {
            weight,
            mu_deg,
            kappa,
        }
    }
    fn fit(c: Vec<VonMisesComponent>) -> TorsionProfileFit {
        TorsionProfileFit { components: c }
    }
    fn points() -> Coords3D {
        Coords3D {
            points: vec![
                Point3::new(0., 1., 0.),
                Point3::new(0., 0., 0.),
                Point3::new(1., 0., 0.),
                Point3::new(1., 0., 1.),
            ],
        }
    }

    #[test]
    fn wrapped_angles_and_nonfinite_input_are_distinguished() {
        let hist = histogram_checked(&[-180., 180., 540., -540., 0.], 4).unwrap();
        assert_eq!(hist.bin_counts, [4, 0, 1, 0]);
        for (index, x) in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY]
            .into_iter()
            .enumerate()
        {
            assert_eq!(
                histogram_checked(&[0., x], 4).unwrap_err(),
                TorsionDiagnosticError::NonFiniteAngle { index: 1 },
                "{index}"
            );
        }
    }

    #[test]
    fn invalid_bin_limits_and_empty_histograms_are_errors() {
        for bins in [0, MAX_HISTOGRAM_BINS + 1] {
            assert_eq!(
                histogram_checked(&[], bins).unwrap_err(),
                TorsionDiagnosticError::InvalidBinCount
            );
        }
        let hist = histogram_checked(&[], 4).unwrap();
        assert_eq!(
            histogram_summary_checked(&hist).unwrap_err(),
            TorsionDiagnosticError::EmptyHistogram
        );
    }

    #[test]
    fn exact_large_counts_do_not_wrap_or_corrupt_probabilities() {
        let hist = TorsionHistogram {
            bin_counts: vec![u32::MAX, u32::MAX],
        };
        assert_eq!(hist.n_observations(), u32::MAX);
        assert_eq!(hist.n_observations_u64(), u64::from(u32::MAX) * 2);
        assert_eq!(hist.probabilities(), vec![0.5, 0.5]);
        let summary = histogram_summary_checked(&hist).unwrap();
        assert_eq!(summary.observations, u64::from(u32::MAX) * 2);
        assert!(summary.circular_mean_deg.is_none());
        let motif = super::super::TorsionMotif {
            atoms: [AtomIdx(0), AtomIdx(1), AtomIdx(2), AtomIdx(3)],
            elements: ["C"; 4],
            aromatic: [false; 4],
        };
        let text = super::super::torsion_profile_to_json(
            &motif,
            super::super::TorsionEnvironment::Vacuum,
            &hist,
            &fit(vec![]),
        );
        let json: serde_json::Value = serde_json::from_str(&text).unwrap();
        assert_eq!(
            json["histogram"]["n_observations"].as_u64(),
            Some(u64::from(u32::MAX) * 2)
        );
    }

    #[test]
    fn legacy_histogram_skips_nonfinite_angles() {
        let hist = TorsionHistogram::from_angles_deg(&[f64::NAN, f64::INFINITY, 0.], 4);
        assert_eq!(hist.n_observations(), 1);
        assert_eq!(hist.bin_counts, vec![0, 0, 1, 0]);
    }

    #[test]
    fn summary_counts_occupied_bins_and_reports_mean_direction() {
        let hist = histogram_checked(&[5., 5., 95.], 4).unwrap();
        let s = histogram_summary_checked(&hist).unwrap();
        assert_eq!(s.observations, 3);
        assert_eq!(s.occupied_bins, 2);
        assert!((s.probabilities.iter().sum::<f64>() - 1.).abs() < 1e-12);
        assert!(s.circular_mean_deg.is_some());
        assert!((0.0..=1.0).contains(&s.mean_resultant_length));
    }

    #[test]
    fn histogram_js_handles_identical_disjoint_and_mismatched_bins() {
        let a = TorsionHistogram {
            bin_counts: vec![1, 0],
        };
        let b = TorsionHistogram {
            bin_counts: vec![0, 1],
        };
        assert_eq!(histogram_distance_checked(&a, &a).unwrap(), 0.0);
        assert!((histogram_distance_checked(&a, &b).unwrap() - 2f64.ln()).abs() < 1e-12);
        let c = TorsionHistogram {
            bin_counts: vec![1, 0, 0],
        };
        assert_eq!(
            histogram_distance_checked(&a, &c).unwrap_err(),
            TorsionDiagnosticError::IncompatibleHistograms
        );
    }

    #[test]
    fn fit_limits_prevent_invalid_and_unbounded_work() {
        let hist = histogram_checked(&[0., 90.], 4).unwrap();
        for n in [0, 5, MAX_COMPONENTS + 1] {
            assert_eq!(
                fit_checked(&hist, n, 1).unwrap_err(),
                TorsionDiagnosticError::InvalidComponentCount
            );
        }
        for n in [0, MAX_FIT_ITERATIONS + 1] {
            assert_eq!(
                fit_checked(&hist, 1, n).unwrap_err(),
                TorsionDiagnosticError::InvalidIterationCount
            );
        }
        let large = histogram_checked(&[0.], MAX_HISTOGRAM_BINS).unwrap();
        assert_eq!(
            fit_checked(&large, MAX_COMPONENTS, 100).unwrap_err(),
            TorsionDiagnosticError::FitWorkLimit
        );
        assert_eq!(fit_checked(&hist, 2, 5).unwrap().components.len(), 2);
    }

    #[test]
    fn normalized_fit_validates_weights_angles_and_concentration() {
        assert_eq!(
            normalized_fit(&fit(vec![])).unwrap_err(),
            TorsionDiagnosticError::EmptyFit
        );
        assert_eq!(
            normalized_fit(&fit(vec![component(0., 0., 1.)])).unwrap_err(),
            TorsionDiagnosticError::ZeroTotalWeight
        );
        for c in [
            component(-1., 0., 1.),
            component(f64::NAN, 0., 1.),
            component(1., f64::INFINITY, 1.),
            component(1., 0., -1.),
            component(1., 0., 701.),
        ] {
            assert_eq!(
                normalized_fit(&fit(vec![c])).unwrap_err(),
                TorsionDiagnosticError::InvalidComponent { index: 0 }
            );
        }
        assert_eq!(
            normalized_fit(&fit(vec![
                component(f64::MIN_POSITIVE, 0., 1.),
                component(f64::MAX, 0., 1.)
            ]))
            .unwrap_err(),
            TorsionDiagnosticError::NumericOverflow
        );
        let normalized =
            normalized_fit(&fit(vec![component(2., 540., 1.), component(6., 0., 0.)])).unwrap();
        assert_eq!(normalized.components[0].weight, 0.25);
        assert_eq!(normalized.components[0].mu_deg, -180.);
    }

    #[test]
    fn density_and_probabilities_require_finite_angles_and_valid_bins() {
        let model = fit(vec![component(1., 0., 0.)]);
        assert!(
            (density_checked(&model, 1e300).unwrap() - 1. / (2. * std::f64::consts::PI)).abs()
                < 1e-12
        );
        assert_eq!(
            density_checked(&model, f64::NAN).unwrap_err(),
            TorsionDiagnosticError::NonFiniteAngle { index: 0 }
        );
        for bins in [0, MAX_HISTOGRAM_BINS + 1] {
            assert_eq!(
                probabilities_checked(&model, bins).unwrap_err(),
                TorsionDiagnosticError::InvalidBinCount
            );
        }
        let p = probabilities_checked(&model, 8).unwrap();
        assert!((p.iter().sum::<f64>() - 1.).abs() < 1e-12);
        assert!(p.iter().all(|&v| (v - 0.125).abs() < 1e-12));
    }

    #[test]
    fn profile_distance_is_symmetric_and_rejects_empty_fit() {
        let a = fit(vec![component(1., 0., 10.)]);
        let b = fit(vec![component(1., 90., 10.)]);
        assert_eq!(profile_distance_checked(&a, &a).unwrap(), 0.0);
        let ab = profile_distance_checked(&a, &b).unwrap();
        assert!(ab > 0.0 && ab <= 2f64.ln());
        assert!((ab - profile_distance_checked(&b, &a).unwrap()).abs() < 1e-12);
        assert_eq!(
            profile_distance_checked(&a, &fit(vec![])).unwrap_err(),
            TorsionDiagnosticError::EmptyFit
        );
    }

    #[test]
    fn self_mapping_preserves_isotope_and_wildcard_identity() {
        let mol = parse("[13CH3]CC[12CH3]").unwrap();
        let query = super::super::molecule_self_query(&mol);
        let mappings = find_matches_with_config(
            &query,
            &mol,
            &MatchConfig {
                uniquify: false,
                ..Default::default()
            },
        );
        assert_eq!(mappings.len(), 1);
        assert_eq!(mappings[0][&0], AtomIdx(0));
        let wildcard = parse("*CCC").unwrap();
        let query = super::super::molecule_self_query(&wildcard);
        let mappings = find_matches_with_config(
            &query,
            &wildcard,
            &MatchConfig {
                uniquify: false,
                ..Default::default()
            },
        );
        assert!(!mappings.is_empty());
        assert!(mappings.iter().all(|m| m[&0] == AtomIdx(0)));
    }

    #[test]
    fn bounded_torsion_distance_reports_truncation_and_degeneracy() {
        let mol = parse("CCCC").unwrap();
        let p = points();
        let capped = torsion_distance_checked(&mol, &p, &p, 1, 10_000).unwrap();
        assert_eq!(capped.mappings_examined, 1);
        assert!(!capped.exhaustive);
        let full = torsion_distance_checked(&mol, &p, &p, 100, 100_000).unwrap();
        assert!(full.exhaustive);
        assert!(full.distance.unwrap().abs() < 1e-12);
        let flat = Coords3D::new_zeroed(4);
        assert_eq!(
            torsion_distance_checked(&mol, &p, &flat, 100, 100_000)
                .unwrap()
                .distance,
            None
        );
    }

    #[test]
    fn bounded_search_rejects_bad_limits_coordinates_and_bonds() {
        let mut mol = parse("CCCC").unwrap();
        let p = points();
        assert_eq!(
            torsion_distance_checked(&mol, &p, &p, 0, 100).unwrap_err(),
            TorsionDiagnosticError::InvalidSearchLimit
        );
        assert_eq!(
            torsion_distance_checked(&mol, &p, &Coords3D::default(), 10, 100).unwrap_err(),
            TorsionDiagnosticError::CoordinateCount {
                expected: 4,
                actual: 0
            }
        );
        let mut bad = points();
        bad.points[2].z = f64::NAN;
        assert_eq!(
            torsion_distance_checked(&mol, &p, &bad, 10, 100).unwrap_err(),
            TorsionDiagnosticError::NonFiniteCoordinate { atom: 2 }
        );
        mol.set_bond_order(BondIdx(1), BondOrder::QueryAny);
        assert_eq!(
            torsion_distance_checked(&mol, &p, &p, 10, 100).unwrap_err(),
            TorsionDiagnosticError::UnsupportedBond { bond: 1 }
        );
    }

    #[test]
    fn motif_observations_retain_defined_and_undefined_conformer_indices() {
        let mol = parse("CCCC").unwrap();
        let p = points();
        let motif = super::super::extract_torsion_motifs(&mol, &p).remove(0);
        let mut ensemble = super::super::ConformerEnsemble::new(mol);
        ensemble.add_conformer(p).unwrap();
        ensemble.add_conformer(Coords3D::new_zeroed(4)).unwrap();
        let result = motif_angles_checked(&ensemble, &motif).unwrap();
        assert_eq!(result.conformer_indices, [0]);
        assert_eq!(result.angles_deg.len(), 1);
        assert_eq!(result.undefined_indices, [1]);
        ensemble.get_conformer_mut(1).unwrap().points[2].x = f64::NAN;
        assert_eq!(
            motif_angles_checked(&ensemble, &motif).unwrap_err(),
            TorsionDiagnosticError::NonFiniteConformerCoordinate {
                conformer: 1,
                atom: 2
            }
        );
        ensemble.get_conformer_mut(1).unwrap().points.pop();
        assert_eq!(
            motif_angles_checked(&ensemble, &motif).unwrap_err(),
            TorsionDiagnosticError::ConformerCoordinateCount {
                conformer: 1,
                expected: 4,
                actual: 3
            }
        );
    }

    #[test]
    fn motif_validation_rejects_out_of_range_duplicate_and_disconnected_atoms() {
        let mol = parse("CCCC").unwrap();
        let mut motif = super::super::extract_torsion_motifs(&mol, &points()).remove(0);
        let ensemble = super::super::ConformerEnsemble::new(mol);
        motif.atoms[0] = AtomIdx(99);
        assert_eq!(
            motif_angles_checked(&ensemble, &motif).unwrap_err(),
            TorsionDiagnosticError::InvalidMotifAtom { atom: 99 }
        );
        motif.atoms = [AtomIdx(0), AtomIdx(1), AtomIdx(1), AtomIdx(3)];
        assert_eq!(
            motif_angles_checked(&ensemble, &motif).unwrap_err(),
            TorsionDiagnosticError::DuplicateMotifAtom
        );
        motif.atoms = [AtomIdx(0), AtomIdx(1), AtomIdx(3), AtomIdx(2)];
        assert_eq!(
            motif_angles_checked(&ensemble, &motif).unwrap_err(),
            TorsionDiagnosticError::DisconnectedMotif
        );
    }
}
