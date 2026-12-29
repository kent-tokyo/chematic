//! Resource-bounded, explicitly approximate neutral isotope distributions.
//!
//! Per-atom convolutions are merged into fixed mass bins and low-probability
//! bins are discarded within a caller-supplied cumulative budget. This is a
//! distinct contract from `isotope_distribution_checked`: repeated binning can
//! shift centroids and change peak assignments, even when nothing is discarded.

use crate::isotope_distribution::IsotopeDistributionError;
use chematic_core::{Element, Molecule, implicit_hcount};

/// Approximation and allocation/work limits. All limits are caller supplied.
#[derive(Debug, Clone, Copy)]
pub struct ApproximateIsotopeOptions {
    /// Fixed mass-bin width in daltons; must be positive and finite.
    pub bin_width_da: f64,
    /// Maximum cumulative probability discarded by pruning, from 0 inclusive
    /// to 1 exclusive. This budget does not cover floating-point roundoff or
    /// probabilities that underflow to zero.
    pub max_discarded_probability: f64,
    /// Maximum bins retained after each atomic convolution.
    pub max_peaks: usize,
    /// Maximum temporary atom-by-bin products in any one convolution.
    pub max_intermediate_peaks: usize,
    /// Maximum atom-by-bin products across the entire calculation.
    pub max_interactions: usize,
}

/// One approximate peak with a neutral mass in Da and intensity relative to
/// the largest retained peak (1.0). A peak's absolute retained probability is
/// also provided, relative to the normalized input isotope abundances.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ApproximateIsotopePeak {
    pub mass_da: f64,
    pub relative_intensity: f64,
    pub probability: f64,
}

/// Approximation metadata. Probability accounting is floating-point and is not
/// a certified error bound. Binning can alter peak assignments independently
/// of discarded probability. `mass_error_bound_da` is a conservative bound on
/// centroid displacement due to binning in exact arithmetic; floating-point
/// rounding is not included.
#[derive(Debug, Clone)]
pub struct ApproximateIsotopeDistribution {
    pub peaks: Vec<ApproximateIsotopePeak>,
    pub discarded_probability: f64,
    pub retained_probability: f64,
    pub mass_error_bound_da: f64,
    pub interactions: usize,
}

#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ApproximateIsotopeError {
    InvalidOptions,
    UnsupportedWildcard,
    Input(IsotopeDistributionError),
    ResourceLimit,
    MassBinOutOfRange,
    /// Enforcing `max_peaks` would exceed the remaining pruning budget.
    ToleranceExceeded {
        required: f64,
        remaining: f64,
    },
}

impl std::fmt::Display for ApproximateIsotopeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InvalidOptions => write!(f, "invalid isotope approximation options"),
            Self::UnsupportedWildcard => write!(f, "wildcard atoms have no isotope distribution"),
            Self::Input(error) => write!(f, "isotope data unavailable: {error:?}"),
            Self::ResourceLimit => write!(f, "isotope approximation resource limit exceeded"),
            Self::MassBinOutOfRange => write!(f, "mass bin index is outside the supported range"),
            Self::ToleranceExceeded {
                required,
                remaining,
            } => write!(
                f,
                "peak cap requires discarding probability {required}, exceeding remaining budget {remaining}"
            ),
        }
    }
}
impl std::error::Error for ApproximateIsotopeError {}

struct ApproximationState {
    options: ApproximateIsotopeOptions,
    distribution: Vec<(f64, f64)>,
    discarded: f64,
    interactions: usize,
    remaining_atoms: usize,
}

impl ApproximationState {
    fn step(&mut self, isotopes: &[(f64, f64)]) -> Result<(), ApproximateIsotopeError> {
        use ApproximateIsotopeError as Error;
        let products = self
            .distribution
            .len()
            .checked_mul(isotopes.len())
            .ok_or(Error::ResourceLimit)?;
        self.interactions = self
            .interactions
            .checked_add(products)
            .ok_or(Error::ResourceLimit)?;
        if products > self.options.max_intermediate_peaks
            || self.interactions > self.options.max_interactions
        {
            return Err(Error::ResourceLimit);
        }
        let mut bins = Vec::with_capacity(products);
        for &(mass, probability) in &self.distribution {
            for &(isotope_mass, fraction) in isotopes {
                let m = mass + isotope_mass;
                let p = probability * fraction;
                if p == 0.0 {
                    continue;
                }
                let bin = (m / self.options.bin_width_da).floor();
                // Integer keys remain exactly representable as f64 below 2^53.
                if !bin.is_finite() || !(0.0..9_007_199_254_740_992.0).contains(&bin) {
                    return Err(Error::MassBinOutOfRange);
                }
                bins.push((bin as u64, m, p));
            }
        }
        bins.sort_unstable_by_key(|&(key, _, _)| key);
        let mut merged: Vec<(u64, f64, f64)> = Vec::with_capacity(bins.len());
        for (key, mass, p) in bins {
            if let Some(last) = merged.last_mut().filter(|last| last.0 == key) {
                let sum = last.2 + p;
                last.1 += (mass - last.1) * (p / sum);
                last.2 = sum;
            } else {
                merged.push((key, mass, p));
            }
        }
        merged.sort_unstable_by(|a, b| a.2.total_cmp(&b.2).then(a.0.cmp(&b.0)));
        let remaining_budget = (self.options.max_discarded_probability - self.discarded).max(0.0);
        let reserved = remaining_budget / self.remaining_atoms as f64;
        let mandatory = merged.len().saturating_sub(self.options.max_peaks);
        let mut remove = 0usize;
        let mut removed_probability = 0.0;
        while remove + 1 < merged.len() {
            let next = removed_probability + merged[remove].2;
            let allowed = if remove < mandatory {
                remaining_budget
            } else {
                reserved
            };
            if next > allowed {
                break;
            }
            removed_probability = next;
            remove += 1;
        }
        if remove < mandatory {
            let required: f64 = merged[..mandatory].iter().map(|x| x.2).sum();
            return Err(Error::ToleranceExceeded {
                required,
                remaining: remaining_budget,
            });
        }
        self.discarded += removed_probability;
        self.distribution = merged
            .into_iter()
            .skip(remove)
            .map(|(_, m, p)| (m, p))
            .collect();
        self.remaining_atoms -= 1;
        Ok(())
    }
}

fn lookup_mass(
    lookup: &impl Fn(Element, u16) -> Option<f64>,
    element: Element,
    mass_number: u16,
) -> Result<f64, ApproximateIsotopeError> {
    lookup(element, mass_number)
        .filter(|mass| mass.is_finite() && *mass > 0.0)
        .ok_or(ApproximateIsotopeError::Input(
            IsotopeDistributionError::UnknownIsotope {
                element,
                mass_number,
            },
        ))
}

/// Approximate the neutral isotope distribution of `mol` with bounded work.
///
/// Input isotope fractions for each element are normalized to sum to one;
/// explicit isotope labels have probability one and use their exact tabulated
/// mass. Implicit hydrogens are included. Unknown isotope masses or natural
/// abundances are errors. At each atom, products are grouped by fixed absolute
/// mass bin, replacing each bin by its probability-weighted centroid. Bins are
/// pruned from least probable upwards within the specified cumulative budget.
/// If the peak cap cannot be met without exceeding the budget, the function
/// returns `ToleranceExceeded` instead of silently discarding more probability.
/// Intermediate products and total interactions are checked before allocation.
/// This function does not model ionization, charge, instrument response, or
/// experimental isotope compositions.
pub fn isotope_distribution_approximate(
    mol: &Molecule,
    options: ApproximateIsotopeOptions,
) -> Result<ApproximateIsotopeDistribution, ApproximateIsotopeError> {
    isotope_distribution_approximate_with_mass_lookup(
        mol,
        options,
        chematic_core::atomic_weight::isotope_mass,
    )
}

/// Approximate a neutral isotope distribution using explicit caller-selected masses.
///
/// The deterministic lookup supplies positive, finite masses in u. Missing or
/// invalid values return `UnknownIsotope` without fallback. Natural abundance
/// fractions and approximation limits are unchanged from the default API.
pub fn isotope_distribution_approximate_with_mass_lookup(
    mol: &Molecule,
    options: ApproximateIsotopeOptions,
    mass_lookup: impl Fn(Element, u16) -> Option<f64>,
) -> Result<ApproximateIsotopeDistribution, ApproximateIsotopeError> {
    isotope_distribution_approximate_with_mass_lookups(mol, options, &mass_lookup, &mass_lookup)
}

/// Approximate a distribution with separate natural and explicit-label masses.
/// Both lookups follow the validation contract of the single-lookup API.
pub fn isotope_distribution_approximate_with_mass_lookups(
    mol: &Molecule,
    options: ApproximateIsotopeOptions,
    natural_mass: impl Fn(Element, u16) -> Option<f64>,
    labeled_mass_lookup: impl Fn(Element, u16) -> Option<f64>,
) -> Result<ApproximateIsotopeDistribution, ApproximateIsotopeError> {
    use ApproximateIsotopeError as Error;
    validate_options(options)?;
    let mut counts = [0usize; 119];
    let mut labeled_mass = 0.0;
    for (idx, atom) in mol.atoms() {
        if atom.wildcard {
            return Err(Error::UnsupportedWildcard);
        }
        if let Some(a) = atom.isotope {
            labeled_mass += lookup_mass(&labeled_mass_lookup, atom.element, a)?;
        } else {
            let z = usize::from(atom.element.atomic_number());
            counts[z] = counts[z].checked_add(1).ok_or(Error::ResourceLimit)?;
        }
        counts[1] = counts[1]
            .checked_add(usize::from(implicit_hcount(mol, idx)))
            .ok_or(Error::ResourceLimit)?;
    }
    let total_atoms = counts
        .iter()
        .try_fold(0usize, |sum, &n| sum.checked_add(n))
        .ok_or(Error::ResourceLimit)?;
    let mut state = ApproximationState {
        options,
        distribution: vec![(labeled_mass, 1.0)],
        discarded: 0.0,
        interactions: 0,
        remaining_atoms: total_atoms,
    };
    for (z, &count) in counts.iter().enumerate().skip(1) {
        if count == 0 {
            continue;
        }
        let element = Element::from_atomic_number(z as u8).ok_or(Error::ResourceLimit)?;
        let abundances = chematic_core::atomic_weight::natural_isotope_abundances(element);
        if abundances.is_empty() {
            return Err(Error::Input(IsotopeDistributionError::UnsupportedElement(
                element,
            )));
        }
        let total: f64 = abundances.iter().map(|&(_, p)| p).sum();
        if !total.is_finite() || total <= 0.0 {
            return Err(Error::InvalidOptions);
        }
        let isotopes = abundances
            .iter()
            .map(|&(a, p)| {
                let mass = lookup_mass(&natural_mass, element, a)?;
                Ok((mass, p / total))
            })
            .collect::<Result<Vec<_>, Error>>()?;
        for _ in 0..count {
            state.step(&isotopes)?;
        }
    }
    let ApproximationState {
        mut distribution,
        discarded,
        interactions,
        ..
    } = state;
    distribution.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let retained_probability: f64 = distribution.iter().map(|p| p.1).sum();
    let max = distribution.iter().map(|p| p.1).fold(0.0_f64, f64::max);
    let peaks = distribution
        .into_iter()
        .map(|(mass_da, probability)| ApproximateIsotopePeak {
            mass_da,
            probability,
            relative_intensity: probability / max,
        })
        .collect();
    let mass_error_bound_da = total_atoms as f64 * options.bin_width_da;
    if !mass_error_bound_da.is_finite() {
        return Err(Error::InvalidOptions);
    }
    Ok(ApproximateIsotopeDistribution {
        peaks,
        discarded_probability: discarded,
        retained_probability,
        mass_error_bound_da,
        interactions,
    })
}

fn validate_options(options: ApproximateIsotopeOptions) -> Result<(), ApproximateIsotopeError> {
    if !options.bin_width_da.is_finite()
        || options.bin_width_da <= 0.0
        || !options.max_discarded_probability.is_finite()
        || !(0.0..1.0).contains(&options.max_discarded_probability)
        || options.max_peaks == 0
        || options.max_intermediate_peaks == 0
        || options.max_interactions == 0
    {
        return Err(ApproximateIsotopeError::InvalidOptions);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::isotope_distribution::isotope_distribution_checked;
    use chematic_smiles::parse;

    fn options() -> ApproximateIsotopeOptions {
        ApproximateIsotopeOptions {
            bin_width_da: 0.00001,
            max_discarded_probability: 0.0,
            max_peaks: 10_000,
            max_intermediate_peaks: 100_000,
            max_interactions: 1_000_000,
        }
    }

    #[test]
    fn natural_and_explicit_tantalum_use_distinct_nuclear_states() {
        let natural =
            |e, a| chematic_nuclear_data::natural_evaluated_mass(e, a).map(|m| m.atomic_mass_u());
        let ground = |e, a| chematic_nuclear_data::evaluated_mass(e, a).map(|m| m.atomic_mass_u());
        let mol = parse("[Ta]").unwrap();
        let exact =
            crate::isotope_distribution_checked_with_mass_lookups(&mol, 0.0, 100, natural, ground)
                .unwrap();
        let approx =
            isotope_distribution_approximate_with_mass_lookups(&mol, options(), natural, ground)
                .unwrap();
        let natural_180 = natural(Element::TA, 180).unwrap();
        let ground_180 = ground(Element::TA, 180).unwrap();
        assert!((exact[0].0 - natural_180).abs() < 1e-12);
        assert!((approx.peaks[0].mass_da - natural_180).abs() < 1e-12);
        let labeled = parse("[180Ta]").unwrap();
        let explicit = crate::isotope_distribution_checked_with_mass_lookups(
            &labeled, 0.0, 100, natural, ground,
        )
        .unwrap();
        let explicit_approx = isotope_distribution_approximate_with_mass_lookups(
            &labeled,
            options(),
            natural,
            ground,
        )
        .unwrap();
        assert!((explicit[0].0 - ground_180).abs() < 1e-12);
        assert!((explicit_approx.peaks[0].mass_da - ground_180).abs() < 1e-12);
        assert!(
            (natural_180 - ground_180 - 75.3 / chematic_nuclear_data::AME2020_KEV_PER_U).abs()
                < 1e-12
        );
    }

    #[test]
    fn water_matches_exact_when_no_probability_is_pruned() {
        let mol = parse("O").unwrap();
        let actual = isotope_distribution_approximate(&mol, options()).unwrap();
        let expected = isotope_distribution_checked(&mol, 0.0, 10_000).unwrap();
        assert_eq!(actual.peaks.len(), expected.len());
        for (a, (mass, intensity)) in actual.peaks.iter().zip(expected) {
            assert!((a.mass_da - mass).abs() < 1e-8);
            assert!((a.relative_intensity - intensity).abs() < 1e-10);
        }
        assert_eq!(actual.discarded_probability, 0.0);
        assert!((actual.retained_probability - 1.0).abs() < 1e-12);
        assert!((actual.mass_error_bound_da - 0.00003).abs() < 1e-12);
    }

    #[test]
    fn small_molecules_match_the_exact_unpruned_distribution() {
        for smiles in ["CCO", "CCl", "BrCl", "C=O", "N", "[13CH4]"] {
            let mol = parse(smiles).unwrap();
            let mut opt = options();
            opt.bin_width_da = 1e-7;
            let approx = isotope_distribution_approximate(&mol, opt).unwrap();
            let exact = isotope_distribution_checked(&mol, 0.0, 100_000).unwrap();
            assert_eq!(approx.peaks.len(), exact.len(), "{smiles}");
            for (a, b) in approx.peaks.iter().zip(exact) {
                assert!((a.mass_da - b.0).abs() < 1e-8, "{smiles}: {a:?} {b:?}");
                assert!(
                    (a.relative_intensity - b.1).abs() < 1e-10,
                    "{smiles}: {a:?} {b:?}"
                );
            }
        }
    }

    #[test]
    fn large_alkane_is_bounded_and_accounts_for_pruning() {
        let mol = parse(&"C".repeat(100)).unwrap();
        let opt = ApproximateIsotopeOptions {
            bin_width_da: 0.01,
            max_discarded_probability: 1e-6,
            max_peaks: 128,
            max_intermediate_peaks: 1024,
            max_interactions: 1_000_000,
        };
        assert!(isotope_distribution_checked(&mol, 0.01, 1000).is_err());
        let out = isotope_distribution_approximate(&mol, opt).unwrap();
        assert!(out.peaks.len() <= opt.max_peaks);
        assert!(out.discarded_probability > 0.0 && out.discarded_probability <= 1e-6);
        assert!((out.retained_probability + out.discarded_probability - 1.0).abs() < 1e-11);
        assert!(
            out.peaks
                .iter()
                .all(|p| p.mass_da.is_finite() && p.probability > 0.0)
        );
        assert!(out.peaks.windows(2).all(|w| w[0].mass_da <= w[1].mass_da));
        assert!(out.interactions <= opt.max_interactions);
    }

    #[test]
    fn retained_and_discarded_probabilities_match_exact_small_molecule() {
        let mol = parse("ClBr").unwrap();
        let exact = isotope_distribution_checked(&mol, 0.0, 10_000).unwrap();
        let normalization: f64 = exact.iter().map(|p| p.1).sum();
        let opt = ApproximateIsotopeOptions {
            max_peaks: 2,
            max_discarded_probability: 0.4,
            ..options()
        };
        let actual = isotope_distribution_approximate(&mol, opt).unwrap();
        assert_eq!(actual.peaks.len(), 2);
        let mut retained = 0.0;
        for peak in &actual.peaks {
            let &(mass, intensity) = exact
                .iter()
                .min_by(|a, b| {
                    (a.0 - peak.mass_da)
                        .abs()
                        .total_cmp(&(b.0 - peak.mass_da).abs())
                })
                .unwrap();
            assert!((mass - peak.mass_da).abs() <= actual.mass_error_bound_da);
            let expected_probability = intensity / normalization;
            assert!((peak.probability - expected_probability).abs() < 1e-12);
            retained += expected_probability;
        }
        assert!((actual.retained_probability - retained).abs() < 1e-12);
        assert!((actual.discarded_probability - (1.0 - retained)).abs() < 1e-12);
        assert!(actual.discarded_probability <= opt.max_discarded_probability);
    }

    #[test]
    fn explicit_isotopes_and_missing_abundances_are_respected() {
        let mol = parse("[13CH4]").unwrap();
        let actual = isotope_distribution_approximate(&mol, options()).unwrap();
        let exact = isotope_distribution_checked(&mol, 0.0, 10_000).unwrap();
        assert_eq!(actual.peaks.len(), exact.len());
        for (a, b) in actual.peaks.iter().zip(exact) {
            assert!((a.mass_da - b.0).abs() < 1e-8);
            assert!((a.relative_intensity - b.1).abs() < 1e-10);
        }
        assert!(matches!(
            isotope_distribution_approximate(&parse("[Tc]").unwrap(), options()),
            Err(ApproximateIsotopeError::Input(
                IsotopeDistributionError::UnsupportedElement(_)
            ))
        ));
    }

    #[test]
    fn evaluated_masses_match_checked_distribution_and_preserve_limits() {
        let nubase = |element, a| {
            chematic_nuclear_data::evaluated_mass(element, a).map(|mass| mass.atomic_mass_u())
        };
        for smiles in ["[Fe]", "[52Ca]", "[13CH4]", "CCl"] {
            let mol = parse(smiles).unwrap();
            let opts = ApproximateIsotopeOptions {
                bin_width_da: 1e-7,
                ..options()
            };
            let approx =
                isotope_distribution_approximate_with_mass_lookup(&mol, opts, nubase).unwrap();
            let exact = crate::isotope_distribution::isotope_distribution_checked_with_mass_lookup(
                &mol, 0.0, 100_000, nubase,
            )
            .unwrap();
            assert_eq!(approx.peaks.len(), exact.len(), "{smiles}");
            for (a, b) in approx.peaks.iter().zip(exact) {
                assert!((a.mass_da - b.0).abs() < 1e-8, "{smiles}");
                assert!((a.relative_intensity - b.1).abs() < 1e-10, "{smiles}");
            }
            assert_eq!(approx.discarded_probability, 0.0);
        }
        let methane = parse("[13CH4]").unwrap();
        let no_hydrogen = |element, a| {
            (element != Element::H)
                .then(|| nubase(element, a))
                .flatten()
        };
        assert!(matches!(
            isotope_distribution_approximate_with_mass_lookup(&methane, options(), no_hydrogen),
            Err(ApproximateIsotopeError::Input(
                IsotopeDistributionError::UnknownIsotope {
                    element: Element::H,
                    ..
                }
            ))
        ));
        let cap = ApproximateIsotopeOptions {
            max_interactions: 1,
            ..options()
        };
        assert_eq!(
            isotope_distribution_approximate_with_mass_lookup(&methane, cap, nubase).unwrap_err(),
            ApproximateIsotopeError::ResourceLimit
        );
        assert!(matches!(
            isotope_distribution_approximate_with_mass_lookup(&methane, options(), |_, _| Some(
                f64::NAN
            )),
            Err(ApproximateIsotopeError::Input(
                IsotopeDistributionError::UnknownIsotope { .. }
            ))
        ));
    }

    #[test]
    fn cap_never_forces_pruning_beyond_budget() {
        let mol = parse("ClCl").unwrap();
        let opt = ApproximateIsotopeOptions {
            max_peaks: 1,
            ..options()
        };
        assert!(matches!(
            isotope_distribution_approximate(&mol, opt),
            Err(ApproximateIsotopeError::ToleranceExceeded { .. })
        ));
        let opt = ApproximateIsotopeOptions {
            max_interactions: 1,
            ..options()
        };
        assert_eq!(
            isotope_distribution_approximate(&mol, opt).unwrap_err(),
            ApproximateIsotopeError::ResourceLimit
        );
        let intermediate = ApproximateIsotopeOptions {
            max_intermediate_peaks: 1,
            ..options()
        };
        assert_eq!(
            isotope_distribution_approximate(&mol, intermediate).unwrap_err(),
            ApproximateIsotopeError::ResourceLimit
        );
        let too_fine = ApproximateIsotopeOptions {
            bin_width_da: 1e-18,
            ..options()
        };
        assert_eq!(
            isotope_distribution_approximate(&mol, too_fine).unwrap_err(),
            ApproximateIsotopeError::MassBinOutOfRange
        );
        let invalid = ApproximateIsotopeOptions {
            bin_width_da: 0.0,
            ..options()
        };
        assert_eq!(
            isotope_distribution_approximate(&mol, invalid).unwrap_err(),
            ApproximateIsotopeError::InvalidOptions
        );
        assert_eq!(
            isotope_distribution_approximate(&parse("*").unwrap(), options()).unwrap_err(),
            ApproximateIsotopeError::UnsupportedWildcard
        );
    }

    #[test]
    fn approximation_failures_explain_their_cause() {
        let mol = parse("ClCl").unwrap();
        let cases = [
            (
                ApproximateIsotopeOptions {
                    bin_width_da: 0.0,
                    ..options()
                },
                "invalid isotope approximation options",
            ),
            (
                ApproximateIsotopeOptions {
                    max_interactions: 1,
                    ..options()
                },
                "isotope approximation resource limit exceeded",
            ),
            (
                ApproximateIsotopeOptions {
                    bin_width_da: 1e-18,
                    ..options()
                },
                "mass bin index is outside the supported range",
            ),
        ];
        for (options, message) in cases {
            assert_eq!(
                isotope_distribution_approximate(&mol, options)
                    .unwrap_err()
                    .to_string(),
                message
            );
        }
        let wildcard =
            isotope_distribution_approximate(&parse("*").unwrap(), options()).unwrap_err();
        assert_eq!(
            wildcard.to_string(),
            "wildcard atoms have no isotope distribution"
        );
        let input =
            isotope_distribution_approximate(&parse("[Tc]").unwrap(), options()).unwrap_err();
        assert!(input.to_string().contains("isotope data unavailable"));
        let limited = isotope_distribution_approximate(
            &mol,
            ApproximateIsotopeOptions {
                max_peaks: 1,
                ..options()
            },
        )
        .unwrap_err();
        assert!(limited.to_string().contains("exceeding remaining budget"));
    }
}
