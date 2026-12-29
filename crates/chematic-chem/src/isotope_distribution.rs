//! Isotope distribution (isotope envelope) calculation.
//!
//! [`isotope_distribution`] computes the theoretical mass spectrum of a
//! molecule by convolving each atom's natural isotope abundances.  The result
//! is a list of `(neutral_mass_da, relative_intensity)` pairs sorted by mass, normalised
//! so the most abundant peak has intensity 1.0.
//!
//! The `resolution` parameter merges peaks whose masses differ by less than
//! `resolution` Da — use `0.0` to keep every peak separate, `0.01` for
//! lower-resolution spectra, or `~0.001` for high-resolution instruments.

use chematic_core::{Element, Molecule, implicit_hcount};

// ---------------------------------------------------------------------------
// Convolution
// ---------------------------------------------------------------------------

/// Convolve two peak lists: `(mass, intensity)` pairs.
///
/// The resulting list has one entry for every combination of (m_a, m_b):
/// mass = m_a + m_b, intensity = i_a × i_b.
fn convolve(a: &[(f64, f64)], b: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let mut out = Vec::with_capacity(a.len() * b.len());
    for &(ma, ia) in a {
        for &(mb, ib) in b {
            out.push((ma + mb, ia * ib));
        }
    }
    out
}

/// Merge peaks whose masses differ by less than `resolution` Da, summing
/// their intensities.  The merged peak mass is the intensity-weighted centroid.
fn merge_peaks(mut peaks: Vec<(f64, f64)>, resolution: f64) -> Vec<(f64, f64)> {
    if peaks.is_empty() {
        return peaks;
    }
    crate::isotope_sort::sort_by_mass(&mut peaks);

    if resolution <= 0.0 {
        return peaks;
    }

    let mut merged: Vec<(f64, f64)> = Vec::new();
    let mut cur_mass = peaks[0].0;
    let mut cur_int = peaks[0].1;

    for &(m, i) in &peaks[1..] {
        if m - cur_mass < resolution {
            // Intensity-weighted centroid merge.
            cur_mass = (cur_mass * cur_int + m * i) / (cur_int + i);
            cur_int += i;
        } else {
            merged.push((cur_mass, cur_int));
            cur_mass = m;
            cur_int = i;
        }
    }
    merged.push((cur_mass, cur_int));
    merged
}

/// Normalise peak intensities so the most abundant peak has intensity 1.0.
fn normalise(mut peaks: Vec<(f64, f64)>) -> Vec<(f64, f64)> {
    let max_int = peaks.iter().map(|&(_, i)| i).fold(0.0_f64, f64::max);
    if max_int > 0.0 {
        for (_, i) in &mut peaks {
            *i /= max_int;
        }
    }
    peaks
}

// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------

/// Errors from the bounded isotope distribution calculation.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum IsotopeDistributionError {
    InvalidResolution,
    UnsupportedElement(Element),
    UnknownIsotope { element: Element, mass_number: u16 },
    PeakLimitExceeded { limit: usize },
}

/// Calculate a neutral isotope mass distribution using the available abundance table.
///
/// Unknown natural abundances and isotope labels are reported rather than
/// approximated. Atoms of each element are grouped into multinomial isotope
/// compositions. `max_peaks` bounds intermediate combinations before allocation.
/// Probabilities too small to represent in f64 are omitted.
/// Returned intensities are normalized to the highest peak. Masses are in Da,
/// without ionization or charge corrections.
pub fn isotope_distribution_checked(
    mol: &Molecule,
    resolution: f64,
    max_peaks: usize,
) -> Result<Vec<(f64, f64)>, IsotopeDistributionError> {
    isotope_distribution_checked_with_mass_lookup(
        mol,
        resolution,
        max_peaks,
        chematic_core::atomic_weight::isotope_mass,
    )
}

/// Calculate a bounded neutral isotope distribution using caller-selected masses.
///
/// `mass_lookup` returns a positive finite mass in u for each element and mass
/// number, or `None` when unavailable. It must be deterministic during one
/// calculation. Missing, non-finite or non-positive masses produce
/// `UnknownIsotope`; no fallback mass table is consulted. The lookup applies
/// to natural isotopes, explicitly labeled atoms, and implicit hydrogens.
/// Natural abundance fractions still come from the RDKit-compatible table.
/// Other limits and normalization are the same as [`isotope_distribution_checked`].
pub fn isotope_distribution_checked_with_mass_lookup(
    mol: &Molecule,
    resolution: f64,
    max_peaks: usize,
    mass_lookup: impl Fn(Element, u16) -> Option<f64>,
) -> Result<Vec<(f64, f64)>, IsotopeDistributionError> {
    isotope_distribution_checked_with_mass_lookups(
        mol,
        resolution,
        max_peaks,
        &mass_lookup,
        &mass_lookup,
    )
}

/// Calculate with separate mass lookups for natural and explicitly labeled atoms.
/// Both have the same validation and no-fallback contract as the single lookup API.
pub fn isotope_distribution_checked_with_mass_lookups(
    mol: &Molecule,
    resolution: f64,
    max_peaks: usize,
    natural_mass: impl Fn(Element, u16) -> Option<f64>,
    labeled_mass_lookup: impl Fn(Element, u16) -> Option<f64>,
) -> Result<Vec<(f64, f64)>, IsotopeDistributionError> {
    if !resolution.is_finite() || resolution < 0.0 {
        return Err(IsotopeDistributionError::InvalidResolution);
    }
    if max_peaks == 0 {
        return Err(IsotopeDistributionError::PeakLimitExceeded { limit: max_peaks });
    }
    let mut counts = [0usize; 119];
    let mut labeled_mass = 0.0;
    for (idx, atom) in mol.atoms() {
        if let Some(mass_number) = atom.isotope {
            labeled_mass += labeled_mass_lookup(atom.element, mass_number)
                .filter(|mass| mass.is_finite() && *mass > 0.0)
                .ok_or(IsotopeDistributionError::UnknownIsotope {
                    element: atom.element,
                    mass_number,
                })?;
        } else {
            counts[usize::from(atom.element.atomic_number())] += 1;
        }
        counts[1] += implicit_hcount(mol, idx) as usize;
    }
    let mut dist = vec![(labeled_mass, 1.0)];
    for (atomic_number, count) in counts.iter().copied().enumerate().skip(1) {
        if count == 0 {
            continue;
        }
        let element =
            Element::from_atomic_number(atomic_number as u8).expect("valid atomic number");
        let peaks =
            crate::isotope_grouped::element_peaks(element, count, max_peaks, &natural_mass)?;
        if dist
            .len()
            .checked_mul(peaks.len())
            .is_none_or(|n| n > max_peaks)
        {
            return Err(IsotopeDistributionError::PeakLimitExceeded { limit: max_peaks });
        }
        dist = convolve(&dist, &peaks);
        dist.retain(|&(_, intensity)| intensity > 0.0);
    }
    Ok(normalise(merge_peaks(dist, resolution)))
}

/// Calculate a neutral isotope distribution with a one-million peak limit.
///
/// For compatibility this function retains its vector return type. An empty
/// vector indicates missing isotope data, an invalid resolution, or a resource
/// limit. Use [`isotope_distribution_checked`] to inspect the specific error
/// or set a different limit. Values are neutral masses in Da and intensities
/// normalized to the strongest peak. Previously this function approximated
/// unlisted elements with their atomic number and isotope labels with integer
/// masses; it now uses the checked abundance and nuclide mass tables.
pub fn isotope_distribution(mol: &Molecule, resolution: f64) -> Vec<(f64, f64)> {
    isotope_distribution_checked(mol, resolution, 1_000_000).unwrap_or_default()
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smiles::parse;

    #[test]
    fn checked_large_alkane_groups_indistinguishable_atoms() {
        let mol = parse(&"C".repeat(50)).unwrap();
        let peaks = isotope_distribution_checked(&mol, 0.0, 10_000).unwrap();
        assert!(
            peaks.len() > 1_000 && peaks.len() <= 51 * 103,
            "{}",
            peaks.len()
        );
        assert!(
            peaks
                .iter()
                .all(|&(mass, intensity)| mass.is_finite() && intensity > 0.0)
        );
        assert!(matches!(
            isotope_distribution_checked(&mol, 0.0, 100),
            Err(IsotopeDistributionError::PeakLimitExceeded { .. })
        ));
    }

    #[test]
    fn checked_large_alkane_merged_distribution_remains_finite() {
        // C50H102 has isotope tails small enough for cross-element products
        // to underflow. The merge still needs finite masses and intensities.
        let mol = parse(&"C".repeat(50)).unwrap();
        let peaks = isotope_distribution_checked(&mol, 0.01, 10_000).unwrap();
        assert!(peaks.len() > 1);
        assert!(
            peaks
                .iter()
                .all(|&(m, p)| m.is_finite() && p.is_finite() && p > 0.0)
        );
        assert!(peaks.windows(2).all(|w| w[0].0 <= w[1].0));
        let dominant = peaks.iter().max_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
        let expected = 50.0 * chematic_core::atomic_weight::isotope_mass(Element::C, 12).unwrap()
            + 102.0 * chematic_core::atomic_weight::isotope_mass(Element::H, 1).unwrap();
        assert!((dominant.0 - expected).abs() < 0.01, "{dominant:?}");
        assert_eq!(dominant.1, 1.0);
    }

    #[test]
    fn checked_iron_distribution_uses_natural_isotopes() {
        let iron = parse("[Fe]").unwrap();
        let peaks = isotope_distribution_checked(&iron, 0.0, 100).unwrap();
        assert_eq!(peaks.len(), 4);
        assert!((peaks[1].0 - 55.9349375).abs() < 0.00001);
        assert_eq!(peaks[1].1, 1.0);
    }

    #[test]
    fn checked_distribution_accepts_evaluated_mass_source_without_fallback() {
        let nubase = |element, a| {
            chematic_nuclear_data::evaluated_mass(element, a).map(|mass| mass.atomic_mass_u())
        };
        let iron = parse("[Fe]").unwrap();
        let original = isotope_distribution_checked(&iron, 0.0, 100).unwrap();
        let evaluated =
            isotope_distribution_checked_with_mass_lookup(&iron, 0.0, 100, nubase).unwrap();
        assert_eq!(original.len(), 4);
        assert_eq!(evaluated.len(), 4);
        for (old, new) in original.iter().zip(&evaluated) {
            assert_eq!(old.1, new.1); // Same natural abundances, different masses.
        }
        assert!((evaluated[1].0 - 55.934_935_54).abs() < 1e-8);
        assert!((original[1].0 - evaluated[1].0).abs() > 1e-6);

        let labeled = parse("[52Ca]").unwrap();
        let peak =
            isotope_distribution_checked_with_mass_lookup(&labeled, 0.0, 100, nubase).unwrap()[0];
        assert!((peak.0 - 51.963_213_6).abs() < 2e-8);

        let methane = parse("[13CH4]").unwrap();
        let peaks =
            isotope_distribution_checked_with_mass_lookup(&methane, 0.0, 100, nubase).unwrap();
        let expected = nubase(Element::C, 13).unwrap() + 4.0 * nubase(Element::H, 1).unwrap();
        assert!((peaks[0].0 - expected).abs() < 1e-10);
        let no_hydrogen = |element, a| {
            (element != Element::H)
                .then(|| nubase(element, a))
                .flatten()
        };
        assert_eq!(
            isotope_distribution_checked_with_mass_lookup(&methane, 0.0, 100, no_hydrogen),
            Err(IsotopeDistributionError::UnknownIsotope {
                element: Element::H,
                mass_number: 1
            })
        );
        assert!(matches!(
            isotope_distribution_checked_with_mass_lookup(&labeled, 0.0, 100, |_, _| Some(
                f64::NAN
            )),
            Err(IsotopeDistributionError::UnknownIsotope { .. })
        ));
    }

    #[test]
    fn checked_distribution_rejects_missing_data_and_limits() {
        let iron = parse("[Tc]").unwrap();
        assert_eq!(
            isotope_distribution_checked(&iron, 0.0, 100),
            Err(IsotopeDistributionError::UnsupportedElement(Element::TC))
        );
        let labeled = parse("[13CH4]").unwrap();
        let peaks = isotope_distribution_checked(&labeled, 0.0, 100).unwrap();
        assert!((peaks[0].0 - (13.00335484 + 4.0 * 1.007825032)).abs() < 1e-6);
        assert!(matches!(
            isotope_distribution_checked(&labeled, 0.0, 1),
            Err(IsotopeDistributionError::PeakLimitExceeded { .. })
        ));
        assert_eq!(
            isotope_distribution_checked(&iron, f64::NAN, 100),
            Err(IsotopeDistributionError::InvalidResolution)
        );
    }

    #[test]
    fn legacy_api_uses_checked_data_and_returns_empty_for_errors() {
        let iron = parse("[Fe]").unwrap();
        let peaks = isotope_distribution(&iron, 0.0);
        assert_eq!(peaks.len(), 4);
        assert!((peaks[1].0 - 55.9349375).abs() < 1e-5);
        assert!(isotope_distribution(&parse("[Tc]").unwrap(), 0.0).is_empty());
        assert!(isotope_distribution(&iron, f64::NAN).is_empty());
    }

    /// Find the peak with the highest intensity.
    fn base_peak(dist: &[(f64, f64)]) -> (f64, f64) {
        dist.iter()
            .cloned()
            .max_by(|a, b| a.1.partial_cmp(&b.1).unwrap())
            .unwrap()
    }

    #[test]
    fn test_water_monoisotopic_dominant() {
        // H2O: monoisotopic peak at 18.010 Da should be the largest.
        let mol = parse("O").unwrap();
        let dist = isotope_distribution(&mol, 0.0);
        assert!(!dist.is_empty());
        let (mass, _) = base_peak(&dist);
        assert!(
            (mass - 18.0106).abs() < 0.01,
            "H2O base peak ≈ 18.011 Da, got {mass:.4}"
        );
    }

    #[test]
    fn test_chloromethane_two_major_peaks() {
        // CH3Cl: ³⁵Cl (75.76 %) and ³⁷Cl (24.24 %) give two peaks separated by 2 Da.
        let mol = parse("CCl").unwrap();
        let dist = isotope_distribution(&mol, 0.01);
        // At least two peaks with significant intensity.
        let significant: Vec<_> = dist.iter().filter(|&&(_, i)| i > 0.1).collect();
        assert!(
            significant.len() >= 2,
            "CH3Cl should show M and M+2 peaks from Cl isotopes"
        );
    }

    #[test]
    fn test_bromobenzene_roughly_equal_peaks() {
        // C6H5Br: ⁷⁹Br / ⁸¹Br ≈ 50:50.  M and M+2 peaks should be close.
        let mol = parse("c1ccccc1Br").unwrap();
        let dist = isotope_distribution(&mol, 0.01);
        let top2: Vec<_> = {
            let mut sorted = dist.clone();
            sorted.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());
            sorted.into_iter().take(2).collect()
        };
        assert_eq!(top2.len(), 2);
        let ratio = top2[0].1 / top2[1].1;
        assert!(
            ratio < 1.25,
            "Br isotopes should give near-equal peaks; ratio was {ratio:.3}"
        );
    }

    #[test]
    fn test_benzene_monoisotopic() {
        // C6H6: monoisotopic at 78.047 Da.
        let mol = parse("c1ccccc1").unwrap();
        let dist = isotope_distribution(&mol, 0.0);
        let (mass, _) = base_peak(&dist);
        assert!(
            (mass - 78.047).abs() < 0.01,
            "C6H6 M+ ≈ 78.047, got {mass:.4}"
        );
    }

    #[test]
    fn test_normalised_base_peak_is_one() {
        let mol = parse("CC(=O)O").unwrap(); // acetic acid
        let dist = isotope_distribution(&mol, 0.01);
        let max_int = dist.iter().map(|&(_, i)| i).fold(0.0_f64, f64::max);
        assert!(
            (max_int - 1.0).abs() < 1e-9,
            "base peak should be normalised to 1.0"
        );
    }

    #[test]
    fn test_resolution_merging() {
        let mol = parse("O").unwrap();
        let dist_fine = isotope_distribution(&mol, 0.0);
        let dist_coarse = isotope_distribution(&mol, 1.0);
        assert!(
            dist_coarse.len() <= dist_fine.len(),
            "coarser resolution should produce fewer or equal peaks"
        );
    }
}
