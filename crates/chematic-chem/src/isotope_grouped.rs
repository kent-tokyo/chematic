//! Group indistinguishable atoms before forming isotope distributions.
use crate::isotope_distribution::IsotopeDistributionError;
use chematic_core::Element;

/// Multinomial isotope compositions for one element, normalized to its most
/// probable composition to avoid underflow. Distinct atoms of the same element
/// are indistinguishable, so permutations have their binomial multiplicity.
pub(crate) fn element_peaks(
    element: Element,
    count: usize,
    limit: usize,
    mass_lookup: &impl Fn(Element, u16) -> Option<f64>,
) -> Result<Vec<(f64, f64)>, IsotopeDistributionError> {
    let abundances = chematic_core::atomic_weight::natural_isotope_abundances(element);
    if abundances.is_empty() {
        return Err(IsotopeDistributionError::UnsupportedElement(element));
    }
    let isotopes = abundances
        .iter()
        .map(|&(a, p)| {
            mass_lookup(element, a)
                .filter(|mass| mass.is_finite() && *mass > 0.0)
                .map(|mass| (mass, p.ln()))
                .ok_or(IsotopeDistributionError::UnknownIsotope {
                    element,
                    mass_number: a,
                })
        })
        .collect::<Result<Vec<_>, _>>()?;
    if isotopes.len() == 1 {
        return Ok(vec![(isotopes[0].0 * count as f64, 1.0)]);
    }
    // There are at least count + 1 distinct compositions for two isotopes.
    if count >= limit {
        return Err(IsotopeDistributionError::PeakLimitExceeded { limit });
    }
    let mut log_factorial = vec![0.0; count + 1];
    for i in 2..=count {
        log_factorial[i] = log_factorial[i - 1] + (i as f64).ln();
    }
    struct Enumeration<'a> {
        isotopes: &'a [(f64, f64)],
        factorial: &'a [f64],
        limit: usize,
        peaks: Vec<(f64, f64)>,
    }
    impl Enumeration<'_> {
        fn add(
            &mut self,
            index: usize,
            remaining: usize,
            mass: f64,
            log_probability: f64,
        ) -> Result<(), IsotopeDistributionError> {
            let (isotope_mass, log_abundance) = self.isotopes[index];
            if index + 1 == self.isotopes.len() {
                if self.peaks.len() == self.limit {
                    return Err(IsotopeDistributionError::PeakLimitExceeded { limit: self.limit });
                }
                let probability =
                    log_probability + remaining as f64 * log_abundance - self.factorial[remaining];
                self.peaks
                    .push((mass + remaining as f64 * isotope_mass, probability));
            } else {
                for n in 0..=remaining {
                    self.add(
                        index + 1,
                        remaining - n,
                        mass + n as f64 * isotope_mass,
                        log_probability + n as f64 * log_abundance - self.factorial[n],
                    )?;
                }
            }
            Ok(())
        }
    }
    let mut enumeration = Enumeration {
        isotopes: &isotopes,
        factorial: &log_factorial,
        limit,
        peaks: Vec::new(),
    };
    enumeration.add(0, count, 0.0, log_factorial[count])?;
    let max_log = enumeration
        .peaks
        .iter()
        .map(|&(_, p)| p)
        .fold(f64::NEG_INFINITY, f64::max);
    Ok(enumeration
        .peaks
        .into_iter()
        .filter_map(|(mass, p)| {
            let intensity = (p - max_log).exp();
            (intensity > 0.0).then_some((mass, intensity))
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn carbon_two_matches_binomial_and_large_count_is_bounded() {
        let lookup = chematic_core::atomic_weight::isotope_mass;
        let mut peaks = element_peaks(Element::C, 2, 3, &lookup).unwrap();
        peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
        assert_eq!(peaks.len(), 3);
        let ratio = 2.0 * 0.0107 / 0.9893;
        assert!((peaks[1].1 / peaks[0].1 - ratio).abs() < 1e-12);
        assert!((peaks[2].1 / peaks[0].1 - (0.0107_f64 / 0.9893).powi(2)).abs() < 1e-12);
        assert_eq!(
            element_peaks(Element::C, 50, 100, &lookup).unwrap().len(),
            51
        );
        assert!(matches!(
            element_peaks(Element::C, 50, 50, &lookup),
            Err(IsotopeDistributionError::PeakLimitExceeded { .. })
        ));
    }
}
