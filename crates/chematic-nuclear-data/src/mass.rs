//! NUBASE2020 ground-state mass excess, with its source uncertainty and flags.

use chematic_core::Element;

#[path = "mass_data.rs"]
mod data;

/// CODATA 2018 atomic mass constant energy equivalent, in keV, used by AME2020.
pub const AME2020_KEV_PER_U: f64 = 931_494.102_42;

/// One NUBASE2020 mass-excess entry.
///
/// The uncertainty and estimated flags describe the source evaluation; they
/// do not account for uncertainty in the conversion constant or another source.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EvaluatedMass {
    pub mass_number: u16,
    pub mass_excess_kev: f64,
    pub uncertainty_kev: f64,
    /// The mass excess was marked `#` as estimated from systematics.
    pub mass_estimated: bool,
    /// The uncertainty was marked `#` as estimated from systematics.
    pub uncertainty_estimated: bool,
}

impl EvaluatedMass {
    /// Convert the evaluated mass excess to the neutral atomic mass in u.
    pub fn atomic_mass_u(self) -> f64 {
        f64::from(self.mass_number) + self.mass_excess_kev / AME2020_KEV_PER_U
    }

    /// Convert the source mass-excess uncertainty to u, excluding constant uncertainty.
    pub fn uncertainty_u(self) -> f64 {
        self.uncertainty_kev / AME2020_KEV_PER_U
    }
}

fn record(row: &(u8, u16, f64, f64, bool, bool)) -> EvaluatedMass {
    let &(_, mass_number, mass_excess_kev, uncertainty_kev, mass_estimated, uncertainty_estimated) =
        row;
    EvaluatedMass {
        mass_number,
        mass_excess_kev,
        uncertainty_kev,
        mass_estimated,
        uncertainty_estimated,
    }
}

/// Find a ground-state evaluated mass. Missing keys return `None`.
pub fn evaluated_mass(element: Element, mass_number: u16) -> Option<EvaluatedMass> {
    let key = (element.atomic_number(), mass_number);
    data::DATA
        .binary_search_by_key(&key, |row| (row.0, row.1))
        .ok()
        .map(|i| record(&data::DATA[i]))
}

/// Mass for the state represented by the terrestrial natural isotope table.
///
/// Naturally occurring Ta-180 is the long-lived isomer Ta-180m, rather than
/// the short-lived ground state returned by [`evaluated_mass`]. Other entries
/// use their ground-state masses. This does not supply natural abundances.
pub fn natural_evaluated_mass(element: Element, mass_number: u16) -> Option<EvaluatedMass> {
    if element == Element::TA && mass_number == 180 {
        // NUBASE2020 180 0731: mass excess -48858.3(1.6) keV.
        Some(EvaluatedMass {
            mass_number: 180,
            mass_excess_kev: -48_858.3,
            uncertainty_kev: 1.6,
            mass_estimated: false,
            uncertainty_estimated: false,
        })
    } else {
        evaluated_mass(element, mass_number)
    }
}

/// Enumerate an element's evaluated ground-state masses in mass-number order.
pub fn evaluated_masses(
    element: Element,
) -> impl ExactSizeIterator<Item = EvaluatedMass> + DoubleEndedIterator {
    let z = element.atomic_number();
    let start = data::DATA.partition_point(|row| row.0 < z);
    let end = data::DATA.partition_point(|row| row.0 <= z);
    data::DATA[start..end].iter().map(record)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn natural_tantalum_180_uses_the_source_isomer_not_ground_state() {
        let source = include_str!("../data/nubase_4.mas20.txt");
        let row = source
            .lines()
            .find(|line| line.starts_with("180 0731"))
            .unwrap();
        let natural = natural_evaluated_mass(Element::TA, 180).unwrap();
        let ground = evaluated_mass(Element::TA, 180).unwrap();
        assert_eq!(
            natural.mass_excess_kev,
            row[18..31].trim().parse::<f64>().unwrap()
        );
        assert_eq!(
            natural.uncertainty_kev,
            row[31..42].trim().parse::<f64>().unwrap()
        );
        assert!(
            (natural.atomic_mass_u() - ground.atomic_mass_u() - 75.3 / AME2020_KEV_PER_U).abs()
                < 1e-12
        );
        assert_eq!(
            natural_evaluated_mass(Element::C, 12),
            evaluated_mass(Element::C, 12)
        );
        assert_eq!(natural_evaluated_mass(Element::C, 500), None);
    }

    #[test]
    fn all_entries_match_source_fields_and_flags() {
        let source = include_str!("../data/nubase_4.mas20.txt");
        let mut count = 0;
        for line in source.lines().filter(|line| !line.starts_with('#')) {
            let z: u8 = line[4..7].trim().parse().unwrap();
            if line.as_bytes()[7] != b'0' || !(1..=118).contains(&z) {
                continue;
            }
            let a: u16 = line[0..3].trim().parse().unwrap();
            let value = line[18..31].trim();
            let uncertainty = line[31..42].trim();
            let mass = evaluated_mass(Element::from_atomic_number(z).unwrap(), a).unwrap();
            assert_eq!(
                mass.mass_excess_kev,
                value.replace('#', "").parse().unwrap()
            );
            assert_eq!(
                mass.uncertainty_kev,
                uncertainty.replace('#', "").parse().unwrap()
            );
            assert_eq!(mass.mass_estimated, value.contains('#'));
            assert_eq!(mass.uncertainty_estimated, uncertainty.contains('#'));
            count += 1;
        }
        assert_eq!(count, 3557);
        assert_eq!(data::DATA.len(), count);
        assert!(
            data::DATA
                .windows(2)
                .all(|w| (w[0].0, w[0].1) < (w[1].0, w[1].1))
        );
    }

    #[test]
    fn conversions_and_enumeration() {
        assert_eq!(
            evaluated_mass(Element::C, 12).unwrap().atomic_mass_u(),
            12.0
        );
        let ca = evaluated_mass(Element::CA, 52).unwrap();
        assert!((ca.atomic_mass_u() - 51.963_213_6).abs() < 2e-8);
        assert_eq!(ca.uncertainty_kev, 0.7);
        assert!(evaluated_mass(Element::B, 6).unwrap().mass_estimated);
        assert!(evaluated_mass(Element::C, 500).is_none());
        assert!(
            evaluated_masses(Element::C)
                .map(|r| r.mass_number)
                .is_sorted()
        );
    }
}
