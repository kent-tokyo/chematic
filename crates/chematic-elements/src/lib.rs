//! Element properties from the PubChem periodic table.
//!
//! Properties are a snapshot, and may be absent or predicted. See the source
//! CSV for the original values and PubChem for their scientific provenance.
#![forbid(unsafe_code)]

mod data;
pub mod provenance;
pub mod search;

pub use chematic_core::Element;

/// Properties of a neutral element from PubChem's periodic table snapshot.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ElementProperties {
    pub name: &'static str,
    pub electron_configuration: &'static str,
    pub oxidation_states: &'static str,
    pub standard_state: &'static str,
    pub category: &'static str,
    /// Pauling electronegativity, if supplied.
    pub electronegativity: Option<f64>,
    /// Van der Waals radius in picometres, if supplied.
    pub atomic_radius_pm: Option<f64>,
    /// First ionization energy in electronvolts, if supplied.
    pub ionization_energy_ev: Option<f64>,
    /// Electron affinity in electronvolts, if supplied.
    pub electron_affinity_ev: Option<f64>,
    /// Melting point in kelvin, if supplied.
    pub melting_point_k: Option<f64>,
    /// Boiling point in kelvin, if supplied.
    pub boiling_point_k: Option<f64>,
    /// Density in grams per cubic centimetre at 0 °C and 1 atm, if supplied.
    pub density_g_cm3: Option<f64>,
}

/// Return properties for any of the 118 elements.
pub fn properties(element: Element) -> &'static ElementProperties {
    &data::PROPERTIES[usize::from(element.atomic_number() - 1)]
}

/// Period number in the standard seven-period table.
pub fn period(element: Element) -> u8 {
    match element.atomic_number() {
        1..=2 => 1,
        3..=10 => 2,
        11..=18 => 3,
        19..=36 => 4,
        37..=54 => 5,
        55..=86 => 6,
        _ => 7,
    }
}

/// Group number using La and Ac in group 3. Other f-block elements return `None`.
pub fn group(element: Element) -> Option<u8> {
    let z = element.atomic_number();
    match z {
        1 => Some(1),
        2 => Some(18),
        3..=4 => Some(z - 2),
        5..=10 => Some(z + 8),
        11..=12 => Some(z - 10),
        13..=18 => Some(z),
        19..=36 => Some(z - 18),
        37..=54 => Some(z - 36),
        55..=57 => Some(z - 54),
        72..=86 => Some(z - 68),
        87..=89 => Some(z - 86),
        104..=118 => Some(z - 100),
        _ => None,
    }
}

/// Electron counts by principal shell from PubChem's configuration. The
/// seven entries correspond to n = 1 through 7 and sum to the atomic number.
/// Configurations labeled predicted or calculated retain those labels in
/// [`ElementProperties::electron_configuration`].
pub fn electron_shells(element: Element) -> [u8; 7] {
    data::SHELLS[usize::from(element.atomic_number() - 1)]
}

/// Electron count in the outermost occupied principal shell. This quantity is
/// not a universal valence-electron count, particularly for transition metals.
pub fn outer_shell_electrons(element: Element) -> u8 {
    electron_shells(element)
        .into_iter()
        .rev()
        .find(|&n| n > 0)
        .unwrap_or(0)
}

/// Find an element by its English name or symbol, ignoring ASCII case.
pub fn find(query: &str) -> Option<Element> {
    (1..=118)
        .filter_map(Element::from_atomic_number)
        .find(|&element| {
            element.symbol().eq_ignore_ascii_case(query)
                || properties(element).name.eq_ignore_ascii_case(query)
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_elements_have_unique_names_and_roundtrip() {
        for n in 1..=118 {
            let element = Element::from_atomic_number(n).unwrap();
            assert!(!properties(element).name.is_empty());
            assert_eq!(find(properties(element).name), Some(element));
            assert_eq!(find(element.symbol()), Some(element));
            assert_eq!(
                electron_shells(element)
                    .iter()
                    .map(|&n| u16::from(n))
                    .sum::<u16>(),
                u16::from(n)
            );
        }
        assert_eq!(find("iron"), Some(Element::FE));
        assert_eq!(period(Element::FE), 4);
        assert_eq!(group(Element::FE), Some(8));
        assert_eq!(group(Element::LA), Some(3));
        assert_eq!(group(Element::CE), None);
        assert_eq!(group(Element::OG), Some(18));
        assert_eq!(electron_shells(Element::FE), [2, 8, 14, 2, 0, 0, 0]);
        assert_eq!(outer_shell_electrons(Element::FE), 2);
        assert_eq!(electron_shells(Element::OG), [2, 8, 18, 32, 32, 18, 8]);
        assert_eq!(find("no such element"), None);
    }

    #[test]
    fn properties_preserve_values_and_missing_data() {
        let hydrogen = properties(Element::H);
        assert_eq!(hydrogen.electronegativity, Some(2.2));
        assert_eq!(hydrogen.melting_point_k, Some(13.81));
        assert_eq!(properties(Element::OG).electronegativity, None);
        assert!(
            properties(Element::OG)
                .electron_configuration
                .contains("predicted")
        );
    }
}
