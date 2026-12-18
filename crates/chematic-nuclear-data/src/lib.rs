//! NUBASE2020 ground-state half-life and evaluated mass records.
//!
//! This opt-in crate ships the 2020 evaluation, not the newer 2026 evaluation.
//! See the README for attribution, data terms, and the meaning of source text.
#![forbid(unsafe_code)]
mod data;
mod mass;
use chematic_core::Element;
pub use mass::{
    AME2020_KEV_PER_U, EvaluatedMass, evaluated_mass, evaluated_masses, natural_evaluated_mass,
};

/// The source's classification of the ground-state half-life field.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LifetimeKind {
    /// Evaluated as stable in NUBASE2020; this is not proof of absolute stability.
    Stable,
    /// Described as particle unstable by the evaluation.
    ParticleUnstable,
    /// A numerical value or bound, possibly estimated from systematics.
    Reported,
    /// The source leaves the half-life field blank.
    Unknown,
}

/// Source text for one ground state. Units and uncertainty are separate fields.
/// Characters such as `<`, `>`, `~`, and `#` retain their source meaning.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct LifetimeRecord {
    pub mass_number: u16,
    pub kind: LifetimeKind,
    pub value: &'static str,
    pub unit: &'static str,
    /// May itself contain a bound even when `value` is `stbl`.
    pub uncertainty: &'static str,
}

fn record(row: &'static (u8, u16, &'static str, &'static str, &'static str)) -> LifetimeRecord {
    let (_, mass_number, value, unit, uncertainty) = *row;
    let kind = match value {
        "stbl" => LifetimeKind::Stable,
        "p-unst" => LifetimeKind::ParticleUnstable,
        "" => LifetimeKind::Unknown,
        _ => LifetimeKind::Reported,
    };
    LifetimeRecord {
        mass_number,
        kind,
        value,
        unit,
        uncertainty,
    }
}

/// Return the evaluated ground-state record for a specific isotope, if present.
/// An absent record is distinct from an included record with unknown half-life.
pub fn lifetime(element: Element, mass_number: u16) -> Option<LifetimeRecord> {
    let key = (element.atomic_number(), mass_number);
    data::DATA
        .binary_search_by_key(&key, |row| (row.0, row.1))
        .ok()
        .map(|i| record(&data::DATA[i]))
}

/// Enumerate the evaluation's ground-state records for an element in mass order.
pub fn lifetimes(
    element: Element,
) -> impl ExactSizeIterator<Item = LifetimeRecord> + DoubleEndedIterator {
    let z = element.atomic_number();
    let start = data::DATA.partition_point(|row| row.0 < z);
    let end = data::DATA.partition_point(|row| row.0 <= z);
    data::DATA[start..end].iter().map(record)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_source_ground_rows_match_exactly() {
        let source = include_str!("../data/nubase_4.mas20.txt");
        let mut checked = 0;
        for line in source.lines().filter(|line| !line.starts_with('#')) {
            let z: u8 = line[4..7].trim().parse().unwrap();
            if line.as_bytes()[7] != b'0' || z == 0 || z > 118 {
                continue;
            }
            let a: u16 = line[0..3].trim().parse().unwrap();
            let actual = lifetime(Element::from_atomic_number(z).unwrap(), a).unwrap();
            assert_eq!(
                (actual.value, actual.unit, actual.uncertainty),
                (
                    line[69..78].trim(),
                    line[78..80].trim(),
                    line[81..88].trim()
                )
            );
            checked += 1;
        }
        assert_eq!(checked, 3557);
        assert_eq!(data::DATA.len(), checked);
    }

    #[test]
    fn preserves_qualifiers_and_distinguishes_absence() {
        let c12 = lifetime(Element::C, 12).unwrap();
        assert_eq!(c12.kind, LifetimeKind::Stable);
        let h3 = lifetime(Element::H, 3).unwrap();
        assert_eq!(
            (h3.kind, h3.value, h3.unit),
            (LifetimeKind::Reported, "12.32", "y")
        );
        let na19 = lifetime(Element::NA, 19).unwrap();
        assert_eq!((na19.value, na19.unit), (">1", "as"));
        let hg196 = lifetime(Element::HG, 196).unwrap();
        assert_eq!(hg196.kind, LifetimeKind::Stable);
        assert_eq!(hg196.uncertainty, ">2.5Ey");
        let ne34 = lifetime(Element::NE, 34).unwrap();
        assert!(ne34.value.ends_with('#'));
        assert!(lifetime(Element::C, 500).is_none());
        assert!(lifetimes(Element::C).map(|r| r.mass_number).is_sorted());
    }
}
