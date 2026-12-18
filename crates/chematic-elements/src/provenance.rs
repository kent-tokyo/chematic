//! Provenance and units for the bundled periodic-table snapshot.
//!
//! PubChem aggregates multiple underlying sources. Snapshot attribution does
//! not identify the original measurement or licensing terms for an individual
//! value, nor does it imply that a value is experimental rather than predicted.

/// Source of the data in the bundled periodic-table snapshot.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DataSource {
    pub name: &'static str,
    pub url: &'static str,
    /// UTC date on which the source CSV was retrieved.
    pub retrieved: &'static str,
    /// SHA-256 of the bundled, unmodified CSV bytes, in lowercase hex.
    pub csv_sha256: &'static str,
}

/// PubChem CSV snapshot used to generate `ElementProperties`.
pub const PUBCHEM_PERIODIC_TABLE: DataSource = DataSource {
    name: "PubChem Periodic Table",
    url: "https://pubchem.ncbi.nlm.nih.gov/rest/pug/periodictable/CSV",
    retrieved: "2026-12-18",
    csv_sha256: "c1354b71e83eeb7909dc6989c102284fc3a60b27f4d9405f1e5b3f9afd5bf1be",
};

/// A field carried directly from the PubChem CSV snapshot.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PropertyField {
    Name,
    ElectronConfiguration,
    OxidationStates,
    StandardState,
    Category,
    Electronegativity,
    AtomicRadius,
    IonizationEnergy,
    ElectronAffinity,
    MeltingPoint,
    BoilingPoint,
    Density,
}

/// Description and source of a field. A unit of `None` denotes text or a
/// dimensionless quantity. Conditions do not imply a measurement uncertainty.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FieldMetadata {
    pub source: &'static DataSource,
    pub csv_column: &'static str,
    pub unit: Option<&'static str>,
    pub definition: &'static str,
}

/// Provenance for each field in [`crate::ElementProperties`]. The computed
/// period and group functions are Chematic conventions and are not CSV fields.
pub const fn field_metadata(field: PropertyField) -> FieldMetadata {
    use PropertyField::*;
    let (csv_column, unit, definition) = match field {
        Name => ("Name", None, "English element name"),
        ElectronConfiguration => (
            "ElectronConfiguration",
            None,
            "Neutral atom electron configuration; source text may mark predictions",
        ),
        OxidationStates => ("OxidationStates", None, "Source oxidation-state text"),
        StandardState => (
            "StandardState",
            None,
            "Source state text; expected states remain labelled",
        ),
        Category => ("GroupBlock", None, "Source element category"),
        Electronegativity => ("Electronegativity", None, "Pauling scale"),
        AtomicRadius => ("AtomicRadius", Some("pm"), "van der Waals radius"),
        IonizationEnergy => ("IonizationEnergy", Some("eV"), "First ionization energy"),
        ElectronAffinity => ("ElectronAffinity", Some("eV"), "Electron affinity"),
        MeltingPoint => ("MeltingPoint", Some("K"), "Melting point"),
        BoilingPoint => ("BoilingPoint", Some("K"), "Boiling point"),
        Density => ("Density", Some("g/cm3"), "Density at 0 °C and 1 atm"),
    };
    FieldMetadata {
        source: &PUBCHEM_PERIODIC_TABLE,
        csv_column,
        unit,
        definition,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fields_map_to_real_csv_columns_with_expected_units() {
        let header = include_str!("../data/pubchem-elements.csv")
            .lines()
            .next()
            .unwrap();
        let fields = [
            PropertyField::Name,
            PropertyField::ElectronConfiguration,
            PropertyField::OxidationStates,
            PropertyField::StandardState,
            PropertyField::Category,
            PropertyField::Electronegativity,
            PropertyField::AtomicRadius,
            PropertyField::IonizationEnergy,
            PropertyField::ElectronAffinity,
            PropertyField::MeltingPoint,
            PropertyField::BoilingPoint,
            PropertyField::Density,
        ];
        for field in fields {
            let metadata = field_metadata(field);
            assert!(
                header
                    .split(',')
                    .any(|name| name.trim_matches('"') == metadata.csv_column)
            );
            assert_eq!(*metadata.source, PUBCHEM_PERIODIC_TABLE);
        }
        assert_eq!(field_metadata(PropertyField::AtomicRadius).unit, Some("pm"));
        assert_eq!(field_metadata(PropertyField::Density).unit, Some("g/cm3"));
        assert_eq!(field_metadata(PropertyField::Electronegativity).unit, None);
    }
}
