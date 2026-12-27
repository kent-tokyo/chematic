use chematic_ghs::Record;
use chematic_regulatory::{Date, Source, Status, registry::Law};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// This is a chematic interchange format, not an official national SDS format.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Document {
    pub schema_version: u32,
    pub id: String,
    pub revision: String,
    pub issued_on: Date,
    pub supersedes: Option<Date>,
    pub language: String,
    pub jurisdiction: String,
    pub product: Product,
    pub supplier: Supplier,
    pub composition: Composition,
    /// All sixteen numbered sections, in ascending order.
    pub sections: Vec<Section>,
    pub properties: Vec<Property>,
    pub ghs: Vec<HazardEvidence>,
    pub regulations: Vec<RegulatoryClaim>,
    pub sources: BTreeMap<String, Source>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Product {
    pub id: String,
    pub name: String,
    pub cas: Option<String>,
    pub recommended_uses: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Supplier {
    pub name: String,
    pub address: String,
    pub contact: String,
    pub emergency_contact: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Basis {
    MassPercent,
    VolumePercent,
    MolePercent,
}

/// Closed percent interval on an explicit basis; never silently convert bases.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Concentration {
    pub min: f64,
    pub max: f64,
    pub basis: Basis,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Component {
    pub id: String,
    pub name: String,
    pub cas: Option<String>,
    /// E.g. proprietary identity withholding. No representative CAS is inferred.
    pub identity_note: String,
    pub concentration: Concentration,
    pub references: Vec<Reference>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Composition {
    /// Caller assertion that the listed components account for the whole product.
    pub complete: bool,
    pub components: Vec<Component>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum InformationState {
    Reported,
    NotAvailable,
    NotApplicable,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Reference {
    pub source_id: String,
    pub locator: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Section {
    pub number: u8,
    pub state: InformationState,
    /// Authored content or a reason information is unavailable/inapplicable.
    pub text: String,
    pub references: Vec<Reference>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ValueKind {
    Measured,
    Calculated,
    Predicted,
    NotAvailable,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Property {
    pub section: u8,
    pub name: String,
    pub kind: ValueKind,
    /// Retain source notation, ranges and inequalities without invented precision.
    pub value: Option<String>,
    pub unit: Option<String>,
    pub conditions: String,
    pub method: Option<String>,
    pub references: Vec<Reference>,
}

#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Subject {
    Product,
    Component { id: String },
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HazardEvidence {
    pub subject: Subject,
    pub source_id: String,
    pub record: Record,
}

/// A supplied assertion, never produced automatically by this crate.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RegulatoryClaim {
    pub law: Law,
    pub subject: Subject,
    pub as_of: Date,
    pub status: Status,
    pub conditions_verified: bool,
    pub rationale: String,
    pub references: Vec<Reference>,
}
