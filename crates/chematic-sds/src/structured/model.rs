use chematic_regulatory::registry::Law;
use serde::{Deserialize, Serialize};

/// Structured parts of sections 1, 2, 3, 14 and 15. Every member is optional:
/// an absent value means "not supplied", never "none".
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields, default)]
#[non_exhaustive]
pub struct Details {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub identification: Option<Identification>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub hazard_summary: Option<HazardSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub composition: Option<CompositionDetail>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub transport: Option<Transport>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub designations: Vec<Designation>,
    /// Values whose source does not say whether they were measured,
    /// calculated or predicted. No [`crate::ValueKind`] is assigned to them.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub unclassified_values: Vec<UnclassifiedValue>,
}

impl Details {
    pub fn is_empty(&self) -> bool {
        *self == Self::default()
    }
}

/// A property value of unstated kind; see [`Details::unclassified_values`].
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields, default)]
#[non_exhaustive]
pub struct UnclassifiedValue {
    pub section: u8,
    pub name: String,
    pub value: String,
    pub unit: Option<String>,
    pub conditions: String,
    pub method: Option<String>,
    pub references: Vec<crate::Reference>,
}

/// Section 1.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields, default)]
#[non_exhaustive]
pub struct Identification {
    pub product_code: Option<String>,
    pub telephone: Option<String>,
    pub email: Option<String>,
}

/// One classification as written in section 2.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields, default)]
#[non_exhaustive]
pub struct DeclaredClass {
    pub endpoint: String,
    pub category: String,
}

/// Section 2.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields, default)]
#[non_exhaustive]
pub struct HazardSummary {
    pub classifications: Vec<DeclaredClass>,
    /// `GHS01` to `GHS09`.
    pub pictograms: Vec<String>,
    pub signal_word: Option<String>,
    pub hazard_statements: Vec<String>,
    pub precautionary_statements: Vec<String>,
    pub other_hazards: Option<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[non_exhaustive]
pub enum SubstanceKind {
    Substance,
    Mixture,
}

/// Section 3 identifiers of one component, keyed by the component id.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields, default)]
#[non_exhaustive]
pub struct ComponentDetail {
    pub id: String,
    pub ec_number: Option<String>,
    /// 官報公示整理番号 of the Japanese CSCL or ISHL gazette.
    pub gazette_number: Option<String>,
    pub smiles: Option<String>,
    pub inchikey: Option<String>,
    pub undisclosed_reason: Option<String>,
}

/// Section 3.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields, default)]
#[non_exhaustive]
pub struct CompositionDetail {
    pub kind: Option<SubstanceKind>,
    pub components: Vec<ComponentDetail>,
}

/// Section 14.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields, default)]
#[non_exhaustive]
pub struct Transport {
    /// Whether the product is dangerous goods for transport.
    pub regulated: Option<bool>,
    /// Four digits, without the `UN` prefix.
    pub un_number: Option<String>,
    pub proper_shipping_name: Option<String>,
    pub hazard_class: Option<String>,
    pub subsidiary_classes: Vec<String>,
    pub packing_group: Option<String>,
    pub marine_pollutant: Option<bool>,
}

/// One statement of section 15.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Designation {
    pub law: Law,
    /// Component the statement is about; `None` for the product.
    #[serde(default)]
    pub component_id: Option<String>,
    /// E.g. 第一種指定化学物質, 通知対象物.
    pub designation: String,
    #[serde(default)]
    pub management_number: Option<String>,
    pub listed: bool,
}
