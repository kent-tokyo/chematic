//! Read and write the SDS data exchange format published by the Japanese
//! Ministry of Health, Labour and Welfare (MHLW), schema version 1.0.
//!
//! Field names follow the published item definition sheet, spellings included.
//! Source: 厚生労働省「SDSデータ交換フォーマット項目定義書」
//! <https://www.mhlw.go.jp/stf/newpage_56484.html>, published 2025-03-31 under
//! the Public Data License 1.0, which asks for this attribution. This crate is
//! not produced or endorsed by MHLW.
//!
//! Each imported SDS section keeps the source JSON as its text, so writing an
//! imported document reproduces it. Property values go to
//! [`crate::Details::unclassified_values`], because the format does not say
//! whether they were measured, calculated or predicted. Only part of the format has a structured
//! counterpart; the rest is listed in [`MhlwImport::text_only`].
mod export;
mod import;
mod json;

pub use export::to_mhlw;
pub use import::from_mhlw;

use crate::{Error, StructuredDocument};
use chematic_regulatory::Source;
use serde::Serialize;

/// Id of the caller's source record in an imported document.
const SOURCE: &str = "mhlw-input";

/// Top-level member of each SDS section; section 16 also keeps every member
/// not listed here.
const SECTIONS: [&str; 16] = [
    "Identification",
    "HazardIdentification",
    "Composition",
    "FirstAidMeasures",
    "FireFightingMeasures",
    "AccidentalReleaseMeasures",
    "HandlingAndStorage",
    "ExposureControlPersonalProtection",
    "PhysicalChemicalProperties",
    "StabilityReactivity",
    "ToxicologicalInformation",
    "EcologicalInformation",
    "DisposalConsiderations",
    "TransportInformation",
    "RegulatoryInformation",
    "OtherInformation",
];

/// Classification member, endpoint key and the endpoint name written to it.
const ENDPOINTS: [(&str, &str, &str); 33] = [
    ("PhysicochemicalEffect/Explosives", "explosives", "爆発物"),
    (
        "PhysicochemicalEffect/FlammableGases",
        "flammable_gas",
        "可燃性ガス",
    ),
    (
        "PhysicochemicalEffect/FlammableAerosols",
        "aerosol",
        "エアゾール",
    ),
    (
        "PhysicochemicalEffect/OxidisingGases",
        "oxidizing_gas",
        "酸化性ガス",
    ),
    (
        "PhysicochemicalEffect/GasesUnderPressure",
        "gas_under_pressure",
        "高圧ガス",
    ),
    (
        "PhysicochemicalEffect/FlammableLiquids",
        "flammable_liquid",
        "引火性液体",
    ),
    (
        "PhysicochemicalEffect/FlammableSolids",
        "flammable_solid",
        "可燃性固体",
    ),
    (
        "PhysicochemicalEffect/SelfreactiveSubstancesAndMixtures",
        "self_reactive",
        "自己反応性化学品",
    ),
    (
        "PhysicochemicalEffect/PyrophoricLiquids",
        "pyrophoric_liquid",
        "自然発火性液体",
    ),
    (
        "PhysicochemicalEffect/PyrophoricSolids",
        "pyrophoric_solid",
        "自然発火性固体",
    ),
    (
        "PhysicochemicalEffect/SelfheatingSubstancesAndMixtures",
        "self_heating",
        "自己発熱性化学品",
    ),
    (
        "PhysicochemicalEffect/SubstancesWhichInContactWithWaterEmitFlammableGases",
        "water_reactive",
        "水反応可燃性化学品",
    ),
    (
        "PhysicochemicalEffect/OxidisingLiquids",
        "oxidizing_liquid",
        "酸化性液体",
    ),
    (
        "PhysicochemicalEffect/OxidisingSolids",
        "oxidizing_solid",
        "酸化性固体",
    ),
    (
        "PhysicochemicalEffect/OrganicPeroxides",
        "organic_peroxide",
        "有機過酸化物",
    ),
    (
        "PhysicochemicalEffect/CorrosiveToMetals",
        "metal_corrosive",
        "金属腐食性化学品",
    ),
    (
        "PhysicochemicalEffect/DesensitizedExplosives",
        "desensitized_explosive",
        "鈍性化爆発物",
    ),
    (
        "HealthEffect/AcuteToxicityOral",
        "acute_toxicity_oral",
        "急性毒性（経口）",
    ),
    (
        "HealthEffect/AcuteToxicityDermal",
        "acute_toxicity_dermal",
        "急性毒性（経皮）",
    ),
    (
        "HealthEffect/AcuteToxicityInhalationGas",
        "acute_toxicity_inhalation_gas",
        "急性毒性（吸入：ガス）",
    ),
    (
        "HealthEffect/AcuteToxicityInhalationVapour",
        "acute_toxicity_inhalation_vapour",
        "急性毒性（吸入：蒸気）",
    ),
    (
        "HealthEffect/AcuteToxicityInhalationDustOrMist",
        "acute_toxicity_inhalation_dust_mist",
        "急性毒性（吸入：粉塵、ミスト）",
    ),
    (
        "HealthEffect/SkinCorrosionIrritation",
        "skin_corrosion_irritation",
        "皮膚腐食性／刺激性",
    ),
    (
        "HealthEffect/EyeDamageOrIrritation",
        "serious_eye_damage_irritation",
        "眼に対する重篤な損傷性／眼刺激性",
    ),
    (
        "HealthEffect/RespiratorySensitisation",
        "respiratory_sensitization",
        "呼吸器感作性",
    ),
    (
        "HealthEffect/SkinSensitisation",
        "skin_sensitization",
        "皮膚感作性",
    ),
    (
        "HealthEffect/GermCellMutagenicity",
        "germ_cell_mutagenicity",
        "生殖細胞変異原性",
    ),
    (
        "HealthEffect/Carcinogenicity",
        "carcinogenicity",
        "発がん性",
    ),
    (
        "HealthEffect/ReproductiveToxicity/Category",
        "reproductive_toxicity",
        "生殖毒性",
    ),
    (
        "HealthEffect/AspirationHazard",
        "aspiration_hazard",
        "誤えん有害性",
    ),
    (
        "EnvironmentalEffect/AquaticToxicityAcute",
        "aquatic_acute",
        "水生環境有害性 短期（急性）",
    ),
    (
        "EnvironmentalEffect/AquaticToxicityChronic",
        "aquatic_chronic",
        "水生環境有害性 長期（慢性）",
    ),
    (
        "EnvironmentalEffect/HazardousOzoneLayer",
        "ozone_layer",
        "オゾン層への有害性",
    ),
];

/// Target organ toxicity is a list of categories in the format.
const ORGANS: [(&str, &str, &str); 2] = [
    (
        "SpecificTargetOrganSE",
        "stot_single",
        "特定標的臓器毒性（単回ばく露）",
    ),
    (
        "SpecificTargetOrganRE",
        "stot_repeated",
        "特定標的臓器毒性（反復ばく露）",
    ),
];

/// Pictogram names of the format in `GHS01` to `GHS09` order.
const PICTOGRAMS: [&str; 9] = [
    "爆弾の爆発",
    "炎",
    "円上の炎",
    "ガスボンベ",
    "腐食性",
    "どくろ",
    "感嘆符",
    "健康有害性",
    "環境",
];

const STATEMENT_GROUPS: [&str; 4] = ["Prevention", "Response", "Storage", "Disposal"];

/// Section 9 member and the property name used when it has no `ItemName`.
const PROPERTIES: [(&str, &str); 13] = [
    ("MeltingPointRelated", "融点"),
    ("BoilingPointRelated", "沸点"),
    ("ExplosionLimit", "爆発限界"),
    ("FlashPoint", "引火点"),
    ("AutoignitionTemperature", "自然発火点"),
    ("DecompositionTemperature", "分解温度"),
    ("PhValue", "pH"),
    ("DynamicViscosity", "粘度"),
    ("Solubilities/WaterSolubility", "水への溶解度"),
    ("PartitionCoefficient", "log Pow"),
    ("VapourPressure", "蒸気圧"),
    ("Densities", "密度"),
    ("RelativeVapourDensity", "相対ガス密度"),
];

/// One source item, with the value or the reason it is listed.
#[derive(Debug, Clone, Serialize, PartialEq, Eq)]
#[non_exhaustive]
pub struct MhlwItem {
    pub path: String,
    pub value: String,
}

/// A document read from the exchange format.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct MhlwImport {
    pub document: StructuredDocument,
    /// Source items kept only in section text, with no structured counterpart;
    /// they are not compared field by field or screened.
    pub text_only: Vec<MhlwItem>,
    /// Structured values that rest on a reading the source does not state.
    pub assumed: Vec<MhlwItem>,
}

/// Exchange-format JSON and what it could not carry.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct MhlwExport {
    pub json: String,
    /// Parts of the document that are absent from `json` or read back
    /// differently.
    pub not_written: Vec<MhlwItem>,
}

fn source(text: Option<&str>) -> Result<Option<Source>, Error> {
    text.map(|t| serde_json::from_str(t).map_err(|e| Error(e.to_string())))
        .transpose()
}

/// [`from_mhlw`] as JSON: `document`, `text_only` and `assumed`. `source_json`
/// describes where the data came from.
pub fn from_mhlw_json(mhlw: &str, source_json: Option<&str>) -> Result<String, Error> {
    let read = from_mhlw(mhlw, source(source_json)?)?;
    let document = read.document.to_json()?;
    let report = serde_json::json!({"text_only": read.text_only, "assumed": read.assumed});
    // The document is spliced as text so that its numbers are not rewritten.
    Ok(format!(
        "{{\"document\":{document},{}",
        &report.to_string()[1..]
    ))
}

/// [`to_mhlw`] as JSON: `mhlw` and `not_written`.
pub fn to_mhlw_json(document_json: &str) -> Result<String, Error> {
    let written = to_mhlw(&StructuredDocument::from_json(document_json)?)?;
    let lost = serde_json::to_string(&written.not_written).map_err(|e| Error(e.to_string()))?;
    Ok(format!(
        "{{\"mhlw\":{},\"not_written\":{lost}}}",
        written.json
    ))
}
