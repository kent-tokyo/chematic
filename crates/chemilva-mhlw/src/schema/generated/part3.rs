use serde::{Deserialize, Serialize};

use super::*;

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesSolubilitiesWaterSolubilityCondition {
    #[serde(rename = "Temperature", skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    #[serde(rename = "Unit", skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    #[serde(rename = "OtherCondition", skip_serializing_if = "Option::is_none")]
    pub other_condition: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesVapourPressure {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
    #[serde(rename = "Condition", skip_serializing_if = "Option::is_none")]
    pub condition: Option<PhysicalChemicalPropertiesVapourPressureCondition>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesVapourPressureCondition {
    #[serde(rename = "Temperature", skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    #[serde(rename = "Unit", skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    #[serde(rename = "OtherCondition", skip_serializing_if = "Option::is_none")]
    pub other_condition: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct RegulatoryInformation {
    #[serde(rename = "PRTRLaw", skip_serializing_if = "Option::is_none")]
    pub prtr_law: Option<RegulatoryInformationPRTRLaw>,
    #[serde(rename = "ISHA", skip_serializing_if = "Option::is_none")]
    pub isha: Option<RegulatoryInformationISHA>,
    #[serde(rename = "PDSCA", skip_serializing_if = "Option::is_none")]
    pub pdsca: Option<RegulatoryInformationPDSCA>,
    #[serde(rename = "OtherLegislation", skip_serializing_if = "Option::is_none")]
    pub other_legislation: Option<RegulatoryInformationOtherLegislation>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct RegulatoryInformationISHA {
    #[serde(rename = "ISHAregulation", skip_serializing_if = "Option::is_none")]
    pub ish_aregulation: Option<Vec<RegulatoryInformationISHAISHAregulation>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct RegulatoryInformationISHAISHAregulation {
    #[serde(rename = "RegulationName", skip_serializing_if = "Option::is_none")]
    pub regulation_name: Option<String>,
    #[serde(rename = "Composition", skip_serializing_if = "Option::is_none")]
    pub composition: Option<Vec<RegulatoryInformationISHAISHAregulationComposition>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct RegulatoryInformationISHAISHAregulationComposition {
    #[serde(
        rename = "SubstanceIdentifiers",
        skip_serializing_if = "Option::is_none"
    )]
    pub substance_identifiers: Option<SubstanceIdentifiers>,
    #[serde(rename = "Classification", skip_serializing_if = "Option::is_none")]
    pub classification: Option<String>,
    #[serde(rename = "isApplicable", skip_serializing_if = "Option::is_none")]
    pub is_applicable: Option<bool>,
    #[serde(rename = "ImplementationDate", skip_serializing_if = "Option::is_none")]
    pub implementation_date: Option<String>,
    #[serde(rename = "Concentration", skip_serializing_if = "Option::is_none")]
    pub concentration: Option<RegulatoryInformationISHAISHAregulationCompositionConcentration>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct RegulatoryInformationISHAISHAregulationCompositionConcentration {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct RegulatoryInformationOtherLegislation {
    #[serde(rename = "Legislation", skip_serializing_if = "Option::is_none")]
    pub legislation: Option<Vec<RegulatoryInformationOtherLegislationLegislation>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct RegulatoryInformationOtherLegislationLegislation {
    #[serde(rename = "LegislationName", skip_serializing_if = "Option::is_none")]
    pub legislation_name: Option<String>,
    #[serde(rename = "Regulations", skip_serializing_if = "Option::is_none")]
    pub regulations: Option<Vec<RegulatoryInformationOtherLegislationLegislationRegulations>>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct RegulatoryInformationOtherLegislationLegislationRegulations {
    #[serde(rename = "RegulationName", skip_serializing_if = "Option::is_none")]
    pub regulation_name: Option<String>,
    #[serde(rename = "Composition", skip_serializing_if = "Option::is_none")]
    pub composition:
        Option<Vec<RegulatoryInformationOtherLegislationLegislationRegulationsComposition>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct RegulatoryInformationOtherLegislationLegislationRegulationsComposition {
    #[serde(
        rename = "SubstanceIdentifiers",
        skip_serializing_if = "Option::is_none"
    )]
    pub substance_identifiers: Option<SubstanceIdentifiers>,
    #[serde(rename = "Classification", skip_serializing_if = "Option::is_none")]
    pub classification: Option<String>,
    #[serde(rename = "isApplicable", skip_serializing_if = "Option::is_none")]
    pub is_applicable: Option<bool>,
    #[serde(rename = "ImplementationDate", skip_serializing_if = "Option::is_none")]
    pub implementation_date: Option<String>,
    #[serde(rename = "Concentration", skip_serializing_if = "Option::is_none")]
    pub concentration:
        Option<RegulatoryInformationOtherLegislationLegislationRegulationsCompositionConcentration>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct RegulatoryInformationOtherLegislationLegislationRegulationsCompositionConcentration {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct RegulatoryInformationPDSCA {
    #[serde(rename = "Composition", skip_serializing_if = "Option::is_none")]
    pub composition: Option<Vec<RegulatoryInformationPDSCAComposition>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct RegulatoryInformationPDSCAComposition {
    #[serde(
        rename = "SubstanceIdentifiers",
        skip_serializing_if = "Option::is_none"
    )]
    pub substance_identifiers: Option<SubstanceIdentifiers>,
    #[serde(rename = "RegulationName", skip_serializing_if = "Option::is_none")]
    pub regulation_name: Option<String>,
    #[serde(rename = "Classification", skip_serializing_if = "Option::is_none")]
    pub classification: Option<String>,
    #[serde(rename = "isApplicable", skip_serializing_if = "Option::is_none")]
    pub is_applicable: Option<bool>,
    #[serde(rename = "ImplementationDate", skip_serializing_if = "Option::is_none")]
    pub implementation_date: Option<String>,
    #[serde(rename = "Concentration", skip_serializing_if = "Option::is_none")]
    pub concentration: Option<RegulatoryInformationPDSCACompositionConcentration>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct RegulatoryInformationPDSCACompositionConcentration {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct RegulatoryInformationPRTRLaw {
    #[serde(rename = "Composition", skip_serializing_if = "Option::is_none")]
    pub composition: Option<Vec<RegulatoryInformationPRTRLawComposition>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct RegulatoryInformationPRTRLawComposition {
    #[serde(
        rename = "SubstanceIdentifiers",
        skip_serializing_if = "Option::is_none"
    )]
    pub substance_identifiers: Option<SubstanceIdentifiers>,
    #[serde(rename = "Classification", skip_serializing_if = "Option::is_none")]
    pub classification: Option<String>,
    #[serde(rename = "JPSNo", skip_serializing_if = "Option::is_none")]
    pub jps_no: Option<String>,
    #[serde(rename = "isApplicable", skip_serializing_if = "Option::is_none")]
    pub is_applicable: Option<bool>,
    #[serde(rename = "ImplementationDate", skip_serializing_if = "Option::is_none")]
    pub implementation_date: Option<String>,
    #[serde(rename = "Concentration", skip_serializing_if = "Option::is_none")]
    pub concentration: Option<RegulatoryInformationPRTRLawCompositionConcentration>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct RegulatoryInformationPRTRLawCompositionConcentration {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct StabilityReactivity {
    #[serde(
        rename = "ReactivityDescription",
        skip_serializing_if = "Option::is_none"
    )]
    pub reactivity_description: Option<String>,
    #[serde(
        rename = "StabilityDescription",
        skip_serializing_if = "Option::is_none"
    )]
    pub stability_description: Option<String>,
    #[serde(rename = "HazardousReactions", skip_serializing_if = "Option::is_none")]
    pub hazardous_reactions: Option<StabilityReactivityHazardousReactions>,
    #[serde(rename = "ConditionsToAvoid", skip_serializing_if = "Option::is_none")]
    pub conditions_to_avoid: Option<String>,
    #[serde(rename = "MaterialsToAvoid", skip_serializing_if = "Option::is_none")]
    pub materials_to_avoid: Option<String>,
    #[serde(
        rename = "HazardousDecompositionProducts",
        skip_serializing_if = "Option::is_none"
    )]
    pub hazardous_decomposition_products: Option<StabilityReactivityHazardousDecompositionProducts>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct StabilityReactivityHazardousDecompositionProducts {
    #[serde(
        rename = "Substance",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub substance: Option<String>,
    #[serde(
        rename = "Condition",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub condition: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct StabilityReactivityHazardousReactions {
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
    #[serde(rename = "Flammability", skip_serializing_if = "Option::is_none")]
    pub flammability: Option<String>,
    #[serde(
        rename = "IgnitionCharacteristics",
        skip_serializing_if = "Option::is_none"
    )]
    pub ignition_characteristics: Option<String>,
    #[serde(
        rename = "OxidizingProperties",
        skip_serializing_if = "Option::is_none"
    )]
    pub oxidizing_properties: Option<String>,
    #[serde(
        rename = "SelfReactivityAndExplosiveness",
        skip_serializing_if = "Option::is_none"
    )]
    pub self_reactivity_and_explosiveness: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformation {
    #[serde(rename = "CompositionType", skip_serializing_if = "Option::is_none")]
    pub composition_type: Option<String>,
    #[serde(
        rename = "SubstanceIdentifiers",
        skip_serializing_if = "Option::is_none"
    )]
    pub substance_identifiers: Option<SubstanceIdentifiers>,
    #[serde(rename = "AcuteToxicity", skip_serializing_if = "Option::is_none")]
    pub acute_toxicity: Option<ToxicologicalInformationAcuteToxicity>,
    #[serde(
        rename = "SkinCorrosionIrritation",
        skip_serializing_if = "Option::is_none"
    )]
    pub skin_corrosion_irritation: Option<ToxicologicalInformationSkinCorrosionIrritation>,
    #[serde(
        rename = "EyeDamageOrIrritation",
        skip_serializing_if = "Option::is_none"
    )]
    pub eye_damage_or_irritation: Option<ToxicologicalInformationEyeDamageOrIrritation>,
    #[serde(
        rename = "RespiratorySensitisation",
        skip_serializing_if = "Option::is_none"
    )]
    pub respiratory_sensitisation: Option<ToxicologicalInformationRespiratorySensitisation>,
    #[serde(rename = "SkinSensitisation", skip_serializing_if = "Option::is_none")]
    pub skin_sensitisation: Option<ToxicologicalInformationSkinSensitisation>,
    #[serde(
        rename = "GermCellMutagenicity",
        skip_serializing_if = "Option::is_none"
    )]
    pub germ_cell_mutagenicity: Option<ToxicologicalInformationGermCellMutagenicity>,
    #[serde(rename = "Carcinogenicity", skip_serializing_if = "Option::is_none")]
    pub carcinogenicity: Option<ToxicologicalInformationCarcinogenicity>,
    #[serde(
        rename = "ReproductiveToxicity",
        skip_serializing_if = "Option::is_none"
    )]
    pub reproductive_toxicity: Option<ToxicologicalInformationReproductiveToxicity>,
    #[serde(
        rename = "SpecificTargetOrganSE",
        skip_serializing_if = "Option::is_none"
    )]
    pub specific_target_organ_se: Option<ToxicologicalInformationSpecificTargetOrganSE>,
    #[serde(
        rename = "SpecificTargetOrganRE",
        skip_serializing_if = "Option::is_none"
    )]
    pub specific_target_organ_re: Option<ToxicologicalInformationSpecificTargetOrganRE>,
    #[serde(rename = "AspirationHazard", skip_serializing_if = "Option::is_none")]
    pub aspiration_hazard: Option<ToxicologicalInformationAspirationHazard>,
    #[serde(
        rename = "AdditionalToxicologicalInformation",
        skip_serializing_if = "Option::is_none"
    )]
    pub additional_toxicological_information: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationAcuteToxicity {
    #[serde(rename = "ExposureRoute", skip_serializing_if = "Option::is_none")]
    pub exposure_route: Option<Vec<ToxicologicalInformationAcuteToxicityExposureRoute>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationAcuteToxicityExposureRoute {
    #[serde(rename = "ExposureRouteName", skip_serializing_if = "Option::is_none")]
    pub exposure_route_name: Option<String>,
    #[serde(rename = "Category", skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
    #[serde(rename = "Rationale", skip_serializing_if = "Option::is_none")]
    pub rationale: Option<String>,
    #[serde(rename = "Result", skip_serializing_if = "Option::is_none")]
    pub result: Option<Vec<ToxicologicalInformationAcuteToxicityExposureRouteResult>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationAcuteToxicityExposureRouteResult {
    #[serde(rename = "toxicityTestInfo", skip_serializing_if = "Option::is_none")]
    pub toxicity_test_info: Option<ToxicityTestInfo>,
    #[serde(rename = "Ate", skip_serializing_if = "Option::is_none")]
    pub ate: Option<Vec<ToxicologicalInformationAcuteToxicityExposureRouteResultAte>>,
    #[serde(rename = "HumanExperience", skip_serializing_if = "Option::is_none")]
    pub human_experience: Option<Vec<String>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationAcuteToxicityExposureRouteResultAte {
    #[serde(rename = "AteTypes", skip_serializing_if = "Option::is_none")]
    pub ate_types: Option<String>,
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationAspirationHazard {
    #[serde(rename = "Category", skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
    #[serde(rename = "Rationale", skip_serializing_if = "Option::is_none")]
    pub rationale: Option<String>,
    #[serde(rename = "Result", skip_serializing_if = "Option::is_none")]
    pub result: Option<Vec<ToxicologicalInformationAspirationHazardResult>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationAspirationHazardResult {
    #[serde(rename = "HumanExperience", skip_serializing_if = "Option::is_none")]
    pub human_experience: Option<Vec<String>>,
    #[serde(rename = "DynamicViscosity", skip_serializing_if = "Option::is_none")]
    pub dynamic_viscosity: Option<f64>,
    #[serde(rename = "Unit", skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationCarcinogenicity {
    #[serde(rename = "Category", skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
    #[serde(rename = "Rationale", skip_serializing_if = "Option::is_none")]
    pub rationale: Option<String>,
    #[serde(
        rename = "EvaluationOrganization",
        skip_serializing_if = "Option::is_none"
    )]
    pub evaluation_organization:
        Option<Vec<ToxicologicalInformationCarcinogenicityEvaluationOrganization>>,
    #[serde(rename = "Result", skip_serializing_if = "Option::is_none")]
    pub result: Option<Vec<ToxicologicalInformationCarcinogenicityResult>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationCarcinogenicityEvaluationOrganization {
    #[serde(rename = "OrganizationName", skip_serializing_if = "Option::is_none")]
    pub organization_name: Option<String>,
    #[serde(rename = "EvaluationResults", skip_serializing_if = "Option::is_none")]
    pub evaluation_results: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
    #[serde(rename = "ExplanatoryNotes", skip_serializing_if = "Option::is_none")]
    pub explanatory_notes: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationCarcinogenicityResult {
    #[serde(rename = "toxicityTestInfo", skip_serializing_if = "Option::is_none")]
    pub toxicity_test_info: Option<ToxicityTestInfo>,
    #[serde(rename = "HumanExperience", skip_serializing_if = "Option::is_none")]
    pub human_experience: Option<Vec<String>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationEyeDamageOrIrritation {
    #[serde(rename = "Category", skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
    #[serde(rename = "Rationale", skip_serializing_if = "Option::is_none")]
    pub rationale: Option<String>,
    #[serde(rename = "Result", skip_serializing_if = "Option::is_none")]
    pub result: Option<Vec<ToxicologicalInformationEyeDamageOrIrritationResult>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationEyeDamageOrIrritationResult {
    #[serde(rename = "toxicityTestInfo", skip_serializing_if = "Option::is_none")]
    pub toxicity_test_info: Option<ToxicityTestInfo>,
    #[serde(rename = "HumanExperience", skip_serializing_if = "Option::is_none")]
    pub human_experience: Option<Vec<String>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationGermCellMutagenicity {
    #[serde(rename = "Category", skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
    #[serde(rename = "Rationale", skip_serializing_if = "Option::is_none")]
    pub rationale: Option<String>,
    #[serde(rename = "Result", skip_serializing_if = "Option::is_none")]
    pub result: Option<Vec<ToxicologicalInformationGermCellMutagenicityResult>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationGermCellMutagenicityResult {
    #[serde(rename = "Species", skip_serializing_if = "Option::is_none")]
    pub species: Option<String>,
    #[serde(rename = "toxicityTestInfo", skip_serializing_if = "Option::is_none")]
    pub toxicity_test_info: Option<ToxicityTestInfo>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationReproductiveToxicity {
    #[serde(rename = "Category", skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
    #[serde(rename = "Rationale", skip_serializing_if = "Option::is_none")]
    pub rationale: Option<String>,
    #[serde(
        rename = "ReproductiveEffects",
        skip_serializing_if = "Option::is_none"
    )]
    pub reproductive_effects: Option<String>,
    #[serde(
        rename = "DevelopmentalEffects",
        skip_serializing_if = "Option::is_none"
    )]
    pub developmental_effects: Option<String>,
    #[serde(rename = "Lactation", skip_serializing_if = "Option::is_none")]
    pub lactation: Option<String>,
    #[serde(rename = "Result", skip_serializing_if = "Option::is_none")]
    pub result: Option<Vec<ToxicologicalInformationReproductiveToxicityResult>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationReproductiveToxicityResult {
    #[serde(rename = "toxicityTestInfo", skip_serializing_if = "Option::is_none")]
    pub toxicity_test_info: Option<ToxicityTestInfo>,
    #[serde(rename = "HumanExperience", skip_serializing_if = "Option::is_none")]
    pub human_experience: Option<Vec<String>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationRespiratorySensitisation {
    #[serde(rename = "Category", skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
    #[serde(rename = "Rationale", skip_serializing_if = "Option::is_none")]
    pub rationale: Option<String>,
    #[serde(rename = "Result", skip_serializing_if = "Option::is_none")]
    pub result: Option<Vec<ToxicologicalInformationRespiratorySensitisationResult>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationRespiratorySensitisationResult {
    #[serde(rename = "toxicityTestInfo", skip_serializing_if = "Option::is_none")]
    pub toxicity_test_info: Option<ToxicityTestInfo>,
    #[serde(rename = "HumanExperience", skip_serializing_if = "Option::is_none")]
    pub human_experience: Option<Vec<String>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationSkinCorrosionIrritation {
    #[serde(rename = "Category", skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
    #[serde(rename = "Rationale", skip_serializing_if = "Option::is_none")]
    pub rationale: Option<String>,
    #[serde(rename = "Result", skip_serializing_if = "Option::is_none")]
    pub result: Option<Vec<ToxicologicalInformationSkinCorrosionIrritationResult>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationSkinCorrosionIrritationResult {
    #[serde(rename = "toxicityTestInfo", skip_serializing_if = "Option::is_none")]
    pub toxicity_test_info: Option<ToxicityTestInfo>,
    #[serde(rename = "HumanExperience", skip_serializing_if = "Option::is_none")]
    pub human_experience: Option<Vec<String>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationSkinSensitisation {
    #[serde(rename = "Category", skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
    #[serde(rename = "Rationale", skip_serializing_if = "Option::is_none")]
    pub rationale: Option<String>,
    #[serde(rename = "Result", skip_serializing_if = "Option::is_none")]
    pub result: Option<Vec<ToxicologicalInformationSkinSensitisationResult>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationSkinSensitisationResult {
    #[serde(rename = "toxicityTestInfo", skip_serializing_if = "Option::is_none")]
    pub toxicity_test_info: Option<ToxicityTestInfo>,
    #[serde(rename = "HumanExperience", skip_serializing_if = "Option::is_none")]
    pub human_experience: Option<Vec<String>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationSpecificTargetOrganRE {
    #[serde(rename = "Category", skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
    #[serde(rename = "TargetOrgan", skip_serializing_if = "Option::is_none")]
    pub target_organ: Option<Vec<String>>,
    #[serde(rename = "Rationale", skip_serializing_if = "Option::is_none")]
    pub rationale: Option<String>,
    #[serde(rename = "Result", skip_serializing_if = "Option::is_none")]
    pub result: Option<Vec<ToxicologicalInformationSpecificTargetOrganREResult>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationSpecificTargetOrganREResult {
    #[serde(rename = "toxicityTestInfo", skip_serializing_if = "Option::is_none")]
    pub toxicity_test_info: Option<ToxicityTestInfo>,
    #[serde(rename = "STOTData", skip_serializing_if = "Option::is_none")]
    pub stot_data: Option<Vec<ToxicologicalInformationSpecificTargetOrganREResultSTOTData>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationSpecificTargetOrganREResultSTOTData {
    #[serde(rename = "Dose/Concentration", skip_serializing_if = "Option::is_none")]
    pub dose_concentration: Option<f64>,
    #[serde(rename = "Unit", skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    #[serde(rename = "OrganAffected", skip_serializing_if = "Option::is_none")]
    pub organ_affected: Option<String>,
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
    #[serde(rename = "ResultEvaluation", skip_serializing_if = "Option::is_none")]
    pub result_evaluation: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationSpecificTargetOrganSE {
    #[serde(rename = "Category", skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
    #[serde(rename = "TargetOrgan", skip_serializing_if = "Option::is_none")]
    pub target_organ: Option<Vec<String>>,
    #[serde(rename = "Rationale", skip_serializing_if = "Option::is_none")]
    pub rationale: Option<String>,
    #[serde(rename = "Result", skip_serializing_if = "Option::is_none")]
    pub result: Option<Vec<ToxicologicalInformationSpecificTargetOrganSEResult>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationSpecificTargetOrganSEResult {
    #[serde(rename = "toxicityTestInfo", skip_serializing_if = "Option::is_none")]
    pub toxicity_test_info: Option<ToxicityTestInfo>,
    #[serde(rename = "STOTData", skip_serializing_if = "Option::is_none")]
    pub stot_data: Option<Vec<ToxicologicalInformationSpecificTargetOrganSEResultSTOTData>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicologicalInformationSpecificTargetOrganSEResultSTOTData {
    #[serde(rename = "Dose/Concentration", skip_serializing_if = "Option::is_none")]
    pub dose_concentration: Option<f64>,
    #[serde(rename = "Unit", skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    #[serde(rename = "OrganAffected", skip_serializing_if = "Option::is_none")]
    pub organ_affected: Option<String>,
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
    #[serde(rename = "ResultEvaluation", skip_serializing_if = "Option::is_none")]
    pub result_evaluation: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct TransportInformation {
    #[serde(
        rename = "InternationalRegulations",
        skip_serializing_if = "Option::is_none"
    )]
    pub international_regulations: Option<Vec<TransportInformationInternationalRegulations>>,
    #[serde(
        rename = "DomesticRegulations",
        skip_serializing_if = "Option::is_none"
    )]
    pub domestic_regulations: Option<Vec<TransportInformationDomesticRegulations>>,
    #[serde(
        rename = "SpecialPrecautionUser",
        skip_serializing_if = "Option::is_none"
    )]
    pub special_precaution_user: Option<Vec<TransportInformationSpecialPrecautionUser>>,
    #[serde(rename = "SpecialProvisions", skip_serializing_if = "Option::is_none")]
    pub special_provisions: Option<Vec<TransportInformationSpecialProvisions>>,
    #[serde(
        rename = "AccidentalReleaseMeasures",
        skip_serializing_if = "Option::is_none"
    )]
    pub accidental_release_measures: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct TransportInformationDomesticRegulations {
    #[serde(rename = "TransportationType", skip_serializing_if = "Option::is_none")]
    pub transportation_type: Option<String>,
    #[serde(rename = "LegislationName", skip_serializing_if = "Option::is_none")]
    pub legislation_name: Option<String>,
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
    #[serde(rename = "Erg", skip_serializing_if = "Option::is_none")]
    pub erg: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct TransportInformationInternationalRegulations {
    #[serde(rename = "RegulationName", skip_serializing_if = "Option::is_none")]
    pub regulation_name: Option<Vec<TransportInformationInternationalRegulationsRegulationName>>,
    #[serde(rename = "MarinePollutant", skip_serializing_if = "Option::is_none")]
    pub marine_pollutant: Option<String>,
    #[serde(
        rename = "TransportInBulkSubstanceName",
        skip_serializing_if = "Option::is_none"
    )]
    pub transport_in_bulk_substance_name: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct TransportInformationInternationalRegulationsRegulationName {
    #[serde(rename = "TransportationType", skip_serializing_if = "Option::is_none")]
    pub transportation_type: Option<String>,
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
    #[serde(rename = "UnNo", skip_serializing_if = "Option::is_none")]
    pub un_no: Option<String>,
    #[serde(rename = "ProperShippingName", skip_serializing_if = "Option::is_none")]
    pub proper_shipping_name: Option<String>,
    #[serde(
        rename = "DangerReleasingSubstance",
        skip_serializing_if = "Option::is_none"
    )]
    pub danger_releasing_substance: Option<String>,
    #[serde(rename = "PackingGroup", skip_serializing_if = "Option::is_none")]
    pub packing_group: Option<String>,
    #[serde(rename = "SubsidiaryRisk", skip_serializing_if = "Option::is_none")]
    pub subsidiary_risk: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct TransportInformationSpecialPrecautionUser {
    #[serde(rename = "TransportationType", skip_serializing_if = "Option::is_none")]
    pub transportation_type: Option<String>,
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_vec_string_opt"
    )]
    pub full_text: Option<Vec<String>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct TransportInformationSpecialProvisions {
    #[serde(rename = "TransportationType", skip_serializing_if = "Option::is_none")]
    pub transportation_type: Option<String>,
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_vec_string_opt"
    )]
    pub full_text: Option<Vec<String>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct SdsRoot {
    #[serde(rename = "Datasheet", skip_serializing_if = "Option::is_none")]
    pub datasheet: Option<Datasheet>,
    #[serde(rename = "Identification", skip_serializing_if = "Option::is_none")]
    pub identification: Option<Identification>,
    #[serde(
        rename = "HazardIdentification",
        skip_serializing_if = "Option::is_none"
    )]
    pub hazard_identification: Option<HazardIdentification>,
    #[serde(rename = "Composition", skip_serializing_if = "Option::is_none")]
    pub composition: Option<Composition>,
    #[serde(rename = "FirstAidMeasures", skip_serializing_if = "Option::is_none")]
    pub first_aid_measures: Option<FirstAidMeasures>,
    #[serde(
        rename = "FireFightingMeasures",
        skip_serializing_if = "Option::is_none"
    )]
    pub fire_fighting_measures: Option<FireFightingMeasures>,
    #[serde(
        rename = "AccidentalReleaseMeasures",
        skip_serializing_if = "Option::is_none"
    )]
    pub accidental_release_measures: Option<AccidentalReleaseMeasures>,
    #[serde(rename = "HandlingAndStorage", skip_serializing_if = "Option::is_none")]
    pub handling_and_storage: Option<HandlingAndStorage>,
    #[serde(
        rename = "ExposureControlPersonalProtection",
        skip_serializing_if = "Option::is_none"
    )]
    pub exposure_control_personal_protection: Option<ExposureControlPersonalProtection>,
    #[serde(
        rename = "PhysicalChemicalProperties",
        skip_serializing_if = "Option::is_none"
    )]
    pub physical_chemical_properties: Option<PhysicalChemicalProperties>,
    #[serde(
        rename = "StabilityReactivity",
        skip_serializing_if = "Option::is_none"
    )]
    pub stability_reactivity: Option<StabilityReactivity>,
    #[serde(
        rename = "ToxicologicalInformation",
        skip_serializing_if = "Option::is_none"
    )]
    pub toxicological_information: Option<Vec<ToxicologicalInformation>>,
    #[serde(
        rename = "EcologicalInformation",
        skip_serializing_if = "Option::is_none"
    )]
    pub ecological_information: Option<Vec<EcologicalInformation>>,
    #[serde(
        rename = "DisposalConsiderations",
        skip_serializing_if = "Option::is_none"
    )]
    pub disposal_considerations: Option<DisposalConsiderations>,
    #[serde(
        rename = "TransportInformation",
        skip_serializing_if = "Option::is_none"
    )]
    pub transport_information: Option<TransportInformation>,
    #[serde(
        rename = "RegulatoryInformation",
        skip_serializing_if = "Option::is_none"
    )]
    pub regulatory_information: Option<RegulatoryInformation>,
    #[serde(rename = "OtherInformation", skip_serializing_if = "Option::is_none")]
    pub other_information: Option<OtherInformation>,
}
