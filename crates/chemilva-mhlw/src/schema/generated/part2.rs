use serde::{Deserialize, Serialize};

use super::*;

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct FirstAidMeasuresExposureRouteFirstAidEye {
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct FirstAidMeasuresExposureRouteFirstAidIngestion {
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct FirstAidMeasuresExposureRouteFirstAidInhalation {
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct FirstAidMeasuresExposureRouteFirstAidSkin {
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct FirstAidMeasuresInformationToHealthProfessionals {
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
    #[serde(
        rename = "AcuteSymptomsAndEffects",
        skip_serializing_if = "Option::is_none"
    )]
    pub acute_symptoms_and_effects:
        Option<FirstAidMeasuresInformationToHealthProfessionalsAcuteSymptomsAndEffects>,
    #[serde(
        rename = "DelayedSymptomsAndEffects",
        skip_serializing_if = "Option::is_none"
    )]
    pub delayed_symptoms_and_effects:
        Option<FirstAidMeasuresInformationToHealthProfessionalsDelayedSymptomsAndEffects>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct FirstAidMeasuresInformationToHealthProfessionalsAcuteSymptomsAndEffects {
    #[serde(rename = "FirstAidInhalation", skip_serializing_if = "Option::is_none")]
    pub first_aid_inhalation: Option<Vec<String>>,
    #[serde(rename = "FirstAidEye", skip_serializing_if = "Option::is_none")]
    pub first_aid_eye: Option<Vec<String>>,
    #[serde(rename = "FirstAidSkin", skip_serializing_if = "Option::is_none")]
    pub first_aid_skin: Option<Vec<String>>,
    #[serde(rename = "FirstAidIngestion", skip_serializing_if = "Option::is_none")]
    pub first_aid_ingestion: Option<Vec<String>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct FirstAidMeasuresInformationToHealthProfessionalsDelayedSymptomsAndEffects {
    #[serde(rename = "FirstAidInhalation", skip_serializing_if = "Option::is_none")]
    pub first_aid_inhalation: Option<Vec<String>>,
    #[serde(rename = "FirstAidEye", skip_serializing_if = "Option::is_none")]
    pub first_aid_eye: Option<Vec<String>>,
    #[serde(rename = "FirstAidSkin", skip_serializing_if = "Option::is_none")]
    pub first_aid_skin: Option<Vec<String>>,
    #[serde(rename = "FirstAidIngestion", skip_serializing_if = "Option::is_none")]
    pub first_aid_ingestion: Option<Vec<String>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct FirstAidMeasuresMedicalAttentionAndSpecialTreatmentNeeded {
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HandlingAndStorage {
    #[serde(rename = "SafeHandling", skip_serializing_if = "Option::is_none")]
    pub safe_handling: Option<HandlingAndStorageSafeHandling>,
    #[serde(rename = "Storage", skip_serializing_if = "Option::is_none")]
    pub storage: Option<HandlingAndStorageStorage>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HandlingAndStorageSafeHandling {
    #[serde(
        rename = "TechnicalMeasuresAndStorageConditions",
        skip_serializing_if = "Option::is_none"
    )]
    pub technical_measures_and_storage_conditions:
        Option<HandlingAndStorageSafeHandlingTechnicalMeasuresAndStorageConditions>,
    #[serde(
        rename = "HandlingPrecautions",
        skip_serializing_if = "Option::is_none"
    )]
    pub handling_precautions: Option<String>,
    #[serde(rename = "AvoidContact", skip_serializing_if = "Option::is_none")]
    pub avoid_contact: Option<String>,
    #[serde(rename = "HygienicMeasures", skip_serializing_if = "Option::is_none")]
    pub hygienic_measures: Option<String>,
    #[serde(
        rename = "AdditionalProcessingHazards",
        skip_serializing_if = "Option::is_none"
    )]
    pub additional_processing_hazards: Option<String>,
    #[serde(
        rename = "FoodHygieneRegulations",
        skip_serializing_if = "Option::is_none"
    )]
    pub food_hygiene_regulations: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HandlingAndStorageSafeHandlingTechnicalMeasuresAndStorageConditions {
    #[serde(rename = "ProtectiveMeasures", skip_serializing_if = "Option::is_none")]
    pub protective_measures: Option<String>,
    #[serde(
        rename = "MeasuresToPreventFire",
        skip_serializing_if = "Option::is_none"
    )]
    pub measures_to_prevent_fire: Option<String>,
    #[serde(
        rename = "GeneralOccupationalHygiene",
        skip_serializing_if = "Option::is_none"
    )]
    pub general_occupational_hygiene: Option<String>,
    #[serde(
        rename = "VentilationCondition",
        skip_serializing_if = "Option::is_none"
    )]
    pub ventilation_condition: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HandlingAndStorageStorage {
    #[serde(
        rename = "ConditionsForSafeStorage",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_storage_conditions_opt"
    )]
    pub conditions_for_safe_storage: Option<HandlingAndStorageStorageConditionsForSafeStorage>,
    #[serde(rename = "PackagingContainer", skip_serializing_if = "Option::is_none")]
    pub packaging_container: Option<String>,
    #[serde(rename = "SpecificEndUses", skip_serializing_if = "Option::is_none")]
    pub specific_end_uses: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HandlingAndStorageStorageConditionsForSafeStorage {
    #[serde(
        rename = "TechnicalMeasuresAndStorageConditions",
        skip_serializing_if = "Option::is_none"
    )]
    pub technical_measures_and_storage_conditions: Option<String>,
    #[serde(rename = "ConditionsToAvoid", skip_serializing_if = "Option::is_none")]
    pub conditions_to_avoid: Option<String>,
    #[serde(rename = "Conditions", skip_serializing_if = "Option::is_none")]
    pub conditions: Option<HandlingAndStorageStorageConditionsForSafeStorageConditions>,
    #[serde(rename = "StoragePrecautions", skip_serializing_if = "Option::is_none")]
    pub storage_precautions: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HandlingAndStorageStorageConditionsForSafeStorageConditions {
    #[serde(
        rename = "MaximumStoragePeriod",
        skip_serializing_if = "Option::is_none"
    )]
    pub maximum_storage_period: Option<String>,
    #[serde(rename = "StorageTemperature", skip_serializing_if = "Option::is_none")]
    pub storage_temperature: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HazardIdentification {
    #[serde(rename = "Classification", skip_serializing_if = "Option::is_none")]
    pub classification: Option<HazardIdentificationClassification>,
    #[serde(rename = "HazardLabelling", skip_serializing_if = "Option::is_none")]
    pub hazard_labelling: Option<HazardIdentificationHazardLabelling>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HazardIdentificationClassification {
    #[serde(
        rename = "PhysicochemicalEffect",
        skip_serializing_if = "Option::is_none"
    )]
    pub physicochemical_effect: Option<HazardIdentificationClassificationPhysicochemicalEffect>,
    #[serde(rename = "HealthEffect", skip_serializing_if = "Option::is_none")]
    pub health_effect: Option<HazardIdentificationClassificationHealthEffect>,
    #[serde(
        rename = "EnvironmentalEffect",
        skip_serializing_if = "Option::is_none"
    )]
    pub environmental_effect: Option<HazardIdentificationClassificationEnvironmentalEffect>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HazardIdentificationClassificationEnvironmentalEffect {
    #[serde(
        rename = "AquaticToxicityAcute",
        skip_serializing_if = "Option::is_none"
    )]
    pub aquatic_toxicity_acute: Option<String>,
    #[serde(
        rename = "AquaticToxicityChronic",
        skip_serializing_if = "Option::is_none"
    )]
    pub aquatic_toxicity_chronic: Option<String>,
    #[serde(
        rename = "HazardousOzoneLayer",
        skip_serializing_if = "Option::is_none"
    )]
    pub hazardous_ozone_layer: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HazardIdentificationClassificationHealthEffect {
    #[serde(rename = "AcuteToxicityOral", skip_serializing_if = "Option::is_none")]
    pub acute_toxicity_oral: Option<String>,
    #[serde(
        rename = "AcuteToxicityDermal",
        skip_serializing_if = "Option::is_none"
    )]
    pub acute_toxicity_dermal: Option<String>,
    #[serde(
        rename = "AcuteToxicityInhalationGas",
        skip_serializing_if = "Option::is_none"
    )]
    pub acute_toxicity_inhalation_gas: Option<String>,
    #[serde(
        rename = "AcuteToxicityInhalationVapour",
        skip_serializing_if = "Option::is_none"
    )]
    pub acute_toxicity_inhalation_vapour: Option<String>,
    #[serde(
        rename = "AcuteToxicityInhalationDustOrMist",
        skip_serializing_if = "Option::is_none"
    )]
    pub acute_toxicity_inhalation_dust_or_mist: Option<String>,
    #[serde(
        rename = "SkinCorrosionIrritation",
        skip_serializing_if = "Option::is_none"
    )]
    pub skin_corrosion_irritation: Option<String>,
    #[serde(
        rename = "EyeDamageOrIrritation",
        skip_serializing_if = "Option::is_none"
    )]
    pub eye_damage_or_irritation: Option<String>,
    #[serde(
        rename = "RespiratorySensitisation",
        skip_serializing_if = "Option::is_none"
    )]
    pub respiratory_sensitisation: Option<String>,
    #[serde(rename = "SkinSensitisation", skip_serializing_if = "Option::is_none")]
    pub skin_sensitisation: Option<String>,
    #[serde(
        rename = "GermCellMutagenicity",
        skip_serializing_if = "Option::is_none"
    )]
    pub germ_cell_mutagenicity: Option<String>,
    #[serde(rename = "Carcinogenicity", skip_serializing_if = "Option::is_none")]
    pub carcinogenicity: Option<String>,
    #[serde(
        rename = "ReproductiveToxicity",
        skip_serializing_if = "Option::is_none"
    )]
    pub reproductive_toxicity:
        Option<HazardIdentificationClassificationHealthEffectReproductiveToxicity>,
    #[serde(
        rename = "SpecificTargetOrganSE",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_stoase_opt"
    )]
    pub specific_target_organ_se:
        Option<Vec<HazardIdentificationClassificationHealthEffectSpecificTargetOrganSE>>,
    #[serde(
        rename = "SpecificTargetOrganRE",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_stoare_opt"
    )]
    pub specific_target_organ_re:
        Option<Vec<HazardIdentificationClassificationHealthEffectSpecificTargetOrganRE>>,
    #[serde(rename = "AspirationHazard", skip_serializing_if = "Option::is_none")]
    pub aspiration_hazard: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HazardIdentificationClassificationHealthEffectReproductiveToxicity {
    #[serde(rename = "Category", skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
    #[serde(rename = "Lactation", skip_serializing_if = "Option::is_none")]
    pub lactation: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HazardIdentificationClassificationHealthEffectSpecificTargetOrganRE {
    #[serde(rename = "Category", skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
    #[serde(rename = "TargetOrgan", skip_serializing_if = "Option::is_none")]
    pub target_organ: Option<Vec<String>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HazardIdentificationClassificationHealthEffectSpecificTargetOrganSE {
    #[serde(rename = "Category", skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
    #[serde(rename = "TargetOrgan", skip_serializing_if = "Option::is_none")]
    pub target_organ: Option<Vec<String>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HazardIdentificationClassificationPhysicochemicalEffect {
    #[serde(rename = "Explosives", skip_serializing_if = "Option::is_none")]
    pub explosives: Option<String>,
    #[serde(rename = "FlammableGases", skip_serializing_if = "Option::is_none")]
    pub flammable_gases: Option<String>,
    #[serde(rename = "FlammableAerosols", skip_serializing_if = "Option::is_none")]
    pub flammable_aerosols: Option<String>,
    #[serde(rename = "OxidisingGases", skip_serializing_if = "Option::is_none")]
    pub oxidising_gases: Option<String>,
    #[serde(rename = "GasesUnderPressure", skip_serializing_if = "Option::is_none")]
    pub gases_under_pressure: Option<String>,
    #[serde(rename = "FlammableLiquids", skip_serializing_if = "Option::is_none")]
    pub flammable_liquids: Option<String>,
    #[serde(rename = "FlammableSolids", skip_serializing_if = "Option::is_none")]
    pub flammable_solids: Option<String>,
    #[serde(
        rename = "SelfreactiveSubstancesAndMixtures",
        skip_serializing_if = "Option::is_none"
    )]
    pub selfreactive_substances_and_mixtures: Option<String>,
    #[serde(rename = "PyrophoricLiquids", skip_serializing_if = "Option::is_none")]
    pub pyrophoric_liquids: Option<String>,
    #[serde(rename = "PyrophoricSolids", skip_serializing_if = "Option::is_none")]
    pub pyrophoric_solids: Option<String>,
    #[serde(
        rename = "SelfheatingSubstancesAndMixtures",
        skip_serializing_if = "Option::is_none"
    )]
    pub selfheating_substances_and_mixtures: Option<String>,
    #[serde(
        rename = "SubstancesWhichInContactWithWaterEmitFlammableGases",
        skip_serializing_if = "Option::is_none"
    )]
    pub substances_which_in_contact_with_water_emit_flammable_gases: Option<String>,
    #[serde(rename = "OxidisingLiquids", skip_serializing_if = "Option::is_none")]
    pub oxidising_liquids: Option<String>,
    #[serde(rename = "OxidisingSolids", skip_serializing_if = "Option::is_none")]
    pub oxidising_solids: Option<String>,
    #[serde(rename = "OrganicPeroxides", skip_serializing_if = "Option::is_none")]
    pub organic_peroxides: Option<String>,
    #[serde(rename = "CorrosiveToMetals", skip_serializing_if = "Option::is_none")]
    pub corrosive_to_metals: Option<String>,
    #[serde(
        rename = "DesensitizedExplosives",
        skip_serializing_if = "Option::is_none"
    )]
    pub desensitized_explosives: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HazardIdentificationHazardLabelling {
    #[serde(rename = "HazardPictogram", skip_serializing_if = "Option::is_none")]
    pub hazard_pictogram: Option<Vec<String>>,
    #[serde(rename = "SignalWord", skip_serializing_if = "Option::is_none")]
    pub signal_word: Option<String>,
    #[serde(rename = "HazardStatement", skip_serializing_if = "Option::is_none")]
    pub hazard_statement: Option<Vec<HazardIdentificationHazardLabellingHazardStatement>>,
    #[serde(
        rename = "PrecautionaryStatements",
        skip_serializing_if = "Option::is_none"
    )]
    pub precautionary_statements:
        Option<HazardIdentificationHazardLabellingPrecautionaryStatements>,
    #[serde(rename = "OtherHazardsInfo", skip_serializing_if = "Option::is_none")]
    pub other_hazards_info: Option<HazardIdentificationHazardLabellingOtherHazardsInfo>,
    #[serde(
        rename = "SignificantIndicatorsAndEmergencyOverview",
        skip_serializing_if = "Option::is_none"
    )]
    pub significant_indicators_and_emergency_overview:
        Option<HazardIdentificationHazardLabellingSignificantIndicatorsAndEmergencyOverview>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HazardIdentificationHazardLabellingHazardStatement {
    #[serde(
        rename = "HazardStatementCode",
        skip_serializing_if = "Option::is_none"
    )]
    pub hazard_statement_code: Option<String>,
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HazardIdentificationHazardLabellingOtherHazardsInfo {
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
    #[serde(
        rename = "PhysicochemicalEffect",
        skip_serializing_if = "Option::is_none"
    )]
    pub physicochemical_effect: Option<String>,
    #[serde(rename = "HealthEffect", skip_serializing_if = "Option::is_none")]
    pub health_effect: Option<String>,
    #[serde(
        rename = "EnvironmentalEffect",
        skip_serializing_if = "Option::is_none"
    )]
    pub environmental_effect: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HazardIdentificationHazardLabellingPrecautionaryStatements {
    #[serde(rename = "Prevention", skip_serializing_if = "Option::is_none")]
    pub prevention:
        Option<Vec<HazardIdentificationHazardLabellingPrecautionaryStatementsPrevention>>,
    #[serde(rename = "Response", skip_serializing_if = "Option::is_none")]
    pub response: Option<Vec<HazardIdentificationHazardLabellingPrecautionaryStatementsResponse>>,
    #[serde(rename = "Storage", skip_serializing_if = "Option::is_none")]
    pub storage: Option<Vec<HazardIdentificationHazardLabellingPrecautionaryStatementsStorage>>,
    #[serde(rename = "Disposal", skip_serializing_if = "Option::is_none")]
    pub disposal: Option<Vec<HazardIdentificationHazardLabellingPrecautionaryStatementsDisposal>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HazardIdentificationHazardLabellingPrecautionaryStatementsDisposal {
    #[serde(
        rename = "PrecautionaryStatementCode",
        skip_serializing_if = "Option::is_none"
    )]
    pub precautionary_statement_code: Option<String>,
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HazardIdentificationHazardLabellingPrecautionaryStatementsPrevention {
    #[serde(
        rename = "PrecautionaryStatementCode",
        skip_serializing_if = "Option::is_none"
    )]
    pub precautionary_statement_code: Option<String>,
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HazardIdentificationHazardLabellingPrecautionaryStatementsResponse {
    #[serde(
        rename = "PrecautionaryStatementCode",
        skip_serializing_if = "Option::is_none"
    )]
    pub precautionary_statement_code: Option<String>,
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HazardIdentificationHazardLabellingPrecautionaryStatementsStorage {
    #[serde(
        rename = "PrecautionaryStatementCode",
        skip_serializing_if = "Option::is_none"
    )]
    pub precautionary_statement_code: Option<String>,
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct HazardIdentificationHazardLabellingSignificantIndicatorsAndEmergencyOverview {
    #[serde(
        rename = "SignificantIndicators",
        skip_serializing_if = "Option::is_none"
    )]
    pub significant_indicators: Option<String>,
    #[serde(rename = "EmergencyOverview", skip_serializing_if = "Option::is_none")]
    pub emergency_overview: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct Identification {
    #[serde(
        rename = "TradeProductIdentity",
        skip_serializing_if = "Option::is_none"
    )]
    pub trade_product_identity: Option<IdentificationTradeProductIdentity>,
    #[serde(rename = "SpecificationNo", skip_serializing_if = "Option::is_none")]
    pub specification_no: Option<Vec<String>>,
    #[serde(
        rename = "SupplierInformation",
        skip_serializing_if = "Option::is_none"
    )]
    pub supplier_information: Option<IdentificationSupplierInformation>,
    #[serde(
        rename = "UseAndUseAdvisedAgainst",
        skip_serializing_if = "Option::is_none"
    )]
    pub use_and_use_advised_against: Option<IdentificationUseAndUseAdvisedAgainst>,
    #[serde(
        rename = "DomesticManufacturerInformation",
        skip_serializing_if = "Option::is_none"
    )]
    pub domestic_manufacturer_information: Option<IdentificationDomesticManufacturerInformation>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct IdentificationDomesticManufacturerInformation {
    #[serde(rename = "CompanyName", skip_serializing_if = "Option::is_none")]
    pub company_name: Option<String>,
    #[serde(rename = "Department", skip_serializing_if = "Option::is_none")]
    pub department: Option<String>,
    #[serde(rename = "Name", skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    #[serde(rename = "PostCode", skip_serializing_if = "Option::is_none")]
    pub post_code: Option<String>,
    #[serde(rename = "Address", skip_serializing_if = "Option::is_none")]
    pub address: Option<String>,
    #[serde(rename = "Phone", skip_serializing_if = "Option::is_none")]
    pub phone: Option<String>,
    #[serde(rename = "WorkingHours", skip_serializing_if = "Option::is_none")]
    pub working_hours: Option<String>,
    #[serde(rename = "Fax", skip_serializing_if = "Option::is_none")]
    pub fax: Option<String>,
    #[serde(rename = "Email", skip_serializing_if = "Option::is_none")]
    pub email: Option<String>,
    #[serde(rename = "CompanyUrl", skip_serializing_if = "Option::is_none")]
    pub company_url: Option<String>,
    #[serde(rename = "EmergencyContact", skip_serializing_if = "Option::is_none")]
    pub emergency_contact:
        Option<Vec<IdentificationDomesticManufacturerInformationEmergencyContact>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct IdentificationDomesticManufacturerInformationEmergencyContact {
    #[serde(rename = "CompanyName", skip_serializing_if = "Option::is_none")]
    pub company_name: Option<String>,
    #[serde(rename = "Department", skip_serializing_if = "Option::is_none")]
    pub department: Option<String>,
    #[serde(rename = "Name", skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    #[serde(rename = "PostCode", skip_serializing_if = "Option::is_none")]
    pub post_code: Option<String>,
    #[serde(rename = "Address", skip_serializing_if = "Option::is_none")]
    pub address: Option<String>,
    #[serde(rename = "Phone", skip_serializing_if = "Option::is_none")]
    pub phone: Option<String>,
    #[serde(rename = "WorkingHours", skip_serializing_if = "Option::is_none")]
    pub working_hours: Option<String>,
    #[serde(rename = "Fax", skip_serializing_if = "Option::is_none")]
    pub fax: Option<String>,
    #[serde(rename = "Email", skip_serializing_if = "Option::is_none")]
    pub email: Option<String>,
    #[serde(rename = "CompanyUrl", skip_serializing_if = "Option::is_none")]
    pub company_url: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct IdentificationSupplierInformation {
    #[serde(rename = "CompanyName", skip_serializing_if = "Option::is_none")]
    pub company_name: Option<String>,
    #[serde(rename = "Department", skip_serializing_if = "Option::is_none")]
    pub department: Option<String>,
    #[serde(rename = "Name", skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    #[serde(rename = "PostCode", skip_serializing_if = "Option::is_none")]
    pub post_code: Option<String>,
    #[serde(rename = "Address", skip_serializing_if = "Option::is_none")]
    pub address: Option<String>,
    #[serde(rename = "Phone", skip_serializing_if = "Option::is_none")]
    pub phone: Option<String>,
    #[serde(rename = "WorkingHours", skip_serializing_if = "Option::is_none")]
    pub working_hours: Option<String>,
    #[serde(rename = "Fax", skip_serializing_if = "Option::is_none")]
    pub fax: Option<String>,
    #[serde(rename = "Email", skip_serializing_if = "Option::is_none")]
    pub email: Option<String>,
    #[serde(rename = "CompanyUrl", skip_serializing_if = "Option::is_none")]
    pub company_url: Option<String>,
    #[serde(rename = "EmergencyContact", skip_serializing_if = "Option::is_none")]
    pub emergency_contact: Option<Vec<IdentificationSupplierInformationEmergencyContact>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct IdentificationSupplierInformationEmergencyContact {
    #[serde(rename = "CompanyName", skip_serializing_if = "Option::is_none")]
    pub company_name: Option<String>,
    #[serde(rename = "Department", skip_serializing_if = "Option::is_none")]
    pub department: Option<String>,
    #[serde(rename = "Name", skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    #[serde(rename = "PostCode", skip_serializing_if = "Option::is_none")]
    pub post_code: Option<String>,
    #[serde(rename = "Address", skip_serializing_if = "Option::is_none")]
    pub address: Option<String>,
    #[serde(rename = "Phone", skip_serializing_if = "Option::is_none")]
    pub phone: Option<String>,
    #[serde(rename = "WorkingHours", skip_serializing_if = "Option::is_none")]
    pub working_hours: Option<String>,
    #[serde(rename = "Fax", skip_serializing_if = "Option::is_none")]
    pub fax: Option<String>,
    #[serde(rename = "Email", skip_serializing_if = "Option::is_none")]
    pub email: Option<String>,
    #[serde(rename = "CompanyUrl", skip_serializing_if = "Option::is_none")]
    pub company_url: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct IdentificationTradeProductIdentity {
    #[serde(rename = "TradeNameJP", skip_serializing_if = "Option::is_none")]
    pub trade_name_jp: Option<String>,
    #[serde(rename = "TradeNameEN", skip_serializing_if = "Option::is_none")]
    pub trade_name_en: Option<String>,
    #[serde(rename = "OtherName", skip_serializing_if = "Option::is_none")]
    pub other_name: Option<Vec<String>>,
    #[serde(rename = "ProductNoUser", skip_serializing_if = "Option::is_none")]
    pub product_no_user: Option<Vec<String>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct IdentificationUseAndUseAdvisedAgainst {
    #[serde(rename = "Use", skip_serializing_if = "Option::is_none")]
    pub r#use: Option<Vec<String>>,
    #[serde(rename = "UseAdvisedAgainst", skip_serializing_if = "Option::is_none")]
    pub use_advised_against: Option<Vec<String>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct OtherInformation {
    #[serde(rename = "RelatedDocuments", skip_serializing_if = "Option::is_none")]
    pub related_documents: Option<String>,
    #[serde(
        rename = "RevisionInformation",
        skip_serializing_if = "Option::is_none"
    )]
    pub revision_information: Option<Vec<OtherInformationRevisionInformation>>,
    #[serde(rename = "Desclaimer", skip_serializing_if = "Option::is_none")]
    pub desclaimer: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct OtherInformationRevisionInformation {
    #[serde(rename = "LastUpdateDate", skip_serializing_if = "Option::is_none")]
    pub last_update_date: Option<String>,
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalProperties {
    #[serde(
        rename = "BasePhysicalChemicalProperties",
        skip_serializing_if = "Option::is_none"
    )]
    pub base_physical_chemical_properties:
        Option<PhysicalChemicalPropertiesBasePhysicalChemicalProperties>,
    #[serde(
        rename = "MeltingPointRelated",
        skip_serializing_if = "Option::is_none"
    )]
    pub melting_point_related: Option<Vec<PhysicalChemicalPropertiesMeltingPointRelated>>,
    #[serde(
        rename = "BoilingPointRelated",
        skip_serializing_if = "Option::is_none"
    )]
    pub boiling_point_related: Option<Vec<PhysicalChemicalPropertiesBoilingPointRelated>>,
    #[serde(
        rename = "Flammability",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_vec_string_or_obj_opt"
    )]
    pub flammability: Option<Vec<String>>,
    #[serde(rename = "ExplosionLimit", skip_serializing_if = "Option::is_none")]
    pub explosion_limit: Option<Vec<PhysicalChemicalPropertiesExplosionLimit>>,
    #[serde(rename = "FlashPoint", skip_serializing_if = "Option::is_none")]
    pub flash_point: Option<Vec<PhysicalChemicalPropertiesFlashPoint>>,
    #[serde(
        rename = "AutoignitionTemperature",
        skip_serializing_if = "Option::is_none"
    )]
    pub autoignition_temperature: Option<Vec<PhysicalChemicalPropertiesAutoignitionTemperature>>,
    #[serde(
        rename = "DecompositionTemperature",
        skip_serializing_if = "Option::is_none"
    )]
    pub decomposition_temperature: Option<Vec<PhysicalChemicalPropertiesDecompositionTemperature>>,
    #[serde(rename = "PhValue", skip_serializing_if = "Option::is_none")]
    pub ph_value: Option<Vec<PhysicalChemicalPropertiesPhValue>>,
    #[serde(rename = "DynamicViscosity", skip_serializing_if = "Option::is_none")]
    pub dynamic_viscosity: Option<Vec<PhysicalChemicalPropertiesDynamicViscosity>>,
    #[serde(rename = "Solubilities", skip_serializing_if = "Option::is_none")]
    pub solubilities: Option<PhysicalChemicalPropertiesSolubilities>,
    #[serde(
        rename = "PartitionCoefficient",
        skip_serializing_if = "Option::is_none"
    )]
    pub partition_coefficient: Option<Vec<PhysicalChemicalPropertiesPartitionCoefficient>>,
    #[serde(rename = "VapourPressure", skip_serializing_if = "Option::is_none")]
    pub vapour_pressure: Option<Vec<PhysicalChemicalPropertiesVapourPressure>>,
    #[serde(rename = "Densities", skip_serializing_if = "Option::is_none")]
    pub densities: Option<Vec<PhysicalChemicalPropertiesDensities>>,
    #[serde(
        rename = "RelativeVapourDensity",
        skip_serializing_if = "Option::is_none"
    )]
    pub relative_vapour_density: Option<Vec<PhysicalChemicalPropertiesRelativeVapourDensity>>,
    #[serde(rename = "ParticleSize", skip_serializing_if = "Option::is_none")]
    pub particle_size: Option<PhysicalChemicalPropertiesParticleSize>,
    #[serde(rename = "Radioactivity", skip_serializing_if = "Option::is_none")]
    pub radioactivity: Option<Vec<PhysicalChemicalPropertiesRadioactivity>>,
    #[serde(rename = "BulkDensity", skip_serializing_if = "Option::is_none")]
    pub bulk_density: Option<Vec<PhysicalChemicalPropertiesBulkDensity>>,
    #[serde(rename = "BurningPersistence", skip_serializing_if = "Option::is_none")]
    pub burning_persistence: Option<Vec<PhysicalChemicalPropertiesBurningPersistence>>,
    #[serde(
        rename = "OtherPhysicalChemicalProperty",
        skip_serializing_if = "Option::is_none"
    )]
    pub other_physical_chemical_property:
        Option<Vec<PhysicalChemicalPropertiesOtherPhysicalChemicalProperty>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesAutoignitionTemperature {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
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
pub struct PhysicalChemicalPropertiesBasePhysicalChemicalProperties {
    #[serde(rename = "PhysicalState", skip_serializing_if = "Option::is_none")]
    pub physical_state: Option<String>,
    #[serde(rename = "Colour", skip_serializing_if = "Option::is_none")]
    pub colour: Option<String>,
    #[serde(rename = "Odour", skip_serializing_if = "Option::is_none")]
    pub odour: Option<String>,
    #[serde(rename = "OdourThreshold", skip_serializing_if = "Option::is_none")]
    pub odour_threshold:
        Option<PhysicalChemicalPropertiesBasePhysicalChemicalPropertiesOdourThreshold>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesBasePhysicalChemicalPropertiesOdourThreshold {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesBoilingPointRelated {
    #[serde(rename = "ItemName", skip_serializing_if = "Option::is_none")]
    pub item_name: Option<String>,
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
    #[serde(rename = "Condition", skip_serializing_if = "Option::is_none")]
    pub condition: Option<PhysicalChemicalPropertiesBoilingPointRelatedCondition>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesBoilingPointRelatedCondition {
    #[serde(rename = "PressureValue", skip_serializing_if = "Option::is_none")]
    pub pressure_value: Option<f64>,
    #[serde(rename = "Unit", skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    #[serde(rename = "OtherCondition", skip_serializing_if = "Option::is_none")]
    pub other_condition: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesBulkDensity {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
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
pub struct PhysicalChemicalPropertiesBurningPersistence {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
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
pub struct PhysicalChemicalPropertiesDecompositionTemperature {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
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
pub struct PhysicalChemicalPropertiesDensities {
    #[serde(rename = "ItemName", skip_serializing_if = "Option::is_none")]
    pub item_name: Option<String>,
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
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
pub struct PhysicalChemicalPropertiesDynamicViscosity {
    #[serde(rename = "ItemName", skip_serializing_if = "Option::is_none")]
    pub item_name: Option<String>,
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
    #[serde(rename = "Condition", skip_serializing_if = "Option::is_none")]
    pub condition: Option<PhysicalChemicalPropertiesDynamicViscosityCondition>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesDynamicViscosityCondition {
    #[serde(rename = "Temperature", skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    #[serde(rename = "Unit", skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    #[serde(rename = "OtherCondition", skip_serializing_if = "Option::is_none")]
    pub other_condition: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesExplosionLimit {
    #[serde(rename = "ItemName", skip_serializing_if = "Option::is_none")]
    pub item_name: Option<String>,
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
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
pub struct PhysicalChemicalPropertiesFlashPoint {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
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
pub struct PhysicalChemicalPropertiesMeltingPointRelated {
    #[serde(rename = "ItemName", skip_serializing_if = "Option::is_none")]
    pub item_name: Option<String>,
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
    #[serde(rename = "Condition", skip_serializing_if = "Option::is_none")]
    pub condition: Option<PhysicalChemicalPropertiesMeltingPointRelatedCondition>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesMeltingPointRelatedCondition {
    #[serde(rename = "PressureValue", skip_serializing_if = "Option::is_none")]
    pub pressure_value: Option<f64>,
    #[serde(rename = "Unit", skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    #[serde(rename = "OtherCondition", skip_serializing_if = "Option::is_none")]
    pub other_condition: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesOtherPhysicalChemicalProperty {
    #[serde(rename = "ItemName", skip_serializing_if = "Option::is_none")]
    pub item_name: Option<String>,
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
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
pub struct PhysicalChemicalPropertiesParticleSize {
    #[serde(rename = "ItemName", skip_serializing_if = "Option::is_none")]
    pub item_name: Option<Vec<PhysicalChemicalPropertiesParticleSizeItemName>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesParticleSizeItemName {
    #[serde(rename = "ItemName", skip_serializing_if = "Option::is_none")]
    pub item_name: Option<String>,
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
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
pub struct PhysicalChemicalPropertiesPartitionCoefficient {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
    #[serde(rename = "Condition", skip_serializing_if = "Option::is_none")]
    pub condition: Option<PhysicalChemicalPropertiesPartitionCoefficientCondition>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesPartitionCoefficientCondition {
    #[serde(rename = "Temperature", skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    #[serde(rename = "Unit", skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    #[serde(rename = "OtherCondition", skip_serializing_if = "Option::is_none")]
    pub other_condition: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesPhValue {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
    #[serde(rename = "Condition", skip_serializing_if = "Option::is_none")]
    pub condition: Option<PhysicalChemicalPropertiesPhValueCondition>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesPhValueCondition {
    #[serde(rename = "Temperature", skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    #[serde(rename = "Unit", skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    #[serde(rename = "OtherCondition", skip_serializing_if = "Option::is_none")]
    pub other_condition: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesRadioactivity {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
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
pub struct PhysicalChemicalPropertiesRelativeVapourDensity {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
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
pub struct PhysicalChemicalPropertiesSolubilities {
    #[serde(rename = "WaterSolubility", skip_serializing_if = "Option::is_none")]
    pub water_solubility: Option<Vec<PhysicalChemicalPropertiesSolubilitiesWaterSolubility>>,
    #[serde(rename = "OtherSolubility", skip_serializing_if = "Option::is_none")]
    pub other_solubility: Option<Vec<PhysicalChemicalPropertiesSolubilitiesOtherSolubility>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesSolubilitiesOtherSolubility {
    #[serde(rename = "Solvent", skip_serializing_if = "Option::is_none")]
    pub solvent: Option<String>,
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
    #[serde(rename = "Condition", skip_serializing_if = "Option::is_none")]
    pub condition: Option<PhysicalChemicalPropertiesSolubilitiesOtherSolubilityCondition>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesSolubilitiesOtherSolubilityCondition {
    #[serde(rename = "Temperature", skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    #[serde(rename = "Unit", skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    #[serde(rename = "OtherCondition", skip_serializing_if = "Option::is_none")]
    pub other_condition: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct PhysicalChemicalPropertiesSolubilitiesWaterSolubility {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
    #[serde(rename = "Condition", skip_serializing_if = "Option::is_none")]
    pub condition: Option<PhysicalChemicalPropertiesSolubilitiesWaterSolubilityCondition>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}
