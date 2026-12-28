use serde::{Deserialize, Serialize};

use super::*;

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct AdditionalInfo {
    #[serde(rename = "ItemName", skip_serializing_if = "Option::is_none")]
    pub item_name: Option<String>,
    /// Accepts both a bare string and an array of strings from LLM output.
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_vec_string_opt"
    )]
    pub full_text: Option<Vec<String>>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct NumericRangeWithUnitAndQualifier {
    #[serde(rename = "ExactValue", skip_serializing_if = "Option::is_none")]
    pub exact_value: Option<NumericRangeWithUnitAndQualifierExactValue>,
    #[serde(rename = "UpperValue", skip_serializing_if = "Option::is_none")]
    pub upper_value: Option<NumericRangeWithUnitAndQualifierUpperValue>,
    #[serde(rename = "LowerValue", skip_serializing_if = "Option::is_none")]
    pub lower_value: Option<NumericRangeWithUnitAndQualifierLowerValue>,
    #[serde(rename = "Unit", skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct NumericRangeWithUnitAndQualifierExactValue {
    #[serde(rename = "ValueSymbol", skip_serializing_if = "Option::is_none")]
    pub value_symbol: Option<String>,
    #[serde(rename = "Value", skip_serializing_if = "Option::is_none")]
    pub value: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct NumericRangeWithUnitAndQualifierLowerValue {
    #[serde(rename = "ValueSymbol", skip_serializing_if = "Option::is_none")]
    pub value_symbol: Option<String>,
    #[serde(rename = "Value", skip_serializing_if = "Option::is_none")]
    pub value: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct NumericRangeWithUnitAndQualifierUpperValue {
    #[serde(rename = "ValueSymbol", skip_serializing_if = "Option::is_none")]
    pub value_symbol: Option<String>,
    #[serde(rename = "Value", skip_serializing_if = "Option::is_none")]
    pub value: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct SubstanceIdentifiers {
    #[serde(rename = "SubstanceNames", skip_serializing_if = "Option::is_none")]
    pub substance_names: Option<SubstanceIdentifiersSubstanceNames>,
    #[serde(rename = "CommonName", skip_serializing_if = "Option::is_none")]
    pub common_name: Option<SubstanceIdentifiersCommonName>,
    #[serde(rename = "SubstanceIdentity", skip_serializing_if = "Option::is_none")]
    pub substance_identity: Option<SubstanceIdentifiersSubstanceIdentity>,
    #[serde(rename = "CBI", skip_serializing_if = "Option::is_none")]
    pub cbi: Option<bool>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct SubstanceIdentifiersCommonName {
    #[serde(rename = "OtherName", skip_serializing_if = "Option::is_none")]
    pub other_name: Option<Vec<String>>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct SubstanceIdentifiersSubstanceIdentity {
    #[serde(rename = "CASno", skip_serializing_if = "Option::is_none")]
    pub ca_sno: Option<SubstanceIdentifiersSubstanceIdentityCASno>,
    #[serde(rename = "OtherNo", skip_serializing_if = "Option::is_none")]
    pub other_no: Option<Vec<SubstanceIdentifiersSubstanceIdentityOtherNo>>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct SubstanceIdentifiersSubstanceIdentityCASno {
    /// Accepts both a bare string and an array of strings from LLM output.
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
pub struct SubstanceIdentifiersSubstanceIdentityOtherNo {
    #[serde(rename = "IdentityName", skip_serializing_if = "Option::is_none")]
    pub identity_name: Option<String>,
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
pub struct SubstanceIdentifiersSubstanceNames {
    #[serde(rename = "IupacName", skip_serializing_if = "Option::is_none")]
    pub iupac_name: Option<String>,
    #[serde(rename = "CasInventoryName", skip_serializing_if = "Option::is_none")]
    pub cas_inventory_name: Option<String>,
    #[serde(rename = "GenericName", skip_serializing_if = "Option::is_none")]
    pub generic_name: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct EcotoxicityTestInfo {
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
    #[serde(rename = "TestGuidline", skip_serializing_if = "Option::is_none")]
    pub test_guidline: Option<String>,
    #[serde(rename = "GLP", skip_serializing_if = "Option::is_none")]
    pub glp: Option<String>,
    #[serde(rename = "Species", skip_serializing_if = "Option::is_none")]
    pub species: Option<String>,
    #[serde(rename = "TestDuration", skip_serializing_if = "Option::is_none")]
    pub test_duration: Option<String>,
    #[serde(rename = "Result", skip_serializing_if = "Option::is_none")]
    pub result: Option<String>,
    #[serde(rename = "Dose/Concentration", skip_serializing_if = "Option::is_none")]
    pub dose_concentration: Option<f64>,
    #[serde(rename = "Unit", skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    #[serde(rename = "TestReference", skip_serializing_if = "Option::is_none")]
    pub test_reference: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct GazetteNo {
    #[serde(rename = "CSCL", skip_serializing_if = "Option::is_none")]
    pub cscl: Option<GazetteNoCSCL>,
    #[serde(rename = "ISHA", skip_serializing_if = "Option::is_none")]
    pub isha: Option<GazetteNoISHA>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct GazetteNoCSCL {
    #[serde(rename = "CsclGazetteNo", skip_serializing_if = "Option::is_none")]
    pub cscl_gazette_no: Option<Vec<String>>,
    #[serde(rename = "Classification", skip_serializing_if = "Option::is_none")]
    pub classification: Option<Vec<GazetteNoCSCLClassification>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct GazetteNoCSCLClassification {
    #[serde(rename = "ClassificationName", skip_serializing_if = "Option::is_none")]
    pub classification_name: Option<String>,
    #[serde(rename = "isApplicable", skip_serializing_if = "Option::is_none")]
    pub is_applicable: Option<bool>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct GazetteNoISHA {
    #[serde(rename = "IshaGazetteNo", skip_serializing_if = "Option::is_none")]
    pub isha_gazette_no: Option<Vec<String>>,
    #[serde(rename = "Classification", skip_serializing_if = "Option::is_none")]
    pub classification: Option<Vec<GazetteNoISHAClassification>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct GazetteNoISHAClassification {
    #[serde(rename = "ClassificationName", skip_serializing_if = "Option::is_none")]
    pub classification_name: Option<String>,
    #[serde(rename = "isApplicable", skip_serializing_if = "Option::is_none")]
    pub is_applicable: Option<bool>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ToxicityTestInfo {
    #[serde(rename = "Method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
    #[serde(rename = "TestGuidline", skip_serializing_if = "Option::is_none")]
    pub test_guidline: Option<String>,
    #[serde(rename = "GLP", skip_serializing_if = "Option::is_none")]
    pub glp: Option<String>,
    #[serde(rename = "Species", skip_serializing_if = "Option::is_none")]
    pub species: Option<String>,
    #[serde(rename = "Gender", skip_serializing_if = "Option::is_none")]
    pub gender: Option<String>,
    #[serde(rename = "TestDuration", skip_serializing_if = "Option::is_none")]
    pub test_duration: Option<String>,
    #[serde(rename = "ExposureTime", skip_serializing_if = "Option::is_none")]
    pub exposure_time: Option<String>,
    #[serde(rename = "ExposureFrequency", skip_serializing_if = "Option::is_none")]
    pub exposure_frequency: Option<String>,
    #[serde(rename = "Dose/Concentration", skip_serializing_if = "Option::is_none")]
    pub dose_concentration: Option<f64>,
    #[serde(rename = "Unit", skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    #[serde(rename = "Result", skip_serializing_if = "Option::is_none")]
    pub result: Option<String>,
    #[serde(rename = "TestReference", skip_serializing_if = "Option::is_none")]
    pub test_reference: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct AccidentalReleaseMeasures {
    #[serde(
        rename = "HumanExposureAndEmergencyMeasuress",
        skip_serializing_if = "Option::is_none"
    )]
    pub human_exposure_and_emergency_measuress:
        Option<AccidentalReleaseMeasuresHumanExposureAndEmergencyMeasuress>,
    #[serde(
        rename = "EnvironmentalPrecautions",
        skip_serializing_if = "Option::is_none"
    )]
    pub environmental_precautions: Option<AccidentalReleaseMeasuresEnvironmentalPrecautions>,
    #[serde(
        rename = "ContainmentAndCleaningUp",
        skip_serializing_if = "Option::is_none"
    )]
    pub containment_and_cleaning_up: Option<AccidentalReleaseMeasuresContainmentAndCleaningUp>,
    #[serde(
        rename = "SecondaryDisasterPreventionMeasures",
        skip_serializing_if = "Option::is_none"
    )]
    pub secondary_disaster_prevention_measures:
        Option<AccidentalReleaseMeasuresSecondaryDisasterPreventionMeasures>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct AccidentalReleaseMeasuresContainmentAndCleaningUp {
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
    #[serde(rename = "Containment", skip_serializing_if = "Option::is_none")]
    pub containment: Option<String>,
    #[serde(rename = "CleaningUp", skip_serializing_if = "Option::is_none")]
    pub cleaning_up: Option<String>,
    #[serde(rename = "ForSmallQuantity", skip_serializing_if = "Option::is_none")]
    pub for_small_quantity: Option<String>,
    #[serde(rename = "ForLargeQuantity", skip_serializing_if = "Option::is_none")]
    pub for_large_quantity: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct AccidentalReleaseMeasuresEnvironmentalPrecautions {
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
pub struct AccidentalReleaseMeasuresHumanExposureAndEmergencyMeasuress {
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
    #[serde(rename = "GeneralMeasures", skip_serializing_if = "Option::is_none")]
    pub general_measures: Option<String>,
    #[serde(
        rename = "ForNonEmergencyPersonnel",
        skip_serializing_if = "Option::is_none"
    )]
    pub for_non_emergency_personnel:
        Option<AccidentalReleaseMeasuresHumanExposureAndEmergencyMeasuressForNonEmergencyPersonnel>,
    #[serde(
        rename = "ForEmergencyResponders",
        skip_serializing_if = "Option::is_none"
    )]
    pub for_emergency_responders:
        Option<AccidentalReleaseMeasuresHumanExposureAndEmergencyMeasuressForEmergencyResponders>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct AccidentalReleaseMeasuresHumanExposureAndEmergencyMeasuressForEmergencyResponders {
    #[serde(
        rename = "PersonalProtectionEquipment",
        skip_serializing_if = "Option::is_none"
    )]
    pub personal_protection_equipment: Option<String>,
    #[serde(
        rename = "EmergencyProcedures",
        skip_serializing_if = "Option::is_none"
    )]
    pub emergency_procedures: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct AccidentalReleaseMeasuresHumanExposureAndEmergencyMeasuressForNonEmergencyPersonnel {
    #[serde(
        rename = "PersonalProtectionEquipment",
        skip_serializing_if = "Option::is_none"
    )]
    pub personal_protection_equipment: Option<String>,
    #[serde(
        rename = "EmergencyProcedures",
        skip_serializing_if = "Option::is_none"
    )]
    pub emergency_procedures: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct AccidentalReleaseMeasuresSecondaryDisasterPreventionMeasures {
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
pub struct Composition {
    #[serde(rename = "CompositionType", skip_serializing_if = "Option::is_none")]
    pub composition_type: Option<String>,
    #[serde(
        rename = "SubstanceIdentifiers",
        skip_serializing_if = "Option::is_none"
    )]
    pub substance_identifiers: Option<SubstanceIdentifiers>,
    #[serde(rename = "Use", skip_serializing_if = "Option::is_none")]
    pub r#use: Option<String>,
    #[serde(
        rename = "CompositionAndConcentration",
        skip_serializing_if = "Option::is_none"
    )]
    pub composition_and_concentration: Option<Vec<CompositionCompositionAndConcentration>>,
    #[serde(
        rename = "ImpuritiesAndStabilizingAdditives",
        skip_serializing_if = "Option::is_none"
    )]
    pub impurities_and_stabilizing_additives: Option<CompositionImpuritiesAndStabilizingAdditives>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct CompositionCompositionAndConcentration {
    #[serde(
        rename = "SubstanceIdentifiers",
        skip_serializing_if = "Option::is_none"
    )]
    pub substance_identifiers: Option<SubstanceIdentifiers>,
    #[serde(rename = "MolecularFormula", skip_serializing_if = "Option::is_none")]
    pub molecular_formula: Option<String>,
    #[serde(rename = "StructuralFormula", skip_serializing_if = "Option::is_none")]
    pub structural_formula: Option<String>,
    #[serde(
        rename = "StructuralFormulaPathAndFileName",
        skip_serializing_if = "Option::is_none"
    )]
    pub structural_formula_path_and_file_name: Option<String>,
    #[serde(rename = "SMILES", skip_serializing_if = "Option::is_none")]
    pub smiles: Option<String>,
    #[serde(rename = "InChI", skip_serializing_if = "Option::is_none")]
    pub in_ch_i: Option<String>,
    #[serde(rename = "InChIKey", skip_serializing_if = "Option::is_none")]
    pub in_ch_i_key: Option<String>,
    #[serde(rename = "MolecularWeight", skip_serializing_if = "Option::is_none")]
    pub molecular_weight: Option<f64>,
    #[serde(rename = "Concentration", skip_serializing_if = "Option::is_none")]
    pub concentration: Option<CompositionCompositionAndConcentrationConcentration>,
    #[serde(rename = "gazetteNo", skip_serializing_if = "Option::is_none")]
    pub gazette_no: Option<GazetteNo>,
    #[serde(rename = "Use", skip_serializing_if = "Option::is_none")]
    pub r#use: Option<String>,
    #[serde(rename = "GHSinfo", skip_serializing_if = "Option::is_none")]
    pub gh_sinfo: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct CompositionCompositionAndConcentrationConcentration {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct CompositionImpuritiesAndStabilizingAdditives {
    #[serde(rename = "isPresent", skip_serializing_if = "Option::is_none")]
    pub is_present: Option<bool>,
    #[serde(
        rename = "SubstancesAndConcentration",
        skip_serializing_if = "Option::is_none"
    )]
    pub substances_and_concentration:
        Option<Vec<CompositionImpuritiesAndStabilizingAdditivesSubstancesAndConcentration>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct CompositionImpuritiesAndStabilizingAdditivesSubstancesAndConcentration {
    #[serde(
        rename = "SubstanceIdentifiers",
        skip_serializing_if = "Option::is_none"
    )]
    pub substance_identifiers: Option<SubstanceIdentifiers>,
    #[serde(rename = "MolecularFormula", skip_serializing_if = "Option::is_none")]
    pub molecular_formula: Option<String>,
    #[serde(rename = "StructuralFormula", skip_serializing_if = "Option::is_none")]
    pub structural_formula: Option<String>,
    #[serde(
        rename = "StructuralFormulaPathAndFileName",
        skip_serializing_if = "Option::is_none"
    )]
    pub structural_formula_path_and_file_name: Option<String>,
    #[serde(rename = "SMILES", skip_serializing_if = "Option::is_none")]
    pub smiles: Option<String>,
    #[serde(rename = "InChI", skip_serializing_if = "Option::is_none")]
    pub in_ch_i: Option<String>,
    #[serde(rename = "InChIKey", skip_serializing_if = "Option::is_none")]
    pub in_ch_i_key: Option<String>,
    #[serde(rename = "MolecularWeight", skip_serializing_if = "Option::is_none")]
    pub molecular_weight: Option<f64>,
    #[serde(rename = "Concentration", skip_serializing_if = "Option::is_none")]
    pub concentration:
        Option<CompositionImpuritiesAndStabilizingAdditivesSubstancesAndConcentrationConcentration>,
    #[serde(rename = "gazetteNo", skip_serializing_if = "Option::is_none")]
    pub gazette_no: Option<GazetteNo>,
    #[serde(rename = "Use", skip_serializing_if = "Option::is_none")]
    pub r#use: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct CompositionImpuritiesAndStabilizingAdditivesSubstancesAndConcentrationConcentration {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct Datasheet {
    #[serde(rename = "IssueDate", skip_serializing_if = "Option::is_none")]
    pub issue_date: Option<String>,
    #[serde(rename = "RevisionDate", skip_serializing_if = "Option::is_none")]
    pub revision_date: Option<Vec<String>>,
    #[serde(rename = "VersionNo", skip_serializing_if = "Option::is_none")]
    pub version_no: Option<Vec<String>>,
    #[serde(rename = "JISVersionNo", skip_serializing_if = "Option::is_none")]
    pub jis_version_no: Option<Vec<String>>,
    #[serde(
        rename = "SDS-SchemaVersionNo",
        skip_serializing_if = "Option::is_none"
    )]
    pub sds_schema_version_no: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct DisposalConsiderations {
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
    #[serde(rename = "ProductWaste", skip_serializing_if = "Option::is_none")]
    pub product_waste: Option<Vec<String>>,
    #[serde(rename = "PackagingWaste", skip_serializing_if = "Option::is_none")]
    pub packaging_waste: Option<Vec<String>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct EcologicalInformation {
    #[serde(rename = "CompositionType", skip_serializing_if = "Option::is_none")]
    pub composition_type: Option<String>,
    #[serde(
        rename = "SubstanceIdentifiers",
        skip_serializing_if = "Option::is_none"
    )]
    pub substance_identifiers: Option<SubstanceIdentifiers>,
    #[serde(
        rename = "EcotoxicologicalInformation",
        skip_serializing_if = "Option::is_none"
    )]
    pub ecotoxicological_information: Option<EcologicalInformationEcotoxicologicalInformation>,
    #[serde(
        rename = "PersistenceDegradability",
        skip_serializing_if = "Option::is_none"
    )]
    pub persistence_degradability: Option<EcologicalInformationPersistenceDegradability>,
    #[serde(rename = "Bioaccumulation", skip_serializing_if = "Option::is_none")]
    pub bioaccumulation: Option<EcologicalInformationBioaccumulation>,
    #[serde(rename = "Mobility", skip_serializing_if = "Option::is_none")]
    pub mobility: Option<EcologicalInformationMobility>,
    #[serde(
        rename = "HazardousOzoneLayer",
        skip_serializing_if = "Option::is_none"
    )]
    pub hazardous_ozone_layer: Option<EcologicalInformationHazardousOzoneLayer>,
    #[serde(
        rename = "AdditionalEcotoxInformation",
        skip_serializing_if = "Option::is_none"
    )]
    pub additional_ecotox_information: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct EcologicalInformationBioaccumulation {
    #[serde(
        rename = "BioconcentrationFactor",
        skip_serializing_if = "Option::is_none"
    )]
    pub bioconcentration_factor: Option<EcologicalInformationBioaccumulationBioconcentrationFactor>,
    #[serde(rename = "LogKoW", skip_serializing_if = "Option::is_none")]
    pub log_ko_w: Option<f64>,
    #[serde(rename = "Bioaccumulation", skip_serializing_if = "Option::is_none")]
    pub bioaccumulation: Option<String>,
    #[serde(rename = "TestReference", skip_serializing_if = "Option::is_none")]
    pub test_reference: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct EcologicalInformationBioaccumulationBioconcentrationFactor {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct EcologicalInformationEcotoxicologicalInformation {
    #[serde(
        rename = "AquaticAcuteToxicity",
        skip_serializing_if = "Option::is_none"
    )]
    pub aquatic_acute_toxicity:
        Option<EcologicalInformationEcotoxicologicalInformationAquaticAcuteToxicity>,
    #[serde(
        rename = "AquaticChronicToxicity",
        skip_serializing_if = "Option::is_none"
    )]
    pub aquatic_chronic_toxicity:
        Option<EcologicalInformationEcotoxicologicalInformationAquaticChronicToxicity>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct EcologicalInformationEcotoxicologicalInformationAquaticAcuteToxicity {
    #[serde(rename = "Category", skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
    #[serde(rename = "Rationale", skip_serializing_if = "Option::is_none")]
    pub rationale: Option<String>,
    #[serde(rename = "Result", skip_serializing_if = "Option::is_none")]
    pub result:
        Option<Vec<EcologicalInformationEcotoxicologicalInformationAquaticAcuteToxicityResult>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct EcologicalInformationEcotoxicologicalInformationAquaticAcuteToxicityResult {
    #[serde(
        rename = "ecotoxicityTestInfo",
        skip_serializing_if = "Option::is_none"
    )]
    pub ecotoxicity_test_info: Option<EcotoxicityTestInfo>,
    #[serde(rename = "ValueType", skip_serializing_if = "Option::is_none")]
    pub value_type: Option<String>,
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct EcologicalInformationEcotoxicologicalInformationAquaticChronicToxicity {
    #[serde(rename = "Category", skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
    #[serde(rename = "Rationale", skip_serializing_if = "Option::is_none")]
    pub rationale: Option<String>,
    #[serde(rename = "Result", skip_serializing_if = "Option::is_none")]
    pub result:
        Option<Vec<EcologicalInformationEcotoxicologicalInformationAquaticChronicToxicityResult>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct EcologicalInformationEcotoxicologicalInformationAquaticChronicToxicityResult {
    #[serde(
        rename = "ecotoxicityTestInfo",
        skip_serializing_if = "Option::is_none"
    )]
    pub ecotoxicity_test_info: Option<EcotoxicityTestInfo>,
    #[serde(rename = "ValueType", skip_serializing_if = "Option::is_none")]
    pub value_type: Option<String>,
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct EcologicalInformationHazardousOzoneLayer {
    #[serde(rename = "Category", skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
    #[serde(rename = "Rationale", skip_serializing_if = "Option::is_none")]
    pub rationale: Option<String>,
    #[serde(
        rename = "AnnexMontrealProtocol",
        skip_serializing_if = "Option::is_none"
    )]
    pub annex_montreal_protocol: Option<bool>,
    #[serde(
        rename = "OzoneDepletionPotential",
        skip_serializing_if = "Option::is_none"
    )]
    pub ozone_depletion_potential: Option<f64>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct EcologicalInformationMobility {
    #[serde(
        rename = "AdsorptionCoefficient",
        skip_serializing_if = "Option::is_none"
    )]
    pub adsorption_coefficient: Option<EcologicalInformationMobilityAdsorptionCoefficient>,
    #[serde(rename = "Mobility", skip_serializing_if = "Option::is_none")]
    pub mobility: Option<String>,
    #[serde(rename = "TestReference", skip_serializing_if = "Option::is_none")]
    pub test_reference: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct EcologicalInformationMobilityAdsorptionCoefficient {
    #[serde(rename = "KoC", skip_serializing_if = "Option::is_none")]
    pub ko_c: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Kd", skip_serializing_if = "Option::is_none")]
    pub kd: Option<NumericRangeWithUnitAndQualifier>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct EcologicalInformationPersistenceDegradability {
    #[serde(
        rename = "BiologicalDegradability",
        skip_serializing_if = "Option::is_none"
    )]
    pub biological_degradability: Option<String>,
    #[serde(rename = "AbioticDegradation", skip_serializing_if = "Option::is_none")]
    pub abiotic_degradation: Option<String>,
    #[serde(rename = "RapidDegradability", skip_serializing_if = "Option::is_none")]
    pub rapid_degradability: Option<bool>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtection {
    #[serde(
        rename = "OccupationalExposureLimits",
        skip_serializing_if = "Option::is_none"
    )]
    pub occupational_exposure_limits:
        Option<Vec<ExposureControlPersonalProtectionOccupationalExposureLimits>>,
    #[serde(
        rename = "AppropriateEngineeringControls",
        skip_serializing_if = "Option::is_none"
    )]
    pub appropriate_engineering_controls: Option<Vec<String>>,
    #[serde(
        rename = "PersonalProtectionEquipment",
        skip_serializing_if = "Option::is_none"
    )]
    pub personal_protection_equipment:
        Option<ExposureControlPersonalProtectionPersonalProtectionEquipment>,
    #[serde(
        rename = "SpecialInstructions",
        skip_serializing_if = "Option::is_none"
    )]
    pub special_instructions: Option<Vec<String>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionOccupationalExposureLimits {
    #[serde(
        rename = "SubstanceIdentifiers",
        skip_serializing_if = "Option::is_none"
    )]
    pub substance_identifiers: Option<SubstanceIdentifiers>,
    #[serde(
        rename = "DecompositionProduct",
        skip_serializing_if = "Option::is_none"
    )]
    pub decomposition_product: Option<bool>,
    #[serde(
        rename = "ControlConcentration",
        skip_serializing_if = "Option::is_none"
    )]
    pub control_concentration:
        Option<ExposureControlPersonalProtectionOccupationalExposureLimitsControlConcentration>,
    #[serde(
        rename = "OccupationalExposureLimit",
        skip_serializing_if = "Option::is_none"
    )]
    pub occupational_exposure_limit: Option<
        Vec<ExposureControlPersonalProtectionOccupationalExposureLimitsOccupationalExposureLimit>,
    >,
    #[serde(
        rename = "BiologicalLimitValue",
        skip_serializing_if = "Option::is_none"
    )]
    pub biological_limit_value: Option<
        Vec<ExposureControlPersonalProtectionOccupationalExposureLimitsBiologicalLimitValue>,
    >,
    #[serde(
        rename = "EnvironmentalExposurePrevention",
        skip_serializing_if = "Option::is_none"
    )]
    pub environmental_exposure_prevention: Option<
        ExposureControlPersonalProtectionOccupationalExposureLimitsEnvironmentalExposurePrevention,
    >,
    #[serde(rename = "ExposureGuidelines", skip_serializing_if = "Option::is_none")]
    pub exposure_guidelines: Option<String>,
    #[serde(
        rename = "GuidelineValuesForIndoorAirConcentration",
        skip_serializing_if = "Option::is_none"
    )]
    pub guideline_values_for_indoor_air_concentration: Option<String>,
    #[serde(
        rename = "RecommendedMonitoringProcedure",
        skip_serializing_if = "Option::is_none"
    )]
    pub recommended_monitoring_procedure: Option<String>,
    #[serde(
        rename = "AppropriateTechnicalManagement",
        skip_serializing_if = "Option::is_none"
    )]
    pub appropriate_technical_management: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionOccupationalExposureLimitsBiologicalLimitValue {
    #[serde(rename = "ItemName", skip_serializing_if = "Option::is_none")]
    pub item_name: Option<String>,
    #[serde(rename = "SamplingTime", skip_serializing_if = "Option::is_none")]
    pub sampling_time: Option<String>,
    #[serde(rename = "Sample", skip_serializing_if = "Option::is_none")]
    pub sample: Option<String>,
    #[serde(rename = "substance", skip_serializing_if = "Option::is_none")]
    pub substance: Option<String>,
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<Vec<NumericRangeWithUnitAndQualifier>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionOccupationalExposureLimitsControlConcentration {
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<Vec<NumericRangeWithUnitAndQualifier>>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionOccupationalExposureLimitsEnvironmentalExposurePrevention
{
    #[serde(rename = "PNEC", skip_serializing_if = "Option::is_none")]
    pub pnec: Option<Vec<NumericRangeWithUnitAndQualifier>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionOccupationalExposureLimitsOccupationalExposureLimit {
    #[serde(rename = "LimitValueTypeWithCountryOrOrganisation", skip_serializing_if = "Option::is_none")]
    pub limit_value_type_with_country_or_organisation: Option<String>,
    #[serde(rename = "LimitValue", skip_serializing_if = "Option::is_none")]
    pub limit_value: Option<ExposureControlPersonalProtectionOccupationalExposureLimitsOccupationalExposureLimitLimitValue>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionOccupationalExposureLimitsOccupationalExposureLimitLimitValue {
    #[serde(rename = "Limit8H", skip_serializing_if = "Option::is_none")]
    pub limit8_h: Option<ExposureControlPersonalProtectionOccupationalExposureLimitsOccupationalExposureLimitLimitValueLimit8H>,
    #[serde(rename = "LimitShortTerm", skip_serializing_if = "Option::is_none")]
    pub limit_short_term: Option<ExposureControlPersonalProtectionOccupationalExposureLimitsOccupationalExposureLimitLimitValueLimitShortTerm>,
    #[serde(rename = "PeakLimitation", skip_serializing_if = "Option::is_none")]
    pub peak_limitation: Option<ExposureControlPersonalProtectionOccupationalExposureLimitsOccupationalExposureLimitLimitValuePeakLimitation>,
    #[serde(rename = "OtherLimitation", skip_serializing_if = "Option::is_none")]
    pub other_limitation: Option<Vec<ExposureControlPersonalProtectionOccupationalExposureLimitsOccupationalExposureLimitLimitValueOtherLimitation>>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionOccupationalExposureLimitsOccupationalExposureLimitLimitValueLimit8H
{
    #[serde(rename = "ItemName", skip_serializing_if = "Option::is_none")]
    pub item_name: Option<String>,
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<Vec<NumericRangeWithUnitAndQualifier>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionOccupationalExposureLimitsOccupationalExposureLimitLimitValueLimitShortTerm
{
    #[serde(rename = "ItemName", skip_serializing_if = "Option::is_none")]
    pub item_name: Option<String>,
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<Vec<NumericRangeWithUnitAndQualifier>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionOccupationalExposureLimitsOccupationalExposureLimitLimitValueOtherLimitation
{
    #[serde(rename = "ItemName", skip_serializing_if = "Option::is_none")]
    pub item_name: Option<String>,
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<Vec<NumericRangeWithUnitAndQualifier>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionOccupationalExposureLimitsOccupationalExposureLimitLimitValuePeakLimitation
{
    #[serde(rename = "ItemName", skip_serializing_if = "Option::is_none")]
    pub item_name: Option<String>,
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<Vec<NumericRangeWithUnitAndQualifier>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionPersonalProtectionEquipment {
    #[serde(
        rename = "RespiratoryProtection",
        skip_serializing_if = "Option::is_none"
    )]
    pub respiratory_protection: Option<
        Vec<ExposureControlPersonalProtectionPersonalProtectionEquipmentRespiratoryProtection>,
    >,
    #[serde(rename = "HandProtection", skip_serializing_if = "Option::is_none")]
    pub hand_protection:
        Option<Vec<ExposureControlPersonalProtectionPersonalProtectionEquipmentHandProtection>>,
    #[serde(rename = "EyeProtection", skip_serializing_if = "Option::is_none")]
    pub eye_protection:
        Option<Vec<ExposureControlPersonalProtectionPersonalProtectionEquipmentEyeProtection>>,
    #[serde(rename = "SkinProtection", skip_serializing_if = "Option::is_none")]
    pub skin_protection:
        Option<Vec<ExposureControlPersonalProtectionPersonalProtectionEquipmentSkinProtection>>,
    #[serde(
        rename = "SpecialTreatmentNeeded",
        skip_serializing_if = "Option::is_none"
    )]
    pub special_treatment_needed:
        Option<ExposureControlPersonalProtectionPersonalProtectionEquipmentSpecialTreatmentNeeded>,
    #[serde(
        rename = "GeneralSafetyAndHealthMeasures",
        skip_serializing_if = "Option::is_none"
    )]
    pub general_safety_and_health_measures: Option<String>,
    #[serde(rename = "SafetySigns", skip_serializing_if = "Option::is_none")]
    pub safety_signs: Option<Vec<String>>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionPersonalProtectionEquipmentEyeProtection {
    #[serde(rename = "FullText", skip_serializing_if = "Option::is_none",
            default, deserialize_with = "crate::schema::serde_flex::flex_string_opt")]
    pub full_text: Option<String>,
    #[serde(rename = "SuitableEyeProtection", skip_serializing_if = "Option::is_none")]
    pub suitable_eye_protection: Option<ExposureControlPersonalProtectionPersonalProtectionEquipmentEyeProtectionSuitableEyeProtection>,
    #[serde(rename = "UnSuitableEyeProtection", skip_serializing_if = "Option::is_none")]
    pub un_suitable_eye_protection: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionPersonalProtectionEquipmentEyeProtectionSuitableEyeProtection
{
    #[serde(rename = "Type", skip_serializing_if = "Option::is_none")]
    pub r#type: Option<String>,
    #[serde(rename = "Standard", skip_serializing_if = "Option::is_none")]
    pub standard: Option<String>,
    #[serde(rename = "Manufacturer", skip_serializing_if = "Option::is_none")]
    pub manufacturer: Option<String>,
    #[serde(rename = "ProductInfomation", skip_serializing_if = "Option::is_none")]
    pub product_infomation: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionPersonalProtectionEquipmentHandProtection {
    #[serde(rename = "FullText", skip_serializing_if = "Option::is_none",
            default, deserialize_with = "crate::schema::serde_flex::flex_string_opt")]
    pub full_text: Option<String>,
    #[serde(rename = "Type", skip_serializing_if = "Option::is_none")]
    pub r#type: Option<String>,
    #[serde(rename = "RecommendedProtectiveGloveArticles", skip_serializing_if = "Option::is_none")]
    pub recommended_protective_glove_articles: Option<Vec<ExposureControlPersonalProtectionPersonalProtectionEquipmentHandProtectionRecommendedProtectiveGloveArticles>>,
    #[serde(rename = "UnsuitableMaterials", skip_serializing_if = "Option::is_none")]
    pub unsuitable_materials: Option<Vec<String>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionPersonalProtectionEquipmentHandProtectionRecommendedProtectiveGloveArticles {
    #[serde(rename = "Material", skip_serializing_if = "Option::is_none")]
    pub material: Option<String>,
    #[serde(rename = "ThicknessOfGloveMaterial", skip_serializing_if = "Option::is_none")]
    pub thickness_of_glove_material: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "GloveBreakthroughTime", skip_serializing_if = "Option::is_none")]
    pub glove_breakthrough_time: Option<ExposureControlPersonalProtectionPersonalProtectionEquipmentHandProtectionRecommendedProtectiveGloveArticlesGloveBreakthroughTime>,
    #[serde(rename = "MaxWearDurationPermanentContact", skip_serializing_if = "Option::is_none")]
    pub max_wear_duration_permanent_contact: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Standard", skip_serializing_if = "Option::is_none")]
    pub standard: Option<String>,
    #[serde(rename = "Manufacturer", skip_serializing_if = "Option::is_none")]
    pub manufacturer: Option<String>,
    #[serde(rename = "ProductInfomation", skip_serializing_if = "Option::is_none")]
    pub product_infomation: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionPersonalProtectionEquipmentHandProtectionRecommendedProtectiveGloveArticlesGloveBreakthroughTime
{
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "PermeationChart", skip_serializing_if = "Option::is_none")]
    pub permeation_chart: Option<i64>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionPersonalProtectionEquipmentRespiratoryProtection {
    #[serde(rename = "FullText", skip_serializing_if = "Option::is_none",
            default, deserialize_with = "crate::schema::serde_flex::flex_string_opt")]
    pub full_text: Option<String>,
    #[serde(rename = "TasksNeedingRespiratoryProtection", skip_serializing_if = "Option::is_none")]
    pub tasks_needing_respiratory_protection: Option<String>,
    #[serde(rename = "SuitableRespiratoryProtectionEquipment", skip_serializing_if = "Option::is_none")]
    pub suitable_respiratory_protection_equipment: Option<Vec<ExposureControlPersonalProtectionPersonalProtectionEquipmentRespiratoryProtectionSuitableRespiratoryProtectionEquipment>>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionPersonalProtectionEquipmentRespiratoryProtectionSuitableRespiratoryProtectionEquipment
{
    #[serde(rename = "MaskType", skip_serializing_if = "Option::is_none")]
    pub mask_type: Option<String>,
    #[serde(
        rename = "FilterApparatusType",
        skip_serializing_if = "Option::is_none"
    )]
    pub filter_apparatus_type: Option<String>,
    #[serde(rename = "Standard", skip_serializing_if = "Option::is_none")]
    pub standard: Option<String>,
    #[serde(rename = "Description", skip_serializing_if = "Option::is_none")]
    pub description: Option<String>,
    #[serde(rename = "Manufacturer", skip_serializing_if = "Option::is_none")]
    pub manufacturer: Option<String>,
    #[serde(rename = "ProductInfomation", skip_serializing_if = "Option::is_none")]
    pub product_infomation: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionPersonalProtectionEquipmentSkinProtection {
    #[serde(rename = "FullText", skip_serializing_if = "Option::is_none",
            default, deserialize_with = "crate::schema::serde_flex::flex_string_opt")]
    pub full_text: Option<String>,
    #[serde(rename = "SuitableProtectiveClothing", skip_serializing_if = "Option::is_none")]
    pub suitable_protective_clothing: Option<ExposureControlPersonalProtectionPersonalProtectionEquipmentSkinProtectionSuitableProtectiveClothing>,
    #[serde(rename = "UnsuitableProtectiveClothing", skip_serializing_if = "Option::is_none")]
    pub unsuitable_protective_clothing: Option<String>,
    #[serde(rename = "AdditionalSkinProtectionMeasures", skip_serializing_if = "Option::is_none")]
    pub additional_skin_protection_measures: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionPersonalProtectionEquipmentSkinProtectionSuitableProtectiveClothing {
    #[serde(rename = "RecommendedProtectiveClothingArticles", skip_serializing_if = "Option::is_none")]
    pub recommended_protective_clothing_articles: Option<Vec<ExposureControlPersonalProtectionPersonalProtectionEquipmentSkinProtectionSuitableProtectiveClothingRecommendedProtectiveClothingArticles>>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionPersonalProtectionEquipmentSkinProtectionSuitableProtectiveClothingRecommendedProtectiveClothingArticles {
    #[serde(rename = "Material", skip_serializing_if = "Option::is_none")]
    pub material: Option<String>,
    #[serde(rename = "ThicknessOfGloveMaterial", skip_serializing_if = "Option::is_none")]
    pub thickness_of_glove_material: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "GloveBreakthroughTime", skip_serializing_if = "Option::is_none")]
    pub glove_breakthrough_time: Option<ExposureControlPersonalProtectionPersonalProtectionEquipmentSkinProtectionSuitableProtectiveClothingRecommendedProtectiveClothingArticlesGloveBreakthroughTime>,
    #[serde(rename = "MaxWearDurationPermanentContact", skip_serializing_if = "Option::is_none")]
    pub max_wear_duration_permanent_contact: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "Standard", skip_serializing_if = "Option::is_none")]
    pub standard: Option<String>,
    #[serde(rename = "Manufacturer", skip_serializing_if = "Option::is_none")]
    pub manufacturer: Option<String>,
    #[serde(rename = "ProductInfomation", skip_serializing_if = "Option::is_none")]
    pub product_infomation: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionPersonalProtectionEquipmentSkinProtectionSuitableProtectiveClothingRecommendedProtectiveClothingArticlesGloveBreakthroughTime
{
    #[serde(
        rename = "NumericRangeWithUnitAndQualifier",
        skip_serializing_if = "Option::is_none"
    )]
    pub numeric_range_with_unit_and_qualifier: Option<NumericRangeWithUnitAndQualifier>,
    #[serde(rename = "PermeationChart", skip_serializing_if = "Option::is_none")]
    pub permeation_chart: Option<i64>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ExposureControlPersonalProtectionPersonalProtectionEquipmentSpecialTreatmentNeeded {
    #[serde(
        rename = "ThermalHazardsProtection",
        skip_serializing_if = "Option::is_none"
    )]
    pub thermal_hazards_protection: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct FireFightingMeasures {
    #[serde(rename = "MediaToBeUsed", skip_serializing_if = "Option::is_none")]
    pub media_to_be_used: Option<FireFightingMeasuresMediaToBeUsed>,
    #[serde(rename = "MediaNotBeUsed", skip_serializing_if = "Option::is_none")]
    pub media_not_be_used: Option<FireFightingMeasuresMediaNotBeUsed>,
    #[serde(
        rename = "FireAndExplosionHazards",
        skip_serializing_if = "Option::is_none"
    )]
    pub fire_and_explosion_hazards: Option<FireFightingMeasuresFireAndExplosionHazards>,
    #[serde(
        rename = "FireFightingProcedures",
        skip_serializing_if = "Option::is_none"
    )]
    pub fire_fighting_procedures: Option<FireFightingMeasuresFireFightingProcedures>,
    #[serde(
        rename = "SpecialProtectiveEquipmentForFirefighters",
        skip_serializing_if = "Option::is_none"
    )]
    pub special_protective_equipment_for_firefighters:
        Option<FireFightingMeasuresSpecialProtectiveEquipmentForFirefighters>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct FireFightingMeasuresFireAndExplosionHazards {
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
    #[serde(
        rename = "HazardCombustionProd",
        skip_serializing_if = "Option::is_none"
    )]
    pub hazard_combustion_prod: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct FireFightingMeasuresFireFightingProcedures {
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
    #[serde(
        rename = "InitialFireFightingMethod",
        skip_serializing_if = "Option::is_none"
    )]
    pub initial_fire_fighting_method: Option<String>,
    #[serde(
        rename = "LargeScaleFireFightingMethod",
        skip_serializing_if = "Option::is_none"
    )]
    pub large_scale_fire_fighting_method: Option<String>,
    #[serde(
        rename = "SurroundingFireProcedures",
        skip_serializing_if = "Option::is_none"
    )]
    pub surrounding_fire_procedures: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct FireFightingMeasuresMediaNotBeUsed {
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
pub struct FireFightingMeasuresMediaToBeUsed {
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
pub struct FireFightingMeasuresSpecialProtectiveEquipmentForFirefighters {
    #[serde(
        rename = "FullText",
        skip_serializing_if = "Option::is_none",
        default,
        deserialize_with = "crate::schema::serde_flex::flex_string_opt"
    )]
    pub full_text: Option<String>,
    #[serde(
        rename = "SpecialProtectiveEquipmentAndPreventiveMeasuresForFirefighters",
        skip_serializing_if = "Option::is_none"
    )]
    pub special_protective_equipment_and_preventive_measures_for_firefighters: Option<String>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct FirstAidMeasures {
    #[serde(rename = "ExposureRoute", skip_serializing_if = "Option::is_none")]
    pub exposure_route: Option<FirstAidMeasuresExposureRoute>,
    #[serde(
        rename = "DescriptionOfFirstAidMeasures",
        skip_serializing_if = "Option::is_none"
    )]
    pub description_of_first_aid_measures: Option<FirstAidMeasuresDescriptionOfFirstAidMeasures>,
    #[serde(
        rename = "InformationToHealthProfessionals",
        skip_serializing_if = "Option::is_none"
    )]
    pub information_to_health_professionals:
        Option<FirstAidMeasuresInformationToHealthProfessionals>,
    #[serde(
        rename = "MedicalAttentionAndSpecialTreatmentNeeded",
        skip_serializing_if = "Option::is_none"
    )]
    pub medical_attention_and_special_treatment_needed:
        Option<FirstAidMeasuresMedicalAttentionAndSpecialTreatmentNeeded>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct FirstAidMeasuresDescriptionOfFirstAidMeasures {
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
pub struct FirstAidMeasuresExposureRoute {
    #[serde(rename = "FirstAidInhalation", skip_serializing_if = "Option::is_none")]
    pub first_aid_inhalation: Option<FirstAidMeasuresExposureRouteFirstAidInhalation>,
    #[serde(rename = "FirstAidSkin", skip_serializing_if = "Option::is_none")]
    pub first_aid_skin: Option<FirstAidMeasuresExposureRouteFirstAidSkin>,
    #[serde(rename = "FirstAidEye", skip_serializing_if = "Option::is_none")]
    pub first_aid_eye: Option<FirstAidMeasuresExposureRouteFirstAidEye>,
    #[serde(rename = "FirstAidIngestion", skip_serializing_if = "Option::is_none")]
    pub first_aid_ingestion: Option<FirstAidMeasuresExposureRouteFirstAidIngestion>,
    #[serde(rename = "AdditionalInfo", skip_serializing_if = "Option::is_none")]
    pub additional_info: Option<AdditionalInfo>,
}
