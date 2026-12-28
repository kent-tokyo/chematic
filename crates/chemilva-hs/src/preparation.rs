//! Preparations are classified by what they are for, not by their ingredients.

/// The function of a mixture or formulated product that a chapter 38 heading
/// names.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PreparationFunction {
    /// Organic composite solvent, thinner or paint remover.
    Solvent,
    Antifreeze,
    BrakeFluid,
    /// Insecticide, herbicide, fungicide, disinfectant and the like.
    PesticideOrDisinfectant,
    Catalyst,
    DiagnosticReagent,
    /// Pickling preparation, soldering or welding flux.
    MetalTreatment,
    FuelOrOilAdditive,
    /// None of the above. Many chapters have to be ruled out first.
    Other,
}

impl PreparationFunction {
    pub(crate) fn heading(self) -> Option<&'static str> {
        Some(match self {
            Self::Solvent => "3814",
            Self::Antifreeze => "3820",
            Self::BrakeFluid => "3819",
            Self::PesticideOrDisinfectant => "3808",
            Self::Catalyst => "3815",
            Self::DiagnosticReagent => "3822",
            Self::MetalTreatment => "3810",
            Self::FuelOrOilAdditive => "3811",
            Self::Other => return None,
        })
    }
}
