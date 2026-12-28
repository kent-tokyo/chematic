use crate::{Direction, PreparationFunction};
use chemilva_core::Date;
use serde::{Deserialize, Serialize};

/// What is physically supplied, which decides whether chapter note 1 applies.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Composition {
    /// One chemically defined compound or element, impurities aside.
    Substance,
    /// Two or more isomers of one organic compound.
    IsomerMixture,
    AqueousSolution,
    /// The substance with only what is needed to keep or carry it.
    Stabilized,
    SolutionInSolvent {
        /// Is the solvent usual and necessary for safety or transport alone?
        #[serde(default)]
        for_safety_or_transport_only: Option<bool>,
        /// Does it make the product suited to a particular use?
        #[serde(default)]
        suited_to_specific_use: Option<bool>,
    },
    /// Any other mixture or formulated product.
    Preparation,
}

/// A use that can move a product to a chapter these tables do not hold.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum IntendedUse {
    Chemical,
    /// Medicament in measured doses or packed for retail sale (chapter 30).
    DosedMedicament,
    /// Put up as a fertiliser (chapter 31).
    Fertiliser,
    /// Put up as a dye, pigment or paint (chapter 32).
    Colouring,
    /// Put up as a perfume or cosmetic (chapter 33).
    Cosmetic,
}

/// What is known about a product. Absent means unknown, never "no".
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Product {
    #[serde(default)]
    pub name: Option<String>,
    #[serde(default)]
    pub cas: Option<String>,
    #[serde(default)]
    pub smiles: Option<String>,
    #[serde(default)]
    pub composition: Option<Composition>,
    #[serde(default)]
    pub intended_use: Option<IntendedUse>,
    /// What a mixture or formulated product is for.
    #[serde(default)]
    pub preparation_function: Option<PreparationFunction>,
    pub direction: Direction,
    pub as_of: Date,
}
