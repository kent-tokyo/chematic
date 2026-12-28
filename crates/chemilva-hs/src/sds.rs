use crate::{Composition, Direction, Product};
use chemilva_core::Date;
use chemilva_sds::Document;

const WATER: &str = "7732-18-5";
/// A lone component at or above this percentage is taken as the substance.
const PURE: f64 = 99.0;

impl Product {
    /// What an SDS states, without reading more into it than it says.
    ///
    /// The composition is set only for a complete list with one component of at
    /// least 99 % or with one substance in water. Every other list leaves it
    /// unknown, so the caller has to say what the product is.
    pub fn from_sds(document: &Document, direction: Direction, as_of: Date) -> Self {
        let listed = &document.composition;
        let is_water = |cas: &Option<String>| cas.as_deref() == Some(WATER);
        let solutes: Vec<_> = listed
            .components
            .iter()
            .filter(|c| !is_water(&c.cas))
            .collect();
        let composition = match (listed.complete, listed.components.len(), solutes.as_slice()) {
            (true, 1, [only]) if only.concentration.min >= PURE => Some(Composition::Substance),
            (true, 2, [_]) => Some(Composition::AqueousSolution),
            _ => None,
        };
        let single = match (composition.is_some(), solutes.as_slice()) {
            (true, [only]) => Some(only),
            _ => None,
        };
        Product {
            name: single
                .map(|c| c.name.clone())
                .or_else(|| Some(document.product.name.clone())),
            cas: document
                .product
                .cas
                .clone()
                .or_else(|| single.and_then(|c| c.cas.clone())),
            smiles: None,
            composition,
            intended_use: None,
            preparation_function: None,
            direction,
            as_of,
        }
    }
}
