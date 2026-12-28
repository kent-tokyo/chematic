//! Chemilva: SDS, GHS, chemical regulation and mixture screening, offline.
//!
//! It checks supplied, sourced information. It does not certify legal compliance,
//! author SDS text or derive a product classification from ingredients.
#![forbid(unsafe_code)]

pub use chemilva_core as core;
#[cfg(feature = "ghs")]
pub use chemilva_ghs as ghs;
#[cfg(feature = "regulatory")]
pub use chemilva_regulatory as regulatory;
#[cfg(feature = "sds")]
pub use chemilva_sds as sds;
