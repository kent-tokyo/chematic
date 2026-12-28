//! Offline HS code tables for chemicals, with their sources.
//!
//! It looks up and searches published descriptions. It does not classify goods.
#![forbid(unsafe_code)]

mod code;
mod estimate;
mod input;
mod model;
mod preparation;
#[cfg(feature = "sds")]
mod sds;
#[cfg(feature = "structure")]
mod structure;
mod substances;
mod suggestion;
mod table;
mod text;

pub use chemilva_core::{Date, Error, Source};
pub use code::{Code, Level};
pub use estimate::Estimator;
pub use input::{Composition, IntendedUse, Product};
pub use model::*;
pub use preparation::PreparationFunction;
pub use substances::{Substance, Substances};
pub use suggestion::{Candidate, Evidence, EvidenceKind, National, Status, Suggestion};
pub use table::Table;

#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;
