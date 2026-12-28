//! Chemilva: SDS, GHS, chemical regulation and mixture screening, offline.
//!
//! It checks supplied, sourced information. It does not certify legal compliance,
//! author SDS text or derive a product classification from ingredients.
//!
//! ```
//! # #[cfg(feature = "regulatory")] {
//! use chemilva::regulatory::{Catalog, Identifier, Status};
//! let hit = Catalog::japan()?.lookup(
//!     &Identifier::Cas("71-43-2".into()), "JP", &"2026-12-27".parse()?,
//! )?;
//! assert_eq!(hit.status, Status::NeedsReview); // a list match is not a decision
//! # }
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! ```no_run
//! # #[cfg(feature = "sds")] {
//! use chemilva::sds::{Document, Outcome};
//! let doc = Document::from_json(&std::fs::read_to_string("local-sds.json")?)?;
//! let report = doc.validate_detailed();
//! assert_ne!(report.outcome, Outcome::Failed);
//! # }
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
#![forbid(unsafe_code)]

pub use chemilva_core as core;
#[cfg(feature = "ghs")]
pub use chemilva_ghs as ghs;
#[cfg(feature = "hs")]
pub use chemilva_hs as hs;
#[cfg(feature = "regulatory")]
pub use chemilva_regulatory as regulatory;
#[cfg(feature = "sds")]
pub use chemilva_sds as sds;
