//! **Deprecated: use `chemilva-regulatory`.** Compatibility facade: the implementation moved to [`chemilva_regulatory`].
//! Every type here is the same type as the Chemilva one, not a copy.
//!
//! ```
//! use chematic_regulatory::{Catalog, Identifier, Status};
//! let result = Catalog::japan().unwrap().lookup(
//!     &Identifier::Cas("71-43-2".into()), "JP", &"2026-12-27".parse().unwrap()
//! ).unwrap();
//! assert_eq!(result.matches[0].cas.as_deref(), Some("71-43-2"));
//! assert_eq!(result.status, Status::NeedsReview);
//! ```
#![forbid(unsafe_code)]

pub use chemilva_regulatory::*;
