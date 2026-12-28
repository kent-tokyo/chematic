//! Offline HS code tables for chemicals, with their sources.
//!
//! It looks up and searches published descriptions. It does not classify goods.
#![forbid(unsafe_code)]

mod code;
mod model;
mod table;
mod text;

pub use chemilva_core::{Date, Error, Source};
pub use code::{Code, Level};
pub use model::*;
pub use table::Table;

#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;
