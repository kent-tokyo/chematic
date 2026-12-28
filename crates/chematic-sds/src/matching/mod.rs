//! Cross matching of a document with offline sources: identity, Japanese list
//! screening with thresholds, and the effect of revised lists. Every result is
//! a candidate for review; nothing establishes that a law applies or does not.
mod identity;
mod impact;
mod screen;

pub use identity::*;
pub use impact::*;
pub use screen::*;
