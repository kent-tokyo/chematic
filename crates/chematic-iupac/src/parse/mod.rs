//! English systematic name to structure ([`parse_name`], issue #2458).
//!
//! The parser is deterministic and never guesses: text it does not know, a
//! missing or impossible locant, or a name that fits more than one structure
//! is an error with the position in the input.

mod assemble;
mod grammar;
mod graph;

use chematic_core::Molecule;
use core::fmt;
use core::ops::Range;

/// Longest accepted name, in bytes.
const MAX_NAME_LEN: usize = 1000;

/// Why [`parse_name`] refused a name.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum NameErrorKind {
    /// The name is empty.
    Empty,
    /// The name, its nesting or the structure exceeds a size limit.
    TooLarge,
    /// A word or construction outside the supported grammar.
    Unsupported,
    /// A locant is missing, out of range, or the number of locants does not
    /// match the multiplier.
    Locant,
    /// An atom would exceed its valence.
    Valence,
    /// The name fits more than one structure.
    Ambiguous,
}

/// Error returned by [`parse_name`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NameError {
    /// What is wrong.
    pub kind: NameErrorKind,
    /// Byte range of the input the error refers to.
    pub span: Range<usize>,
}

impl fmt::Display for NameError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let what = match self.kind {
            NameErrorKind::Empty => "empty name",
            NameErrorKind::TooLarge => "name or structure too large",
            NameErrorKind::Unsupported => "unsupported text",
            NameErrorKind::Locant => "missing or invalid locant",
            NameErrorKind::Valence => "valence exceeded",
            NameErrorKind::Ambiguous => "name fits more than one structure",
        };
        write!(f, "{what} at bytes {}..{}", self.span.start, self.span.end)
    }
}

impl std::error::Error for NameError {}

/// Read an English systematic name into a molecule, offline.
///
/// Supported: alkanes, alkenes, alkynes and cycloalkanes with up to 20 carbons
/// per chain or ring; alkyl (also `iso`, `sec-`, `tert-`, `neo`), cycloalkyl,
/// halo, hydroxy, amino, oxo, nitro and cyano prefixes, with parentheses and
/// `bis`/`tris`; and the suffixes of alcohols, amines, aldehydes, ketones,
/// carboxylic acids, nitriles and thiols. Stereodescriptors, aromatic parents
/// and names of several words other than `... acid` are not read yet.
///
/// ```
/// let mol = chematic_iupac::parse_name("2-methylpropan-1-ol").unwrap();
/// assert_eq!(mol.atom_count(), 5);
/// assert!(chematic_iupac::parse_name("propanol").is_err());
/// ```
pub fn parse_name(name: &str) -> Result<Molecule, NameError> {
    let start = name.len() - name.trim_start().len();
    let text = name.trim();
    let fail = |kind| NameError {
        kind,
        span: 0..name.len(),
    };
    if text.is_empty() {
        return Err(fail(NameErrorKind::Empty));
    }
    if text.len() > MAX_NAME_LEN {
        return Err(fail(NameErrorKind::TooLarge));
    }
    let shift = |mut e: NameError| {
        e.span = e.span.start + start..e.span.end + start;
        e
    };
    let lower = text.to_ascii_lowercase();
    let group = grammar::Parser::new(&lower).name().map_err(shift)?;
    assemble::molecule(&group).map_err(shift)
}
