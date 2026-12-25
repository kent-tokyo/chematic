//! English systematic name to structure ([`parse_name`], issue #2458).
//!
//! The parser is deterministic and never guesses: text it does not know, a
//! missing or impossible locant, or a name that fits more than one structure
//! is an error with the position in the input.

mod assemble;
mod functional;
mod grammar;
mod graph;
mod ring_names;
pub(crate) mod ring_systems;
mod words;

use chematic_core::Molecule;
use core::fmt;
use core::ops::Range;

/// Longest accepted name, in bytes.
pub(crate) const MAX_NAME_LEN: usize = 1000;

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
/// When the parent is a chain or a ring, its atoms are the first atoms of the
/// result, in locant order.
///
/// Supported: chains and cycloalkanes with up to 20 carbons, `ene` and `yne`,
/// and benzene; alkyl (also `iso`, `sec-`, `tert-`, `neo`), cycloalkyl,
/// phenyl, halo, hydroxy, amino, oxo, nitro, cyano, alkoxy, acyl, acyloxy and
/// sulfonyl prefixes, with parentheses and `bis`/`tris`; `o-`, `m-`, `p-` and
/// `N-` locants; the suffixes of acids, amides, nitriles, aldehydes, ketones,
/// alcohols, thiols, amines and sulfonic acids; retained names such as
/// `toluene`, `aniline` or `acetic acid`; esters, ethers, urea, and 1:1 salts.
/// Common heteroaromatic, fused (naphthalene, indole, quinoline, purine and
/// the like) and saturated heterocyclic rings are read with locants, indicated
/// hydrogen (`1H-`, `(1H)`), `hydro` prefixes and `yl` forms such as
/// `2-pyridyl` or `morpholino`. A ring name whose hydrogens or positions are
/// not fixed is refused, not guessed.
///
/// Names outside this grammar are read by the rules of OPSIN (see
/// [`crate::opsin`]), stereodescriptors and fused rings included, and are
/// accepted only when they are read without a warning, such as one that the
/// name appears to be ambiguous. A name the grammar itself finds ambiguous is
/// read this way only when it gives locants: `propanol` stays refused.
///
/// ```
/// let mol = chematic_iupac::parse_name("ethyl 4-aminobenzoate").unwrap();
/// assert_eq!(mol.atom_count(), 12);
/// assert!(chematic_iupac::parse_name("propanol").is_err());
/// ```
pub fn parse_name(name: &str) -> Result<Molecule, NameError> {
    parse_name_systematic(name).or_else(|error| {
        // The grammar's ambiguity is cautious. A name that gives locants is
        // left to OPSIN's rules, which warn when a position is still open.
        let unlocanted = !name.bytes().any(|b| b.is_ascii_digit());
        if matches!(error.kind, NameErrorKind::Empty | NameErrorKind::TooLarge)
            || (error.kind == NameErrorKind::Ambiguous && unlocanted)
        {
            return Err(error);
        }
        match crate::opsin::read(name.trim()) {
            Ok(mut reading) if reading.warnings.is_empty() => {
                // Aromatic, like the systematic reader's molecules.
                chematic_perception::aromatize(&mut reading.molecule);
                Ok(reading.molecule)
            }
            _ => Err(error),
        }
    })
}

/// The systematic reader alone, whose molecules list the parent's atoms first
/// in locant order; `name_to_mol` places stereodescriptors by that order.
#[doc(hidden)]
pub fn parse_name_systematic(name: &str) -> Result<Molecule, NameError> {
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
    // Only `N` is read as a letter locant; `O-` would otherwise pass for `o-`.
    let letters = text.as_bytes().windows(2);
    if let Some(at) = letters
        .enumerate()
        .find(|(_, w)| matches!(w[0], b'O' | b'M' | b'P' | b'S') && matches!(w[1], b'-' | b','))
    {
        return Err(shift(NameError {
            kind: NameErrorKind::Unsupported,
            span: at.0..at.0 + 1,
        }));
    }
    // A lowercase `n-` means "normal" as often as it means a nitrogen locant.
    let bytes = text.as_bytes();
    if let Some(at) = (0..bytes.len().saturating_sub(1)).find(|&i| {
        bytes[i] == b'n'
            && matches!(bytes[i + 1], b'-' | b',')
            && (i == 0 || matches!(bytes[i - 1], b'-' | b',' | b' ' | b'(' | b'['))
    }) {
        return Err(shift(NameError {
            kind: NameErrorKind::Unsupported,
            span: at..at + 1,
        }));
    }
    let lower = text.to_ascii_lowercase();
    words::structure(&lower)
        .and_then(|graph| graph.molecule(&(0..lower.len())))
        .map_err(shift)
}
