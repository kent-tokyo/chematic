//! CIF (Crystallographic Information File) parser and writer.
//!
//! ## Scope
//!
//! Extracts **atomic positions** and converts fractional coordinates to
//! orthogonal Ångström coordinates.  Symmetry expansion (space group /
//! symmetry operations) is **not** performed — only atoms listed in the
//! `_atom_site_*` loop are returned (effectively P1 treatment).
//!
//! ## CIF structure
//!
//! ```text
//! data_NaCl
//! _cell_length_a   5.6402
//! _cell_length_b   5.6402
//! _cell_length_c   5.6402
//! _cell_angle_alpha  90.000
//! _cell_angle_beta   90.000
//! _cell_angle_gamma  90.000
//!
//! loop_
//! _atom_site_label
//! _atom_site_type_symbol
//! _atom_site_fract_x
//! _atom_site_fract_y
//! _atom_site_fract_z
//! Na1  Na  0.00000  0.00000  0.00000
//! Cl1  Cl  0.50000  0.50000  0.50000
//! ```
//!
//! ## Fractional → Orthogonal conversion (IUCr convention)
//!
//! ```text
//! X = a·fx + b·cos(γ)·fy + c·cos(β)·fz
//! Y =        b·sin(γ)·fy + c·(cos(α)−cos(β)cos(γ))/sin(γ)·fz
//! Z =                      (V/(a·b·sin(γ)))·fz
//! ```

use chematic_core::{Atom, Element, Molecule, MoleculeBuilder};

// ---------------------------------------------------------------------------
// Public types
// ---------------------------------------------------------------------------

/// Unit cell parameters (lengths in Å, angles in degrees).
#[derive(Debug, Clone, PartialEq)]
pub struct UnitCell {
    pub a: f64,
    pub b: f64,
    pub c: f64,
    pub alpha: f64,
    pub beta: f64,
    pub gamma: f64,
}

impl UnitCell {
    /// Validate lengths, angles and numerical invertibility of the cell.
    ///
    /// Lengths must be finite and positive; angles must lie strictly between
    /// 0 and 180 degrees. The dimensionless Gram determinant must exceed
    /// `1e-12`, and the volume must be finite and positive. Near-singular cells
    /// below this numerical threshold are rejected as well as singular cells.
    pub fn validate(&self) -> Result<(), CifError> {
        for (name, value) in [("a", self.a), ("b", self.b), ("c", self.c)] {
            if !value.is_finite() || value <= 0.0 {
                return Err(CifError::InvalidCellParameters(format!(
                    "length {name} must be finite and positive, got {value}"
                )));
            }
        }
        for (name, value) in [
            ("alpha", self.alpha),
            ("beta", self.beta),
            ("gamma", self.gamma),
        ] {
            if !value.is_finite() || value <= 0.0 || value >= 180.0 {
                return Err(CifError::InvalidCellParameters(format!(
                    "angle {name} must be finite and between 0 and 180 degrees, got {value}"
                )));
            }
        }
        let ca = self.alpha.to_radians().cos();
        let cb = self.beta.to_radians().cos();
        let cg = self.gamma.to_radians().cos();
        let determinant = 1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg;
        if determinant <= 1e-12 {
            return Err(CifError::InvalidCellParameters(format!(
                "cell is singular or numerically near-singular (Gram determinant {determinant})"
            )));
        }
        let volume = self.volume();
        if !volume.is_finite() || volume <= 0.0 {
            return Err(CifError::InvalidCellParameters(format!(
                "unit cell volume must be finite and positive, got {volume}"
            )));
        }
        Ok(())
    }

    /// Volume in Å³.
    pub fn volume(&self) -> f64 {
        let (ca, cb, cg) = (
            self.alpha.to_radians().cos(),
            self.beta.to_radians().cos(),
            self.gamma.to_radians().cos(),
        );
        self.a * self.b * self.c * (1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg).sqrt()
    }

    /// Convert fractional coordinates to orthogonal Å.
    pub fn frac_to_cart(&self, fx: f64, fy: f64, fz: f64) -> (f64, f64, f64) {
        let ca = self.alpha.to_radians().cos();
        let cb = self.beta.to_radians().cos();
        let sg = self.gamma.to_radians().sin();
        let cg = self.gamma.to_radians().cos();
        let x = self.a * fx + self.b * cg * fy + self.c * cb * fz;
        let y = self.b * sg * fy + self.c * ((ca - cb * cg) / sg) * fz;
        let z = (self.volume() / (self.a * self.b * sg)) * fz;
        (x, y, z)
    }
}

impl Default for UnitCell {
    fn default() -> Self {
        Self {
            a: 1.0,
            b: 1.0,
            c: 1.0,
            alpha: 90.0,
            beta: 90.0,
            gamma: 90.0,
        }
    }
}

/// Result of parsing a CIF file.
pub struct CifResult {
    /// Molecular topology (atoms; no bonds).
    pub mol: Molecule,
    /// Atomic coordinates in orthogonal Ångströms as `(x, y, z)` tuples.
    pub coords: Vec<(f64, f64, f64)>,
    /// Unit cell parameters, if present in the file.
    pub cell: Option<UnitCell>,
}

/// Resource limits applied while parsing a plain CIF document.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CifParseLimits {
    /// Maximum UTF-8 input size, in bytes.
    pub max_input_bytes: usize,
    /// Maximum physical line size, in bytes.
    pub max_line_bytes: usize,
    /// Maximum number of tokens produced by the CIF tokenizer.
    pub max_tokens: usize,
    /// Maximum number of atom-site rows returned.
    pub max_atoms: usize,
}

impl Default for CifParseLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 256 * 1024 * 1024,
            max_line_bytes: 1024 * 1024,
            max_tokens: 10_000_000,
            max_atoms: 1_000_000,
        }
    }
}

// ---------------------------------------------------------------------------
// Error type
// ---------------------------------------------------------------------------

/// Errors that can occur when parsing or writing CIF files.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CifError {
    /// No `_atom_site_*` loop with coordinates was found.
    NoAtomSiteLoop,
    /// The atom site loop lacked at least one coordinate column.
    MissingCoordinateColumns,
    /// An element symbol or label could not be resolved.
    UnknownElement(String),
    /// A coordinate value is invalid, non-finite, or overflows during conversion.
    InvalidCoordinate(String),
    /// The unit cell has invalid lengths, angles, volume or numerical invertibility.
    InvalidCellParameters(String),
    /// The atom site loop uses fractional coordinates but the CIF contains no
    /// `_cell_length_*` / `_cell_angle_*` parameters to convert them.
    MissingCellParameters,
    /// The document exceeded a configured resource limit.
    ResourceLimit {
        resource: &'static str,
        actual: usize,
        limit: usize,
    },
}

impl core::fmt::Display for CifError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::NoAtomSiteLoop => write!(f, "no _atom_site_* loop found in CIF"),
            Self::MissingCoordinateColumns => {
                write!(
                    f,
                    "atom_site loop requires a complete fract_x/y/z or Cartn_x/y/z set"
                )
            }
            Self::UnknownElement(s) => write!(f, "unknown element '{s}' in CIF"),
            Self::InvalidCoordinate(s) => write!(f, "invalid coordinate '{s}' in CIF"),
            Self::InvalidCellParameters(s) => write!(f, "invalid cell parameters: {s}"),
            Self::MissingCellParameters => write!(
                f,
                "fractional coordinates present but no _cell_length_*/_cell_angle_* parameters found"
            ),
            Self::ResourceLimit {
                resource,
                actual,
                limit,
            } => write!(
                f,
                "CIF: {resource} has size {actual}, exceeding limit {limit}"
            ),
        }
    }
}

impl std::error::Error for CifError {}

// ---------------------------------------------------------------------------
// Parser
// ---------------------------------------------------------------------------

/// Parse a CIF file and return atoms with orthogonal coordinates.
///
/// Only the first `data_` block is parsed.  Symmetry expansion is **not**
/// performed; returned atoms are exactly those listed in the `_atom_site_*`
/// loop.
/// Strip a CIF comment from one line, respecting single- and double-quoted
/// strings (a `#` inside quotes is not a comment delimiter).
///
/// `pub(crate)`: shared with [`crate::mmcif`], which reuses this crate's
/// existing STAR/CIF tokenizing layer rather than re-implementing it --
/// see that module's top-level docs.
pub(crate) fn strip_cif_comment(line: &str) -> &str {
    let mut quote = None;
    let mut token_start = true;
    for (i, c) in line.char_indices() {
        if let Some(delimiter) = quote {
            if c == delimiter
                && line[i + c.len_utf8()..]
                    .chars()
                    .next()
                    .is_none_or(char::is_whitespace)
            {
                quote = None;
            }
            continue;
        }
        if c == '#' {
            return &line[..i];
        }
        if (c == '\'' || c == '"') && token_start {
            quote = Some(c);
        }
        token_start = c.is_whitespace();
    }
    line
}

/// Resolve an element from a raw `_atom_site_type_symbol` or
/// `_atom_site_label` token, stripping trailing digits and oxidation-state
/// signs (e.g. `"Na1"`, `"Cu2+"`, `"Fe3+"`, `"O2-"`).
///
/// Shared by [`parse_cif`]'s row loop and the `crystal`-feature adapter
/// (`parse_cif_periodic_structure`) so both resolve elements identically.
///
/// `pub(crate)`: also reused by [`crate::mmcif`] for `_atom_site.type_symbol`.
pub(crate) fn resolve_element(elem_raw: &str) -> Result<Element, CifError> {
    let elem_str = elem_raw.trim_end_matches(|c: char| c.is_ascii_digit() || c == '+' || c == '-');
    Element::from_symbol(elem_str).ok_or_else(|| CifError::UnknownElement(elem_str.to_string()))
}

/// Which of the six `_cell_length_*`/`_cell_angle_*` tags [`scan_cell`]
/// actually saw while scanning.
#[derive(Debug, Clone, Copy, Default)]
struct CellFieldsSeen {
    a: bool,
    b: bool,
    c: bool,
    alpha: bool,
    beta: bool,
    gamma: bool,
}

impl CellFieldsSeen {
    /// `true` only if every one of the six tags was present.
    ///
    /// Only consumed by the `crystal`-feature adapter today; allowed dead
    /// otherwise rather than gating the whole method behind `#[cfg]`.
    #[cfg_attr(not(feature = "crystal"), allow(dead_code))]
    fn all(&self) -> bool {
        self.a && self.b && self.c && self.alpha && self.beta && self.gamma
    }
}

/// Scan `tokens` for `_cell_length_*`/`_cell_angle_*` tags, building a
/// [`UnitCell`] from [`UnitCell::default`].
///
/// Returns `(cell, has_cell, seen)`. `has_cell` mirrors [`parse_cif`]'s
/// original behavior exactly (`true` iff `_cell_length_a` specifically was
/// seen -- a pre-existing quirk, not normalized here, so as not to change
/// `parse_cif`'s behavior on a CIF with some but not all six tags present).
/// `seen` is the honest per-tag signal: callers that need all six present
/// (e.g. the `crystal` adapter, which cannot build a `Lattice` from a
/// partially-defaulted cell) should check `seen.all()` instead of
/// `has_cell`.
fn scan_cell(tokens: &[String]) -> (UnitCell, bool, CellFieldsSeen) {
    let mut cell = UnitCell::default();
    let mut has_cell = false;
    let mut seen = CellFieldsSeen::default();
    let mut i = 0;
    while i + 1 < tokens.len() {
        match tokens[i].to_ascii_lowercase().as_str() {
            "_cell_length_a" => {
                cell.a = parse_esd(&tokens[i + 1]).unwrap_or(cell.a);
                has_cell = true;
                seen.a = true;
            }
            "_cell_length_b" => {
                cell.b = parse_esd(&tokens[i + 1]).unwrap_or(cell.b);
                seen.b = true;
            }
            "_cell_length_c" => {
                cell.c = parse_esd(&tokens[i + 1]).unwrap_or(cell.c);
                seen.c = true;
            }
            "_cell_angle_alpha" => {
                cell.alpha = parse_esd(&tokens[i + 1]).unwrap_or(cell.alpha);
                seen.alpha = true;
            }
            "_cell_angle_beta" => {
                cell.beta = parse_esd(&tokens[i + 1]).unwrap_or(cell.beta);
                seen.beta = true;
            }
            "_cell_angle_gamma" => {
                cell.gamma = parse_esd(&tokens[i + 1]).unwrap_or(cell.gamma);
                seen.gamma = true;
            }
            _ => {}
        }
        i += 1;
    }
    (cell, has_cell, seen)
}

/// Find the first `loop_` block whose header tags include an
/// `_atom_site_*` tag. Returns `(lowercased column headers, token index
/// where the data rows begin)`.
fn find_atom_site_loop(tokens: &[String]) -> Result<(Vec<String>, usize), CifError> {
    let mut i = 0;
    while i < tokens.len() {
        if tokens[i].as_str() == "loop_" {
            let mut j = i + 1;
            let mut headers: Vec<String> = Vec::new();
            while j < tokens.len() && tokens[j].starts_with('_') {
                headers.push(tokens[j].to_ascii_lowercase());
                j += 1;
            }
            if headers.iter().any(|h| h.starts_with("_atom_site_")) {
                if headers.is_empty() {
                    return Err(CifError::NoAtomSiteLoop);
                }
                return Ok((headers, j));
            }
            i = j;
        } else {
            i += 1;
        }
    }
    Err(CifError::NoAtomSiteLoop)
}

#[derive(Clone, Copy)]
struct AtomSiteColumns {
    width: usize,
    element: Option<usize>,
    label: Option<usize>,
    x: usize,
    y: usize,
    z: usize,
    #[cfg(feature = "crystal")]
    occupancy: Option<usize>,
    cartesian: bool,
}

impl AtomSiteColumns {
    fn from_headers(headers: &[String]) -> Result<Self, CifError> {
        let col = |name: &str| headers.iter().position(|header| header == name);
        // All three components must describe the same coordinate system.
        // Prefer a complete fractional set; a stray fractional column must
        // not override a complete Cartesian set or be mixed into it.
        let complete = |prefix: &str| {
            Some((
                col(&format!("_atom_site_{prefix}_x"))?,
                col(&format!("_atom_site_{prefix}_y"))?,
                col(&format!("_atom_site_{prefix}_z"))?,
            ))
        };
        let (x, y, z, cartesian) = if let Some((x, y, z)) = complete("fract") {
            (x, y, z, false)
        } else if let Some((x, y, z)) = complete("cartn") {
            (x, y, z, true)
        } else {
            return Err(CifError::MissingCoordinateColumns);
        };
        Ok(Self {
            width: headers.len(),
            element: col("_atom_site_type_symbol"),
            label: col("_atom_site_label"),
            x,
            y,
            z,
            #[cfg(feature = "crystal")]
            occupancy: col("_atom_site_occupancy"),
            cartesian,
        })
    }

    fn is_end(self, row: &[String]) -> bool {
        row[0] == "loop_" || row[0].starts_with("data_")
    }

    fn element(self, row: &[String]) -> Result<Element, CifError> {
        let raw = self
            .element
            .and_then(|column| row.get(column))
            .or_else(|| self.label.and_then(|column| row.get(column)))
            .map(String::as_str)
            .unwrap_or("X");
        resolve_element(raw)
    }
}

fn parse_cif_number(token: &str) -> Result<f64, CifError> {
    strip_esd(token)
        .parse::<f64>()
        .ok()
        .filter(|value| value.is_finite())
        .ok_or_else(|| CifError::InvalidCoordinate(token.to_owned()))
}

fn validate_fractional_cell(cell: &UnitCell, has_cell: bool) -> Result<(), CifError> {
    if !has_cell {
        return Err(CifError::MissingCellParameters);
    }
    cell.validate()
}

fn validate_plain_cif_input(input: &str, limits: &CifParseLimits) -> Result<Vec<String>, CifError> {
    if input.len() > limits.max_input_bytes {
        return Err(CifError::ResourceLimit {
            resource: "input bytes",
            actual: input.len(),
            limit: limits.max_input_bytes,
        });
    }
    if let Some(actual) = input.lines().map(str::len).max()
        && actual > limits.max_line_bytes
    {
        return Err(CifError::ResourceLimit {
            resource: "line bytes",
            actual,
            limit: limits.max_line_bytes,
        });
    }
    let clean = input
        .lines()
        .map(strip_cif_comment)
        .collect::<Vec<_>>()
        .join("\n");
    let tokens = tokenize_cif(&clean);
    if tokens.len() > limits.max_tokens {
        return Err(CifError::ResourceLimit {
            resource: "tokens",
            actual: tokens.len(),
            limit: limits.max_tokens,
        });
    }
    Ok(tokens)
}

struct PlainCifAtoms {
    mol: Molecule,
    coords: Vec<(f64, f64, f64)>,
}

fn parse_plain_cif_rows(
    tokens: &[String],
    start: usize,
    columns: AtomSiteColumns,
    cell: &UnitCell,
    limits: &CifParseLimits,
) -> Result<PlainCifAtoms, CifError> {
    let mut builder = MoleculeBuilder::new();
    let mut coords = Vec::new();
    for row in tokens[start..].chunks(columns.width) {
        if row.len() < columns.width || columns.is_end(row) {
            break;
        }
        if coords.len() >= limits.max_atoms {
            return Err(CifError::ResourceLimit {
                resource: "atom rows",
                actual: coords.len() + 1,
                limit: limits.max_atoms,
            });
        }
        let values = (
            parse_cif_number(&row[columns.x])?,
            parse_cif_number(&row[columns.y])?,
            parse_cif_number(&row[columns.z])?,
        );
        let coord = if columns.cartesian {
            values
        } else {
            cell.frac_to_cart(values.0, values.1, values.2)
        };
        if !coord.0.is_finite() || !coord.1.is_finite() || !coord.2.is_finite() {
            return Err(CifError::InvalidCoordinate(
                "fractional-to-Cartesian conversion produced a non-finite value".into(),
            ));
        }
        builder.add_atom(Atom::new(columns.element(row)?));
        coords.push(coord);
    }
    if coords.is_empty() {
        return Err(CifError::NoAtomSiteLoop);
    }
    Ok(PlainCifAtoms {
        mol: builder.build(),
        coords,
    })
}

pub fn parse_cif(input: &str) -> Result<CifResult, CifError> {
    parse_cif_with_limits(input, &CifParseLimits::default())
}

/// Parse a CIF file with explicit resource limits.
pub fn parse_cif_with_limits(input: &str, limits: &CifParseLimits) -> Result<CifResult, CifError> {
    let tokens = validate_plain_cif_input(input, limits)?;
    let (cell, has_cell, _cell_fields_seen) = scan_cell(&tokens);
    let (headers, data_start) = find_atom_site_loop(&tokens)?;
    let columns = AtomSiteColumns::from_headers(&headers)?;
    if !columns.cartesian {
        validate_fractional_cell(&cell, has_cell)?;
    }
    let parsed = parse_plain_cif_rows(&tokens, data_start, columns, &cell, limits)?;
    Ok(CifResult {
        mol: parsed.mol,
        coords: parsed.coords,
        cell: if has_cell { Some(cell) } else { None },
    })
}

// ---------------------------------------------------------------------------
// Writer
// ---------------------------------------------------------------------------

mod bonds;
pub use bonds::{CifBondWriteError, write_cif_with_bonds_checked};
mod writer;
pub use writer::{write_cif, write_cif_checked};

// ---------------------------------------------------------------------------
// CIF tokenizer
// ---------------------------------------------------------------------------

/// `pub(crate)`: shared low-level STAR/CIF tokenizer, reused by
/// [`crate::mmcif`] rather than re-implemented (mmCIF is the same
/// underlying STAR syntax, just a different category-tag convention --
/// `_atom_site.Cartn_x` vs. this module's `_atom_site_fract_x`).
pub(crate) fn tokenize_cif(input: &str) -> Vec<String> {
    let mut tokens: Vec<String> = Vec::new();
    let chars: Vec<char> = input.chars().collect();
    let len = chars.len();
    let mut i = 0;

    while i < len {
        let ch = chars[i];
        // Skip whitespace.
        if ch.is_whitespace() {
            i += 1;
            continue;
        }

        // Semicolon text block (starts at column 0 on a new line).
        if ch == ';' && (i == 0 || chars[i - 1] == '\n') {
            i += 1;
            let start = i;
            while i < len {
                if chars[i] == '\n' && i + 1 < len && chars[i + 1] == ';' {
                    break;
                }
                i += 1;
            }
            // Skip the text content (we don't use it for atom sites).
            tokens.push(chars[start..i].iter().collect());
            i += 2; // skip '\n;'
            continue;
        }

        // Single-quoted string.
        if ch == '\'' {
            i += 1;
            let start = i;
            while i < len && !(chars[i] == '\'' && (i + 1 == len || chars[i + 1].is_whitespace())) {
                i += 1;
            }
            tokens.push(chars[start..i].iter().collect());
            if i < len {
                i += 1;
            }
            continue;
        }

        // Double-quoted string.
        if ch == '"' {
            i += 1;
            let start = i;
            while i < len && !(chars[i] == '"' && (i + 1 == len || chars[i + 1].is_whitespace())) {
                i += 1;
            }
            tokens.push(chars[start..i].iter().collect());
            if i < len {
                i += 1;
            }
            continue;
        }

        // Regular token.
        let start = i;
        while i < len && !chars[i].is_whitespace() {
            i += 1;
        }
        tokens.push(chars[start..i].iter().collect());
    }
    tokens
}

/// `pub(crate)`: shared with [`crate::mmcif`] (esd-suffix stripping is a
/// general CIF numeric-literal rule, not specific to small-molecule tags).
pub(crate) fn strip_esd(s: &str) -> &str {
    s.find('(').map_or(s, |pos| &s[..pos])
}

pub(crate) fn parse_esd(s: &str) -> Option<f64> {
    strip_esd(s).parse::<f64>().ok()
}

// ---------------------------------------------------------------------------
// `crystal` feature: PeriodicStructure adapter
// ---------------------------------------------------------------------------
//
// Bridges this module's existing tokenizer/cell-scanner/atom-site-loop
// parsing (above) to `chematic_crystal::PeriodicStructure`. Reuses
// `resolve_element`/`scan_cell`/`find_atom_site_loop`/`strip_cif_comment`/
// `tokenize_cif`/`strip_esd` rather than re-parsing CIF text -- see
// docs/rfcs/chematic_crystal_foundation.md's "CIF migration" section for
// the original sketch this implements. `parse_cif`/`write_cif`/`UnitCell`
// above are untouched by this section.

#[cfg(feature = "crystal")]
mod periodic_write;

#[cfg(feature = "crystal")]
mod crystal_adapter;

#[cfg(feature = "crystal")]
pub use crate::cif_symmetry::CifSymmetryError;
#[cfg(feature = "crystal")]
pub use crystal_adapter::{
    CifPeriodicError, CifPeriodicParseOptions, CifPeriodicResult, CifSymmetryStatus,
    parse_cif_periodic_structure, parse_cif_periodic_structure_with_options,
};
#[cfg(feature = "crystal")]
pub use periodic_write::{
    CifSpaceGroupError, parse_cif_periodic_structure_with_space_group,
    write_cif_periodic_structure, write_cif_periodic_structure_with_space_group,
};

#[cfg(all(test, feature = "crystal"))]
#[path = "cif/tests.rs"]
mod crystal_tests;

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    #[test]
    fn quoted_tokens_allow_internal_matching_quotes() {
        let cases = [
            ("'O'Connor' next", vec!["O'Connor", "next"]),
            ("\"a\"b\" next", vec!["a\"b", "next"]),
            ("'O'Connor#1' # outside", vec!["O'Connor#1"]),
            ("\"a\"b#1\" # outside", vec!["a\"b#1"]),
        ];
        for (input, expected) in cases {
            assert_eq!(
                super::tokenize_cif(super::strip_cif_comment(input)),
                expected,
                "{input}"
            );
        }
    }

    #[test]
    fn apostrophe_inside_unquoted_token_does_not_hide_comment() {
        assert_eq!(super::strip_cif_comment("abc'def # comment"), "abc'def ");
        assert_eq!(super::strip_cif_comment("abc\"def # comment"), "abc\"def ");
    }

    use super::*;

    const NACL_CIF: &str = r#"data_NaCl
_cell_length_a   5.6402
_cell_length_b   5.6402
_cell_length_c   5.6402
_cell_angle_alpha  90.000
_cell_angle_beta   90.000
_cell_angle_gamma  90.000

loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Na1  Na  0.00000  0.00000  0.00000
Cl1  Cl  0.50000  0.50000  0.50000
"#;

    #[test]
    fn parses_quoted_atom_label_containing_quote_and_hash() {
        let cif = NACL_CIF.replace("Na1  Na", "'Na'1#site'  Na");
        let parsed = parse_cif(&cif).unwrap();
        assert_eq!(parsed.mol.atom_count(), 2);
        assert_eq!(parsed.coords.len(), 2);
    }

    #[test]
    fn parse_nacl_atom_count() {
        let r = parse_cif(NACL_CIF).unwrap();
        assert_eq!(r.mol.atom_count(), 2);
        assert_eq!(r.coords.len(), 2);
    }

    #[test]
    fn parse_nacl_cell_params() {
        let r = parse_cif(NACL_CIF).unwrap();
        let cell = r.cell.as_ref().unwrap();
        assert!((cell.a - 5.6402).abs() < 1e-4);
        assert!((cell.alpha - 90.0).abs() < 1e-4);
    }

    #[test]
    fn parse_nacl_na_at_origin() {
        let r = parse_cif(NACL_CIF).unwrap();
        let (x, y, z) = r.coords[0];
        assert!(
            x.abs() < 1e-6 && y.abs() < 1e-6 && z.abs() < 1e-6,
            "Na at origin: got ({x}, {y}, {z})"
        );
    }

    #[test]
    fn parse_nacl_cl_at_body_center() {
        let r = parse_cif(NACL_CIF).unwrap();
        let (x, y, z) = r.coords[1];
        let half = 5.6402 / 2.0;
        assert!((x - half).abs() < 1e-3, "Cl x: got {x}, expected ~{half}");
        assert!((y - half).abs() < 1e-3);
        assert!((z - half).abs() < 1e-3);
    }

    #[test]
    fn unit_cell_volume_cubic() {
        let cell = UnitCell {
            a: 5.0,
            b: 5.0,
            c: 5.0,
            alpha: 90.0,
            beta: 90.0,
            gamma: 90.0,
        };
        assert!((cell.volume() - 125.0).abs() < 1e-6);
    }

    #[test]
    fn write_cif_roundtrip() {
        let r = parse_cif(NACL_CIF).unwrap();
        let out = write_cif(&r.mol, &r.coords, r.cell.as_ref());
        assert!(out.contains("data_chematic"));
        let r2 = parse_cif(&out).unwrap();
        assert_eq!(r2.mol.atom_count(), 2);
    }

    #[test]
    fn parse_esd_stripped() {
        let cif = "data_x\n_cell_length_a 5.64(2)\n_cell_length_b 5.64\n_cell_length_c 5.64\n\
                   _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
                   loop_\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
                   Na 0.0 0.0 0.0\n";
        let r = parse_cif(cif).unwrap();
        assert!((r.cell.unwrap().a - 5.64).abs() < 1e-3);
    }

    #[test]
    fn frac_to_cart_cubic_roundtrip() {
        let cell = UnitCell {
            a: 5.0,
            b: 5.0,
            c: 5.0,
            alpha: 90.0,
            beta: 90.0,
            gamma: 90.0,
        };
        let (x, y, z) = cell.frac_to_cart(0.3, 0.4, 0.5);
        let (fx, fy, fz) = writer::cart_to_frac(&cell, x, y, z);
        assert!((fx - 0.3).abs() < 1e-10);
        assert!((fy - 0.4).abs() < 1e-10);
        assert!((fz - 0.5).abs() < 1e-10);
    }

    #[test]
    fn bounded_parser_rejects_oversized_input() {
        let limits = CifParseLimits {
            max_input_bytes: 8,
            ..Default::default()
        };
        assert!(matches!(
            parse_cif_with_limits(NACL_CIF, &limits),
            Err(CifError::ResourceLimit {
                resource: "input bytes",
                ..
            })
        ));
    }

    #[test]
    fn bounded_parser_rejects_long_lines_before_tokenizing() {
        let cif = format!("data_x\n#{}\n{}", "x".repeat(32), NACL_CIF);
        let limits = CifParseLimits {
            max_line_bytes: 16,
            ..Default::default()
        };
        assert!(matches!(
            parse_cif_with_limits(&cif, &limits),
            Err(CifError::ResourceLimit {
                resource: "line bytes",
                ..
            })
        ));
    }

    #[test]
    fn bounded_parser_rejects_token_and_atom_budgets() {
        let token_limits = CifParseLimits {
            max_tokens: 2,
            ..Default::default()
        };
        assert!(matches!(
            parse_cif_with_limits(NACL_CIF, &token_limits),
            Err(CifError::ResourceLimit {
                resource: "tokens",
                ..
            })
        ));

        let atom_limits = CifParseLimits {
            max_atoms: 1,
            ..Default::default()
        };
        assert!(matches!(
            parse_cif_with_limits(NACL_CIF, &atom_limits),
            Err(CifError::ResourceLimit {
                resource: "atom rows",
                ..
            })
        ));
    }
}
