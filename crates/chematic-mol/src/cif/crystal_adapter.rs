//! Periodic CIF reading for the `crystal` feature.

use super::periodic_write::{CifSpaceGroupError, write_cif_periodic_structure};
use super::{
    AtomSiteColumns, CellFieldsSeen, CifError, UnitCell, find_atom_site_loop, parse_cif_number,
    scan_cell, strip_cif_comment, strip_esd, tokenize_cif,
};
use crate::cif_symmetry::{self, CifSymmetryError, sites_within_tolerance};
use chematic_core::Element;
use chematic_crystal::{
    CartesianCoord, CrystalError, FractionalCoord, Lattice, Occupancy, PeriodicSite,
    PeriodicStructure, SiteSpecies,
};

/// How a CIF's declared symmetry relates to the sites
/// [`parse_cif_periodic_structure`] (or
/// [`parse_cif_periodic_structure_with_options`]) returns.
///
/// **What `ExpandedExplicitOperations` does *not* claim**: it means
/// only that every symmetry operation *literally written* in the CIF's
/// own `_space_group_symop_operation_xyz` / `_symmetry_equiv_pos_as_xyz`
/// loop (or dotted-tag alias) was applied to the asymmetric unit. The
/// CIF specification technically requires that explicit list to be a
/// *complete* set for the declared space group, but this implementation
/// never cross-checks that against any space-group name, International
/// Tables number, or external database -- it has no space-group
/// database and does not generate operations from a name/number (see
/// `crates/chematic-mol/src/cif_symmetry.rs`'s module docs and
/// `docs/crystal_scope.md`). A file whose explicit list happens to be
/// incomplete or wrong for its stated space group will still expand
/// "successfully" against exactly the operations it wrote down.
/// **"Expanded" here is a faithfulness claim about the CIF's own text,
/// not a correctness/completeness claim against crystallographic
/// convention.**
#[derive(Debug, Clone, PartialEq)]
pub enum CifSymmetryStatus {
    /// No symmetry beyond P1 was declared (or nothing was declared at
    /// all), and no explicit operation list was present: as far as
    /// this file states, the returned sites are already the complete
    /// cell content.
    P1,
    /// Every symmetry operation explicitly listed in the CIF's own
    /// operation-expression tag (loop or single standalone item) was
    /// successfully parsed and applied to the asymmetric unit -- see
    /// this type's own docs above for what this does and does not
    /// claim.
    ExpandedExplicitOperations {
        /// `_symmetry_space_group_name_H-M` / `_space_group_name_H-M_alt`
        /// value, if present.
        space_group_name: Option<String>,
        /// Number of operations in the (parsed, validated) explicit
        /// list that was applied.
        operation_count: usize,
        /// Number of sites in the CIF's original asymmetric unit,
        /// before expansion.
        asymmetric_site_count: usize,
        /// Number of sites in the expanded structure, after
        /// special-position deduplication (`<= operation_count *
        /// asymmetric_site_count`).
        expanded_site_count: usize,
    },
    /// The file declares symmetry beyond P1 that this adapter did
    /// **not** expand -- either because expansion was turned off
    /// (`CifPeriodicParseOptions::expand_explicit_symmetry = false`) or
    /// because there was no parseable explicit operation list to
    /// expand from (a space-group name/number alone, with no operation
    /// loop, is never enough -- see this crate's scope: no
    /// space-group-database lookup, no name/number-to-operations
    /// generation). The returned sites are only the raw asymmetric
    /// unit as literally listed, not a full unit cell.
    UnexpandedSymmetry {
        /// `_symmetry_space_group_name_H-M` / `_space_group_name_H-M_alt`
        /// value, if present (CIF-quoting already stripped by the
        /// tokenizer; not otherwise normalized).
        space_group_name: Option<String>,
        /// Row count of a `_space_group_symop_operation_xyz` /
        /// `_symmetry_equiv_pos_as_xyz` loop (or dotted-tag alias), if
        /// one was present (`0` if none was found -- e.g. a file
        /// naming its space group by number only).
        operation_count: usize,
    },
}

impl CifSymmetryStatus {
    /// `true` for [`Self::P1`] and [`Self::ExpandedExplicitOperations`]
    /// -- the two statuses under which the returned sites are a
    /// genuinely complete unit cell, safe to write back out as a
    /// (nominally P1) CIF via
    /// [`CifPeriodicResult::to_cif_checked`]/[`write_cif_periodic_structure`].
    /// `false` for [`Self::UnexpandedSymmetry`], where the sites are
    /// only an asymmetric unit.
    pub fn is_complete_cell(&self) -> bool {
        matches!(self, Self::P1 | Self::ExpandedExplicitOperations { .. })
    }
}

/// Options for [`parse_cif_periodic_structure_with_options`].
#[derive(Debug, Clone, Copy)]
pub struct CifPeriodicParseOptions {
    /// If `true` (the default via [`parse_cif_periodic_structure`]),
    /// a CIF with a parseable explicit symmetry-operation list is
    /// expanded into a full unit cell. If `false`, the operation list
    /// (if any) is only counted, never parsed/validated/applied -- the
    /// asymmetric unit is returned as-is with
    /// [`CifSymmetryStatus::UnexpandedSymmetry`], matching this
    /// adapter's pre-expansion behavior exactly.
    pub expand_explicit_symmetry: bool,
}

/// Result of [`parse_cif_periodic_structure`] /
/// [`parse_cif_periodic_structure_with_options`].
#[derive(Debug)]
pub struct CifPeriodicResult {
    /// The parsed periodic structure (lattice + sites -- see
    /// [`CifSymmetryStatus`] for whether this is a full cell or only
    /// an asymmetric unit).
    pub structure: PeriodicStructure,
    /// Whether/how the CIF's declared symmetry was expanded.
    pub symmetry: CifSymmetryStatus,
}

impl CifPeriodicResult {
    /// Write as CIF text, refusing when `self.symmetry` is
    /// [`CifSymmetryStatus::UnexpandedSymmetry`] (only an asymmetric
    /// unit -- writing it as a nominal `P 1` cell would falsely
    /// declare it complete). Both [`CifSymmetryStatus::P1`] and
    /// [`CifSymmetryStatus::ExpandedExplicitOperations`] write freely:
    /// in both cases the sites genuinely are a complete cell, even
    /// though [`write_cif_periodic_structure`] always declares the
    /// output's space group as a nominal `P 1` (that is correct here
    /// -- the *geometry* is complete, which is the property that
    /// matters for round-tripping; the output not re-stating the
    /// original space group name/operations is a pre-existing,
    /// documented writer limitation, not new to this method).
    ///
    /// This is the single source of truth for the write-safety
    /// judgment -- `chematic-py`'s `PeriodicStructure.to_cif()`
    /// delegates here rather than re-implementing the check.
    pub fn to_cif_checked(&self) -> Result<String, CifPeriodicError> {
        match &self.symmetry {
            CifSymmetryStatus::P1 | CifSymmetryStatus::ExpandedExplicitOperations { .. } => {
                Ok(write_cif_periodic_structure(&self.structure))
            }
            CifSymmetryStatus::UnexpandedSymmetry {
                space_group_name,
                operation_count,
            } => Err(CifPeriodicError::UnexpandedSymmetryWrite {
                space_group_name: space_group_name.clone(),
                operation_count: *operation_count,
            }),
        }
    }
}

/// Errors from [`parse_cif_periodic_structure`] /
/// [`parse_cif_periodic_structure_with_options`] /
/// [`CifPeriodicResult::to_cif_checked`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CifPeriodicError {
    /// A CIF-level parsing problem (same errors [`parse_cif`](super::parse_cif)
    /// can produce: no atom_site loop, unknown element, bad
    /// coordinate, etc.).
    Cif(CifError),
    /// A `chematic-crystal` validation failure -- non-finite/degenerate
    /// cell, empty species list, occupancy-sum exceeded, etc. Reused
    /// as-is from `chematic_crystal::CrystalError` rather than
    /// re-validated here, so there is exactly one place that decides
    /// what a valid `PeriodicStructure` is.
    Crystal(CrystalError),
    /// An `_atom_site_occupancy` value was present but was neither a
    /// CIF placeholder (`"."`/`"?"`, both treated as full occupancy)
    /// nor parseable as a number.
    InvalidOccupancy(String),
    /// A problem parsing, validating, or applying the CIF's explicit
    /// symmetry-operation list -- see [`CifSymmetryError`] for the
    /// specific failure modes (malformed expression, invalid rotation
    /// matrix, duplicate/missing/conflicting operations, a
    /// special-position collision between differently-composed sites,
    /// or an expansion too large to safely attempt).
    Symmetry(CifSymmetryError),
    /// [`CifPeriodicResult::to_cif_checked`] refused to write: the
    /// structure holds only the asymmetric unit of an unexpanded
    /// space group.
    UnexpandedSymmetryWrite {
        space_group_name: Option<String>,
        operation_count: usize,
    },
}

impl core::fmt::Display for CifPeriodicError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Cif(e) => write!(f, "{e}"),
            Self::Crystal(e) => write!(f, "{e}"),
            Self::InvalidOccupancy(s) => write!(f, "invalid occupancy '{s}' in CIF"),
            Self::Symmetry(e) => write!(f, "{e}"),
            Self::UnexpandedSymmetryWrite {
                space_group_name,
                operation_count,
            } => write!(
                f,
                "cannot write CIF: this structure holds only the asymmetric unit of an \
                 unexpanded space group (space_group_name={space_group_name:?}, \
                 {operation_count} symmetry operation(s) declared in the source CIF) -- \
                 writing it back would falsely declare a complete P1 cell; expand the \
                 symmetry first (or re-parse with expand_explicit_symmetry=true) if you \
                 need a full-cell CIF"
            ),
        }
    }
}

impl std::error::Error for CifPeriodicError {}

impl From<CifError> for CifPeriodicError {
    fn from(e: CifError) -> Self {
        Self::Cif(e)
    }
}

impl From<CrystalError> for CifPeriodicError {
    fn from(e: CrystalError) -> Self {
        Self::Crystal(e)
    }
}

impl From<CifSymmetryError> for CifPeriodicError {
    fn from(e: CifSymmetryError) -> Self {
        Self::Symmetry(e)
    }
}

/// Parse an `_atom_site_occupancy` token. `"."`/`"?"` (CIF's own
/// "inapplicable"/"unknown" placeholders) map to full occupancy
/// (`1.0`); anything else must parse as a real number -- deliberately
/// not defaulting a malformed value to `1.0`, since that would
/// silently misreport the source data as fully occupied.
fn parse_occupancy_token(s: &str) -> Result<f64, CifPeriodicError> {
    if s == "." || s == "?" {
        return Ok(1.0);
    }
    strip_esd(s)
        .parse::<f64>()
        .map_err(|_| CifPeriodicError::InvalidOccupancy(s.to_string()))
}

/// Scan `tokens` for `_symmetry_space_group_name_H-M` (or its mmCIF
/// alternate tag) and `_symmetry_Int_Tables_number` (or
/// `_space_group_IT_number`) only -- the explicit operation list itself
/// is scanned/parsed separately, by
/// [`cif_symmetry::scan_operation_sources`]/[`cif_symmetry::resolve_symmetry_operations`].
///
/// # Known gap
///
/// ponytail: an *unquoted* space-group name (e.g. bare `P 1` with no
/// surrounding `'`/`"`) truncates at the first whitespace under this
/// crate's tokenizer (whitespace-delimited outside quotes), so it
/// would read as `"P"` and get misclassified as non-P1. Real CIFs
/// quote this value (and this module's own writer does too), so this
/// is a narrow, known gap rather than a silent one -- widen if an
/// unquoted fixture ever surfaces.
fn scan_symmetry_name_and_number(tokens: &[String]) -> (Option<String>, Option<i64>) {
    let mut space_group_name: Option<String> = None;
    let mut it_number: Option<i64> = None;
    let mut i = 0;
    while i + 1 < tokens.len() {
        match tokens[i].to_ascii_lowercase().as_str() {
            "_symmetry_space_group_name_h-m" | "_space_group_name_h-m_alt" => {
                space_group_name = Some(tokens[i + 1].clone());
            }
            "_symmetry_int_tables_number" | "_space_group_it_number" => {
                it_number = tokens[i + 1].trim().parse::<i64>().ok();
            }
            _ => {}
        }
        i += 1;
    }
    (space_group_name, it_number)
}

/// Classify as [`CifSymmetryStatus::P1`] or
/// [`CifSymmetryStatus::UnexpandedSymmetry`] from the declared
/// name/number plus a raw operation-row count, **without** attempting
/// to parse/validate the operations themselves. Used both when the
/// caller opted out of expansion
/// (`CifPeriodicParseOptions::expand_explicit_symmetry = false`) and
/// when expansion was on but no explicit operation list was found at
/// all (`operation_count == 0` in that case, so this reduces to the
/// pure name/number heuristic).
///
/// Any operation list at all (`operation_count >= 1`), regardless of
/// its own content, is treated as non-P1 -- deliberately dropping this
/// function's predecessor's old quirk of treating a lone listed
/// operator as P1 unconditionally (i.e. even if that one operation
/// were *not* the identity). That old quirk only mattered pre-expansion;
/// now that `expand_explicit_symmetry = true` (the default) fully
/// parses and expands any explicit list -- including a legitimate
/// single-identity-operation list, which just expands trivially to
/// itself -- this classification-only path exists purely for the
/// opt-out case and should report "there is a declared list I did not
/// expand" honestly, not re-derive expansion's own judgment about
/// whether that list happens to be trivial.
fn classify_p1_or_unexpanded(
    space_group_name: Option<String>,
    it_number: Option<i64>,
    operation_count: usize,
) -> CifSymmetryStatus {
    let is_p1_name = space_group_name
        .as_deref()
        .map(|s| {
            let norm: String = s.chars().filter(|c| !c.is_whitespace()).collect();
            norm.eq_ignore_ascii_case("p1")
        })
        .unwrap_or(true); // absent tag doesn't itself claim non-P1
    let is_p1_number = it_number.map(|n| n == 1).unwrap_or(true);

    if !is_p1_name || !is_p1_number || operation_count >= 1 {
        CifSymmetryStatus::UnexpandedSymmetry {
            space_group_name,
            operation_count,
        }
    } else {
        CifSymmetryStatus::P1
    }
}

/// One `_atom_site_*` row's data, before disorder grouping.
struct RawAtomRow {
    label: Option<String>,
    element: Element,
    fractional: FractionalCoord,
    occupancy: f64,
}

struct GroupedAtomRows {
    fractional: FractionalCoord,
    label: Option<String>,
    species: Vec<SiteSpecies>,
}

fn parse_periodic_rows(
    tokens: &[String],
    start: usize,
    columns: AtomSiteColumns,
    lattice: &Lattice,
) -> Result<Vec<RawAtomRow>, CifPeriodicError> {
    let mut rows = Vec::new();
    for row in tokens[start..].chunks(columns.width) {
        if row.len() < columns.width || columns.is_end(row) {
            break;
        }
        let values = [
            parse_cif_number(&row[columns.x])?,
            parse_cif_number(&row[columns.y])?,
            parse_cif_number(&row[columns.z])?,
        ];
        let fractional = if columns.cartesian {
            lattice.cart_to_frac(CartesianCoord::new(values))
        } else {
            FractionalCoord::new(values)
        };
        let occupancy = columns
            .occupancy
            .and_then(|column| row.get(column))
            .map(|token| parse_occupancy_token(token))
            .transpose()?
            .unwrap_or(1.0);
        rows.push(RawAtomRow {
            label: columns.label.and_then(|column| row.get(column)).cloned(),
            element: columns.element(row)?,
            fractional,
            occupancy,
        });
    }
    if rows.is_empty() {
        return Err(CifPeriodicError::Cif(CifError::NoAtomSiteLoop));
    }
    Ok(rows)
}

fn group_periodic_rows(
    rows: Vec<RawAtomRow>,
    lattice: &Lattice,
) -> Result<Vec<PeriodicSite>, CifPeriodicError> {
    let mut grouped: Vec<GroupedAtomRows> = Vec::new();
    for raw in rows {
        let species = SiteSpecies {
            element: raw.element,
            occupancy: Occupancy::new(raw.occupancy)?,
        };
        if let Some(group) = grouped
            .iter_mut()
            .find(|group| sites_within_tolerance(lattice, group.fractional, raw.fractional))
        {
            group.species.push(species);
        } else {
            grouped.push(GroupedAtomRows {
                fractional: raw.fractional,
                label: raw.label,
                species: vec![species],
            });
        }
    }
    grouped
        .into_iter()
        .map(|group| PeriodicSite::new(group.species, group.fractional, group.label))
        .collect::<Result<Vec<_>, _>>()
        .map_err(Into::into)
}

fn finish_periodic_result(
    tokens: &[String],
    lattice: Lattice,
    asymmetric_sites: Vec<PeriodicSite>,
    space_group_name: Option<String>,
    it_number: Option<i64>,
    expand: bool,
) -> Result<CifPeriodicResult, CifPeriodicError> {
    if expand && let Some(operations) = cif_symmetry::resolve_symmetry_operations(tokens)? {
        let expanded = cif_symmetry::expand_sites(&asymmetric_sites, &operations, &lattice)?;
        let structure = PeriodicStructure::new(lattice, expanded)?;
        let symmetry = CifSymmetryStatus::ExpandedExplicitOperations {
            space_group_name,
            operation_count: operations.len(),
            asymmetric_site_count: asymmetric_sites.len(),
            expanded_site_count: structure.site_count(),
        };
        return Ok(CifPeriodicResult {
            structure,
            symmetry,
        });
    }
    let operation_count = if expand {
        0
    } else {
        cif_symmetry::scan_operation_sources(tokens)
            .first()
            .map(Vec::len)
            .unwrap_or(0)
    };
    let structure = PeriodicStructure::new(lattice, asymmetric_sites)?;
    let symmetry = classify_p1_or_unexpanded(space_group_name, it_number, operation_count);
    Ok(CifPeriodicResult {
        structure,
        symmetry,
    })
}

/// Parse a CIF file into a [`PeriodicStructure`], reusing this module's
/// existing tokenizer/cell-scanner/atom-site-loop-finder.
///
/// Additionally reads `_atom_site_occupancy` (defaulting to `1.0` when
/// absent) and groups rows that share a fractional position (within a
/// small internal tolerance) into one [`PeriodicSite`] with multiple
/// [`SiteSpecies`] -- the CIF convention for modeling positional
/// disorder.
///
/// Requires all six `_cell_length_*`/`_cell_angle_*` tags to build a
/// [`Lattice`] (unlike [`parse_cif`](super::parse_cif), which silently
/// defaults any tag it didn't see to `1.0`/`90.0` -- a
/// `PeriodicStructure` cannot tolerate a partially-defaulted cell the
/// way a plain `Molecule` + coordinate list can).
///
/// Thin wrapper around [`parse_cif_periodic_structure_with_options`]
/// with `expand_explicit_symmetry: true` -- the recommended default.
/// See [`CifSymmetryStatus`] for what "expanded" does and does not
/// claim.
///
/// # Examples
///
/// ```
/// use chematic_mol::cif::parse_cif_periodic_structure;
///
/// let cif = "data_NaCl\n\
///     _cell_length_a 5.6402\n_cell_length_b 5.6402\n_cell_length_c 5.6402\n\
///     _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
///     loop_\n_atom_site_label\n_atom_site_type_symbol\n\
///     _atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
///     Na1 Na 0.0 0.0 0.0\nCl1 Cl 0.5 0.5 0.5\n";
/// let result = parse_cif_periodic_structure(cif).unwrap();
/// assert_eq!(result.structure.site_count(), 2);
/// ```
pub fn parse_cif_periodic_structure(input: &str) -> Result<CifPeriodicResult, CifPeriodicError> {
    parse_cif_periodic_structure_with_options(
        input,
        CifPeriodicParseOptions {
            expand_explicit_symmetry: true,
        },
    )
}

/// [`parse_cif_periodic_structure`] with explicit control over whether
/// a parseable symmetry-operation list gets expanded (see
/// [`CifPeriodicParseOptions`]).
///
/// Only symmetry operations **literally written** in the CIF's own
/// `_space_group_symop_operation_xyz` / `_symmetry_equiv_pos_as_xyz`
/// tag (or dotted-tag alias) are ever applied -- this never generates
/// operations from a space-group name or International Tables number,
/// and never consults any space-group database (see
/// `crates/chematic-mol/src/cif_symmetry.rs` and
/// `docs/crystal_scope.md`).
///
/// # Examples
///
/// A CIF with an explicit inversion center expands to 2 sites:
///
/// ```
/// use chematic_mol::cif::{
///     CifPeriodicParseOptions, CifSymmetryStatus, parse_cif_periodic_structure_with_options,
/// };
///
/// let cif = "data_x\n\
///     _cell_length_a 5.0\n_cell_length_b 5.0\n_cell_length_c 5.0\n\
///     _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
///     loop_\n_symmetry_equiv_pos_as_xyz\n'x,y,z'\n'-x,-y,-z'\n\
///     loop_\n_atom_site_label\n_atom_site_type_symbol\n\
///     _atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
///     C1 C 0.1 0.2 0.3\n";
/// let result = parse_cif_periodic_structure_with_options(
///     cif,
///     CifPeriodicParseOptions { expand_explicit_symmetry: true },
/// ).unwrap();
/// assert_eq!(result.structure.site_count(), 2);
/// assert!(matches!(result.symmetry, CifSymmetryStatus::ExpandedExplicitOperations { .. }));
/// ```
pub fn parse_cif_periodic_structure_with_options(
    input: &str,
    options: CifPeriodicParseOptions,
) -> Result<CifPeriodicResult, CifPeriodicError> {
    parse_periodic(input, options.expand_explicit_symmetry, false).map_err(|e| match e {
        CifSpaceGroupError::Periodic(e) => e,
        CifSpaceGroupError::SpaceGroup(e) => {
            unreachable!("space-group table not consulted: {e}")
        }
    })
}

pub(super) fn parse_periodic(
    input: &str,
    expand: bool,
    space_group_table: bool,
) -> Result<CifPeriodicResult, CifSpaceGroupError> {
    let clean: String = input
        .lines()
        .map(strip_cif_comment)
        .collect::<Vec<_>>()
        .join("\n");
    let tokens = tokenize_cif(&clean);

    let (cell, _has_cell, seen): (UnitCell, bool, CellFieldsSeen) = scan_cell(&tokens);
    if !seen.all() {
        return Err(CifError::MissingCellParameters.into());
    }
    let lattice =
        Lattice::from_parameters(cell.a, cell.b, cell.c, cell.alpha, cell.beta, cell.gamma)?;

    let (space_group_name, it_number) = scan_symmetry_name_and_number(&tokens);

    let (headers, data_start) = find_atom_site_loop(&tokens)?;
    let columns = AtomSiteColumns::from_headers(&headers)?;
    let rows = parse_periodic_rows(&tokens, data_start, columns, &lattice)?;
    let asymmetric_sites = group_periodic_rows(rows, &lattice)?;
    if space_group_table
        && cif_symmetry::scan_operation_sources(&tokens).is_empty()
        && let Some(operations) = cif_symmetry::declared_space_group_operations(
            &tokens,
            lattice.lengths(),
            lattice.angles_degrees(),
        )
        .map_err(CifSpaceGroupError::SpaceGroup)?
    {
        let expanded = cif_symmetry::expand_sites(&asymmetric_sites, &operations, &lattice)?;
        let structure = PeriodicStructure::new(lattice, expanded)?;
        let symmetry = CifSymmetryStatus::ExpandedExplicitOperations {
            space_group_name,
            operation_count: operations.len(),
            asymmetric_site_count: asymmetric_sites.len(),
            expanded_site_count: structure.site_count(),
        };
        return Ok(CifPeriodicResult {
            structure,
            symmetry,
        });
    }
    Ok(finish_periodic_result(
        &tokens,
        lattice,
        asymmetric_sites,
        space_group_name,
        it_number,
        expand,
    )?)
}
