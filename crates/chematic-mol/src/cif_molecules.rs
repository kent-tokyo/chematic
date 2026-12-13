//! Complete molecules from a small-molecule crystal CIF.
//!
//! A crystallographic CIF lists only the asymmetric unit: a molecule may be
//! cut in half by an inversion centre, split across cell faces, or listed
//! alongside alternative (disordered) positions. [`cif_molecules`] turns such
//! a file into whole molecules:
//!
//! 1. Read the `_atom_site_*` rows. With [`CifDisorderPolicy::MajorPart`]
//!    (the default) each `_atom_site_disorder_assembly` keeps only its
//!    `_atom_site_disorder_group` with the largest summed occupancy; rows
//!    without a group are always kept.
//! 2. Apply the symmetry operations written in the CIF itself
//!    (`_space_group_symop_operation_xyz` / `_symmetry_equiv_pos_as_xyz`) to
//!    fill the unit cell, merging images that land on the same site
//!    (special positions). A CIF without an operation list gets the
//!    operations of the space group it declares (Hall symbol, else
//!    Hermann-Mauguin name, else an IT number with one standard setting;
//!    see [`crate::space_group`]). A name that fits several settings, such
//!    as an origin choice left unstated, is refused.
//! 3. Find bonds under periodic boundary conditions, with the same covalent
//!    radius rule the conversion hub uses (`0.4 Å < d <= r1 + r2 +
//!    tolerance`, atoms bonded past their element's maximum lose their
//!    longest bonds).
//! 4. Walk each connected component, giving every atom a lattice
//!    translation so the molecule is contiguous in Cartesian space. A
//!    component that reaches its own translated image is an extended
//!    (polymeric, framework or ionic-lattice) structure: it is reported with
//!    its periodic dimensionality, not turned into a molecule.
//! 5. Symmetry copies of one molecule (the same multiset of asymmetric-unit
//!    rows) are reported once, as the copy that holds the most
//!    asymmetric-unit atoms in place, with the number of copies in the cell.
//! 6. Bond orders, charges and stereo come from the 3D coordinates
//!    (the hub's perception), with each molecule taken as neutral overall so
//!    zwitterions balance. An isolated halogen, alkali or alkaline-earth
//!    atom becomes the usual ion (`[Cl-]`, `[Na+]`, `[Ca+2]`).
//!
//! Only the first data block's first coordinate loop is read.

use std::collections::BTreeMap;

use chematic_core::{AtomIdx, Element, Molecule};
use chematic_crystal::{CrystalError, Lattice};

use crate::cif::{CifError, resolve_element, strip_cif_comment, tokenize_cif};
use crate::cif_symmetry::{self, CifSymmetryError, CifSymmetryOperation};
use crate::hub::{MIN_BOND, max_bonds};
use crate::space_group::SpaceGroupError;

/// How rows marked with `_atom_site_disorder_group` are treated.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum CifDisorderPolicy {
    /// Keep, per disorder assembly, the group with the largest summed
    /// occupancy (ties: the group listed first).
    #[default]
    MajorPart,
    /// Keep every row. Alternative positions then usually bond to each
    /// other, so this is only useful for inspection.
    All,
}

/// Options for [`cif_molecules`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct CifMoleculeOptions {
    /// Extra distance (Å) added to the covalent radius sum. Default 0.40,
    /// the conversion hub's value. Must be finite and non-negative.
    pub bond_tolerance: f64,
    /// Disorder handling. Default [`CifDisorderPolicy::MajorPart`].
    pub disorder: CifDisorderPolicy,
    /// Largest unit-cell atom count accepted after symmetry expansion.
    /// Default 20,000.
    pub max_cell_atoms: usize,
    /// When the CIF lists no symmetry operations, take them from the
    /// declared space group. Default `true`; `false` refuses such files
    /// with [`CifMoleculeError::MissingSymmetryOperations`].
    pub space_group_table: bool,
}

impl Default for CifMoleculeOptions {
    fn default() -> Self {
        Self {
            bond_tolerance: 0.40,
            disorder: CifDisorderPolicy::MajorPart,
            max_cell_atoms: 20_000,
            space_group_table: true,
        }
    }
}

/// One symmetry-distinct molecule.
#[derive(Clone)]
pub struct CrystalMolecule {
    /// The molecule, hydrogens as explicit atoms where the CIF lists them.
    pub molecule: Molecule,
    /// Cartesian coordinates (Å), one per atom, contiguous across cell
    /// boundaries, in the CIF's Cartesian frame.
    pub coordinates: Vec<[f64; 3]>,
    /// `_atom_site_label` of the asymmetric-unit row each atom came from.
    pub source_labels: Vec<String>,
    /// How many copies of this molecule the unit cell holds.
    pub copies_in_cell: usize,
}

impl core::fmt::Debug for CrystalMolecule {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("CrystalMolecule")
            .field("atoms", &self.molecule.atom_count())
            .field("bonds", &self.molecule.bond_count())
            .field("source_labels", &self.source_labels)
            .field("copies_in_cell", &self.copies_in_cell)
            .finish()
    }
}

/// A connected component that bonds to its own lattice translation.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CrystalExtendedComponent {
    /// Periodic dimensionality: 1 (chain), 2 (layer) or 3 (framework).
    pub dimensionality: u8,
    /// Asymmetric-unit labels in the component, sorted, without repeats.
    pub source_labels: Vec<String>,
    /// Atoms of this component inside one unit cell, summed over its
    /// symmetry copies.
    pub atoms_in_cell: usize,
}

/// Result of [`cif_molecules`].
#[derive(Debug, Clone)]
pub struct CifMoleculeSet {
    /// Symmetry-distinct finite molecules, in order of their first
    /// asymmetric-unit atom.
    pub molecules: Vec<CrystalMolecule>,
    /// Symmetry-distinct extended components.
    pub extended: Vec<CrystalExtendedComponent>,
    /// Atoms in the filled unit cell.
    pub cell_atom_count: usize,
    /// Symmetry operations applied (1 for a P1 file without a list).
    pub symmetry_operation_count: usize,
    /// Labels of rows left out by the disorder policy.
    pub dropped_disorder_labels: Vec<String>,
    /// Whether any kept row has a negative disorder group (SHELX `PART -n`:
    /// disorder about a special position, whose symmetry images overlap).
    pub has_special_position_disorder: bool,
}

/// Errors from [`cif_molecules`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CifMoleculeError {
    /// The CIF text could not be read.
    Cif(CifError),
    /// The cell is not a valid lattice.
    Lattice(CrystalError),
    /// The symmetry-operation list is malformed.
    Symmetry(CifSymmetryError),
    /// The declared space group is unknown, fits several settings, or
    /// disagrees with another declaration.
    SpaceGroup(SpaceGroupError),
    /// The CIF names a non-P1 space group but lists no operations (only
    /// with [`CifMoleculeOptions::space_group_table`] off).
    MissingSymmetryOperations {
        /// The declared name or number.
        space_group: String,
    },
    /// The bond tolerance is negative or non-finite.
    InvalidBondTolerance(f64),
    /// The spatial search requires too many periodic bins per atom.
    NeighborSearchTooLarge,
    /// An occupancy value is not finite and non-negative.
    InvalidOccupancy(String),
    /// A coordinate loop ended partway through an atom-site row.
    IncompleteAtomSiteRow {
        row: usize,
        expected: usize,
        actual: usize,
    },
    /// A coordinate loop repeats a header, making column interpretation ambiguous.
    DuplicateAtomSiteColumn { column: String },
    /// The filled cell would exceed [`CifMoleculeOptions::max_cell_atoms`].
    TooManyAtoms {
        /// Upper bound before merging special positions.
        atoms: usize,
        /// The configured limit.
        limit: usize,
    },
}

impl core::fmt::Display for CifMoleculeError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Cif(e) => write!(f, "{e}"),
            Self::Lattice(e) => write!(f, "{e}"),
            Self::Symmetry(e) => write!(f, "{e}"),
            Self::SpaceGroup(e) => write!(f, "{e}"),
            Self::MissingSymmetryOperations { space_group } => write!(
                f,
                "space group {space_group} is not P1 and the CIF lists no symmetry operations"
            ),
            Self::InvalidBondTolerance(value) => write!(
                f,
                "bond tolerance must be finite and non-negative, got {value}"
            ),
            Self::NeighborSearchTooLarge => {
                write!(f, "CIF periodic neighbor search exceeds the bin limit")
            }
            Self::InvalidOccupancy(s) => write!(f, "invalid occupancy '{s}' in CIF"),
            Self::IncompleteAtomSiteRow {
                row,
                expected,
                actual,
            } => write!(f, "atom-site row {row} has {actual} of {expected} values"),
            Self::DuplicateAtomSiteColumn { column } => {
                write!(f, "duplicate CIF atom-site column {column}")
            }
            Self::TooManyAtoms { atoms, limit } => {
                write!(
                    f,
                    "unit cell would hold up to {atoms} atoms; limit is {limit}"
                )
            }
        }
    }
}

impl std::error::Error for CifMoleculeError {}

impl From<CifError> for CifMoleculeError {
    fn from(e: CifError) -> Self {
        Self::Cif(e)
    }
}

impl From<CrystalError> for CifMoleculeError {
    fn from(e: CrystalError) -> Self {
        Self::Lattice(e)
    }
}

impl From<SpaceGroupError> for CifMoleculeError {
    fn from(e: SpaceGroupError) -> Self {
        Self::SpaceGroup(e)
    }
}

impl From<CifSymmetryError> for CifMoleculeError {
    fn from(e: CifSymmetryError) -> Self {
        Self::Symmetry(e)
    }
}

/// Read a crystal CIF and return its complete, symmetry-distinct molecules.
///
/// # Examples
///
/// A molecule on an inversion centre, half of it in the asymmetric unit:
///
/// ```
/// use chematic_mol::cif_molecules::{CifMoleculeOptions, cif_molecules};
///
/// let cif = "data_x
/// _cell_length_a 7.0 _cell_length_b 7.0 _cell_length_c 7.0
/// _cell_angle_alpha 90 _cell_angle_beta 90 _cell_angle_gamma 90
/// loop_ _symmetry_equiv_pos_as_xyz 'x,y,z' '-x,-y,-z'
/// loop_ _atom_site_label _atom_site_type_symbol
/// _atom_site_fract_x _atom_site_fract_y _atom_site_fract_z
/// O1 O 0.1 0.0 0.0
/// ";
/// // O1 and its inversion image are 1.4 Å apart: one O2 molecule built
/// // from a single asymmetric-unit row.
/// let set = cif_molecules(cif, &CifMoleculeOptions::default()).unwrap();
/// assert_eq!(set.molecules.len(), 1);
/// assert_eq!(set.molecules[0].molecule.atom_count(), 2);
/// assert_eq!(set.molecules[0].copies_in_cell, 1);
/// ```
pub fn cif_molecules(
    input: &str,
    options: &CifMoleculeOptions,
) -> Result<CifMoleculeSet, CifMoleculeError> {
    if !options.bond_tolerance.is_finite() || options.bond_tolerance < 0.0 {
        return Err(CifMoleculeError::InvalidBondTolerance(
            options.bond_tolerance,
        ));
    }
    let clean: String = input
        .lines()
        .map(strip_cif_comment)
        .collect::<Vec<_>>()
        .join("\n");
    let tokens = first_block(tokenize_cif(&clean));
    let lattice = read_lattice(&tokens)?;
    let all_rows = read_rows(&tokens, &lattice)?;
    let (rows, dropped) = select_disorder(all_rows, options.disorder)?;
    let operations = symmetry_operations(&tokens, &lattice, options.space_group_table)?;
    let atoms = fill_cell(&rows, &operations, &lattice, options.max_cell_atoms)?;
    check_neighbor_search(&atoms, &rows, &lattice, options.bond_tolerance)?;
    let (atoms, dropped) = if options.disorder == CifDisorderPolicy::MajorPart {
        resolve_clashes(atoms, &rows, &lattice, options.bond_tolerance, dropped)
    } else {
        (atoms, dropped)
    };
    let graph = PeriodicGraph::build(&atoms, &rows, &lattice, options.bond_tolerance);
    let components = graph.components();
    let may_omit_h = !rows.iter().any(|r| r.element == Element::H);
    let mut set = CifMoleculeSet {
        molecules: Vec::new(),
        extended: Vec::new(),
        cell_atom_count: atoms.len(),
        symmetry_operation_count: operations.as_ref().map_or(1, Vec::len),
        dropped_disorder_labels: dropped,
        has_special_position_disorder: rows.iter().any(|r| r.negative_group),
    };
    for class in classify(&components, &atoms) {
        let first = &components[class[0]];
        if first.dimensionality > 0 {
            set.extended
                .push(extended_component(&class, &components, &atoms, &rows));
        } else {
            let rep = representative(&class, &components, &atoms);
            set.molecules.push(build_molecule(
                &components[rep],
                class.len(),
                &atoms,
                &rows,
                &lattice,
                &graph,
                may_omit_h,
            ));
        }
    }
    Ok(set)
}

// ---------------------------------------------------------------------------
// Reading
// ---------------------------------------------------------------------------

/// One kept `_atom_site_*` row.
struct Row {
    label: String,
    element: Element,
    fractional: [f64; 3],
    negative_group: bool,
    occupancy: f64,
    /// Disorder group as `(assembly, group)`; `None` when untagged.
    group: Option<(String, String)>,
}

/// A row before disorder selection.
struct RawRow {
    row: Row,
    occupancy: f64,
    assembly: String,
    group: Option<String>,
}

fn first_block(tokens: Vec<String>) -> Vec<String> {
    let mut seen = false;
    let mut out = Vec::new();
    for t in tokens {
        if t.to_ascii_lowercase().starts_with("data_") {
            if seen {
                break;
            }
            seen = true;
        }
        out.push(t);
    }
    out
}

fn tag_value<'a>(tokens: &'a [String], names: &[&str]) -> Option<&'a str> {
    tokens.windows(2).find_map(|w| {
        let tag = w[0].to_ascii_lowercase();
        names.contains(&tag.as_str()).then_some(w[1].as_str())
    })
}

fn read_lattice(tokens: &[String]) -> Result<Lattice, CifMoleculeError> {
    let names = [
        "_cell_length_a",
        "_cell_length_b",
        "_cell_length_c",
        "_cell_angle_alpha",
        "_cell_angle_beta",
        "_cell_angle_gamma",
    ];
    let mut v = [0.0; 6];
    for (slot, name) in v.iter_mut().zip(names) {
        let dotted = name.replacen("_cell_", "_cell.", 1);
        let token = tag_value(tokens, &[name, &dotted]).ok_or(CifError::MissingCellParameters)?;
        *slot = number(token)?;
    }
    Ok(Lattice::from_parameters(
        v[0], v[1], v[2], v[3], v[4], v[5],
    )?)
}

/// Parse a finite CIF real, retaining an exponent after the uncertainty.
fn finite_cif_number(token: &str) -> Option<f64> {
    let mut rebuilt = String::new();
    let numeric = if let Some(open) = token.find('(') {
        let close = token[open + 1..].find(')')? + open + 1;
        let uncertainty = &token[open + 1..close];
        if uncertainty.is_empty() || !uncertainty.bytes().all(|b| b.is_ascii_digit()) {
            return None;
        }
        let suffix = &token[close + 1..];
        if !suffix.is_empty()
            && (!suffix.starts_with(['e', 'E']) || token[..open].contains(['e', 'E']))
        {
            return None;
        }
        rebuilt.push_str(&token[..open]);
        rebuilt.push_str(suffix);
        rebuilt.as_str()
    } else {
        token
    };
    chematic_3d::xyz::parse_xyz_real(numeric).ok()
}

fn number(token: &str) -> Result<f64, CifError> {
    finite_cif_number(token).ok_or_else(|| CifError::InvalidCoordinate(token.to_owned()))
}

/// Header positions of the coordinate loop.
struct Columns {
    width: usize,
    label: Option<usize>,
    symbol: Option<usize>,
    xyz: [usize; 3],
    cartesian: bool,
    occupancy: Option<usize>,
    assembly: Option<usize>,
    group: Option<usize>,
    calc_flag: Option<usize>,
}

impl Columns {
    fn new(headers: &[String]) -> Option<Self> {
        let col = |name: &str| headers.iter().position(|h| h == name);
        let set = |p: &str| -> Option<[usize; 3]> {
            Some([
                col(&format!("_atom_site_{p}_x"))?,
                col(&format!("_atom_site_{p}_y"))?,
                col(&format!("_atom_site_{p}_z"))?,
            ])
        };
        let (xyz, cartesian) = match set("fract") {
            Some(f) => (f, false),
            None => (set("cartn")?, true),
        };
        Some(Self {
            width: headers.len(),
            label: col("_atom_site_label"),
            symbol: col("_atom_site_type_symbol"),
            xyz,
            cartesian,
            occupancy: col("_atom_site_occupancy"),
            assembly: col("_atom_site_disorder_assembly"),
            group: col("_atom_site_disorder_group"),
            calc_flag: col("_atom_site_calc_flag"),
        })
    }
}

/// The first `loop_` whose headers give a full coordinate set.
fn coordinate_loop(tokens: &[String]) -> Result<(Columns, usize), CifMoleculeError> {
    let mut i = 0;
    let mut partial_coordinates = false;
    while i < tokens.len() {
        if !tokens[i].eq_ignore_ascii_case("loop_") {
            i += 1;
            continue;
        }
        let mut j = i + 1;
        let mut headers = Vec::new();
        while j < tokens.len() && tokens[j].starts_with('_') {
            let header = tokens[j].to_ascii_lowercase();
            headers.push(header.replacen("_atom_site.", "_atom_site_", 1));
            j += 1;
        }
        if let Some(c) = Columns::new(&headers) {
            let mut seen = std::collections::HashSet::new();
            for header in &headers {
                if !seen.insert(header) {
                    return Err(CifMoleculeError::DuplicateAtomSiteColumn {
                        column: header.clone(),
                    });
                }
            }
            return Ok((c, j));
        }
        partial_coordinates |= headers.iter().any(|header| {
            matches!(
                header.as_str(),
                "_atom_site_fract_x"
                    | "_atom_site_fract_y"
                    | "_atom_site_fract_z"
                    | "_atom_site_cartn_x"
                    | "_atom_site_cartn_y"
                    | "_atom_site_cartn_z"
            )
        });
        i = j;
    }
    Err(if partial_coordinates {
        CifError::MissingCoordinateColumns
    } else {
        CifError::NoAtomSiteLoop
    }
    .into())
}

fn is_placeholder(s: &str) -> bool {
    s == "." || s == "?"
}

fn row_element(c: &Columns, row: &[String]) -> Result<Element, CifError> {
    if let Some(sym) = c
        .symbol
        .map(|i| row[i].as_str())
        .filter(|s| !is_placeholder(s))
    {
        return element_symbol(sym);
    }
    let label = c.label.map_or("", |i| row[i].as_str());
    element_symbol(label)
}

/// Element from a type symbol or label: `"Cl"`, `"O2-"`, `"C12A"`, `"D"`.
fn element_symbol(raw: &str) -> Result<Element, CifError> {
    if let Ok(e) = resolve_element(raw) {
        return Ok(e);
    }
    let letters: String = raw.chars().take_while(char::is_ascii_alphabetic).collect();
    if letters.eq_ignore_ascii_case("d") || letters.eq_ignore_ascii_case("t") {
        return Ok(Element::H);
    }
    let two = letters.get(..2).and_then(|s| {
        let mut c = s.chars();
        let first = c.next()?.to_ascii_uppercase();
        Element::from_symbol(&format!("{first}{}", c.next()?.to_ascii_lowercase()))
    });
    let one = letters
        .get(..1)
        .and_then(|s| Element::from_symbol(&s.to_ascii_uppercase()));
    two.or(one)
        .ok_or_else(|| CifError::UnknownElement(raw.to_string()))
}

fn read_rows(tokens: &[String], lattice: &Lattice) -> Result<Vec<RawRow>, CifMoleculeError> {
    let (c, start) = coordinate_loop(tokens)?;
    let mut rows = Vec::new();
    for (row_index, row) in tokens[start..].chunks(c.width).enumerate() {
        let head = row[0].to_ascii_lowercase();
        if head == "loop_" || head == "stop_" || head.starts_with("data_") || head.starts_with('_')
        {
            break;
        }
        if row.len() < c.width {
            return Err(CifMoleculeError::IncompleteAtomSiteRow {
                row: row_index + 1,
                expected: c.width,
                actual: row.len(),
            });
        }
        if c.calc_flag
            .is_some_and(|i| row[i].eq_ignore_ascii_case("dum"))
        {
            continue;
        }
        rows.push(raw_row(&c, row, lattice, row_index)?);
    }
    if rows.is_empty() {
        return Err(CifError::NoAtomSiteLoop.into());
    }
    Ok(rows)
}

fn raw_row(
    c: &Columns,
    row: &[String],
    lattice: &Lattice,
    index: usize,
) -> Result<RawRow, CifMoleculeError> {
    let v = [
        number(&row[c.xyz[0]])?,
        number(&row[c.xyz[1]])?,
        number(&row[c.xyz[2]])?,
    ];
    let fractional = if c.cartesian {
        lattice
            .cart_to_frac(chematic_crystal::CartesianCoord::new(v))
            .0
    } else {
        v
    };
    if !fractional.iter().all(|value| value.is_finite()) {
        return Err(CifError::InvalidCoordinate(
            "Cartesian to fractional conversion overflowed".into(),
        )
        .into());
    }
    let occupancy = match c.occupancy.map(|i| row[i].as_str()) {
        None => 1.0,
        Some(s) if is_placeholder(s) => 1.0,
        Some(s) => {
            let value = finite_cif_number(s)
                .ok_or_else(|| CifMoleculeError::InvalidOccupancy(s.to_string()))?;
            if !value.is_finite() || value < 0.0 {
                return Err(CifMoleculeError::InvalidOccupancy(s.to_string()));
            }
            value
        }
    };
    let text = |i: Option<usize>| i.map(|i| row[i].clone()).filter(|s| !is_placeholder(s));
    let group = text(c.group);
    let label = text(c.label).unwrap_or_else(|| format!("#{}", index + 1));
    let assembly = text(c.assembly).unwrap_or_default();
    Ok(RawRow {
        row: Row {
            label,
            element: row_element(c, row)?,
            fractional,
            negative_group: group.as_deref().is_some_and(|g| g.starts_with('-')),
            occupancy,
            group: group.clone().map(|g| (assembly.clone(), g)),
        },
        occupancy,
        assembly,
        group,
    })
}

/// Apply the disorder policy; returns kept rows and dropped labels.
fn select_disorder(
    rows: Vec<RawRow>,
    policy: CifDisorderPolicy,
) -> Result<(Vec<Row>, Vec<String>), CifMoleculeError> {
    if policy == CifDisorderPolicy::All {
        return Ok((rows.into_iter().map(|r| r.row).collect(), Vec::new()));
    }
    // assembly -> group -> (summed occupancy, first row index)
    let mut score: BTreeMap<&str, BTreeMap<&str, (f64, usize)>> = BTreeMap::new();
    for (i, r) in rows.iter().enumerate() {
        if let Some(g) = &r.group {
            let e = score
                .entry(r.assembly.as_str())
                .or_default()
                .entry(g.as_str())
                .or_insert((0.0, i));
            e.0 += r.occupancy;
            if !e.0.is_finite() {
                return Err(CifMoleculeError::InvalidOccupancy(
                    "disorder group total overflow".into(),
                ));
            }
        }
    }
    let chosen: BTreeMap<String, String> = score
        .iter()
        .map(|(a, groups)| {
            let best = groups
                .iter()
                .max_by(|x, y| x.1.0.total_cmp(&y.1.0).then(y.1.1.cmp(&x.1.1)))
                .map(|(g, _)| g.to_string())
                .unwrap_or_default();
            (a.to_string(), best)
        })
        .collect();
    let mut kept = Vec::new();
    let mut dropped = Vec::new();
    for r in rows {
        let keep = r
            .group
            .as_ref()
            .is_none_or(|g| chosen.get(&r.assembly) == Some(g));
        if keep {
            kept.push(r.row);
        } else {
            dropped.push(r.row.label);
        }
    }
    Ok((kept, dropped))
}

fn symmetry_operations(
    tokens: &[String],
    lattice: &Lattice,
    space_group_table: bool,
) -> Result<Option<Vec<CifSymmetryOperation>>, CifMoleculeError> {
    if let Some(ops) = cif_symmetry::resolve_symmetry_operations(tokens)? {
        return Ok(Some(ops));
    }
    if space_group_table {
        return Ok(cif_symmetry::declared_space_group_operations(
            tokens,
            lattice.lengths(),
            lattice.angles_degrees(),
        )?);
    }
    let name = tag_value(
        tokens,
        &[
            "_symmetry_space_group_name_h-m",
            "_space_group_name_h-m_alt",
        ],
    )
    .filter(|s| !is_placeholder(s));
    let number = tag_value(
        tokens,
        &["_symmetry_int_tables_number", "_space_group_it_number"],
    )
    .filter(|s| !is_placeholder(s));
    let name_p1 = name.is_none_or(|s| {
        s.split_whitespace()
            .collect::<String>()
            .eq_ignore_ascii_case("p1")
    });
    let number_p1 = number.is_none_or(|s| s.trim() == "1");
    if name_p1 && number_p1 {
        return Ok(None);
    }
    Err(CifMoleculeError::MissingSymmetryOperations {
        space_group: name.or(number).unwrap_or_default().to_string(),
    })
}

// ---------------------------------------------------------------------------
// Unit cell
// ---------------------------------------------------------------------------

/// One atom of the filled cell.
struct CellAtom {
    row: usize,
    /// Index of the symmetry operation that generated it (0: identity).
    op: usize,
    fractional: [f64; 3],
    cartesian: [f64; 3],
    identity: bool,
}

const SITE_MERGE_ANGSTROM: f64 = 1e-2;

fn fill_cell(
    rows: &[Row],
    operations: &Option<Vec<CifSymmetryOperation>>,
    lattice: &Lattice,
    limit: usize,
) -> Result<Vec<CellAtom>, CifMoleculeError> {
    let identity_only;
    let ops: &[CifSymmetryOperation] = match operations {
        Some(ops) => ops,
        None => {
            identity_only = Vec::new();
            &identity_only
        }
    };
    let bound = rows.len().saturating_mul(ops.len().max(1));
    if bound > limit {
        return Err(CifMoleculeError::TooManyAtoms {
            atoms: bound,
            limit,
        });
    }
    let mut atoms: Vec<CellAtom> = Vec::with_capacity(bound);
    let mut grid = SiteGrid::new(lattice);
    for (r, row) in rows.iter().enumerate() {
        let mut images = vec![(row.fractional, true, 0)];
        images.extend(
            ops.iter()
                .enumerate()
                .filter(|(_, op)| !cif_symmetry::is_identity(op))
                .map(|(k, op)| (apply(op, row.fractional), false, k + 1)),
        );
        for (f, identity, op) in images {
            if !f.iter().all(|value| value.is_finite()) {
                return Err(CifError::InvalidCoordinate(
                    "symmetry operation produced a non-finite coordinate".into(),
                )
                .into());
            }
            let f = wrap(f);
            // Special positions, and files that list symmetry-generated
            // atoms as rows of their own: an image on an occupied site of
            // the same element is the same atom.
            let mut same = false;
            for k in grid.near(f) {
                if rows[atoms[k].row].element == row.element
                    && sites_coincident(lattice, atoms[k].fractional, f)?
                {
                    same = true;
                    break;
                }
            }
            if !same {
                grid.insert(f, atoms.len());
                atoms.push(CellAtom {
                    row: r,
                    op,
                    fractional: f,
                    cartesian: to_cart(lattice, f),
                    identity,
                });
            }
        }
    }
    Ok(atoms)
}

/// Fractional-coordinate buckets (about 1 Å wide) for finding coincident
/// sites without comparing every pair.
struct SiteGrid {
    bins: [i64; 3],
    cells: std::collections::HashMap<[i64; 3], Vec<usize>>,
}

impl SiteGrid {
    fn new(lattice: &Lattice) -> Self {
        let r = lattice.reciprocal_matrix();
        // Planes spacing d_k = 1 / |b_k|; at least one bin per axis.
        let bins = [0, 1, 2].map(|k| ((1.0 / norm(r[k])).floor() as i64).clamp(1, 1000));
        Self {
            bins,
            cells: std::collections::HashMap::new(),
        }
    }

    fn key(&self, f: [f64; 3]) -> [i64; 3] {
        [0, 1, 2].map(|k| ((f[k] * self.bins[k] as f64).floor() as i64).rem_euclid(self.bins[k]))
    }

    fn insert(&mut self, f: [f64; 3], index: usize) {
        let key = self.key(f);
        self.cells.entry(key).or_default().push(index);
    }

    fn near(&self, f: [f64; 3]) -> impl Iterator<Item = usize> + '_ {
        let c = self.key(f);
        let mut keys: Vec<[i64; 3]> = Vec::with_capacity(27);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let k = [c[0] + dx, c[1] + dy, c[2] + dz];
                    let k = [0, 1, 2].map(|a| k[a].rem_euclid(self.bins[a]));
                    if !keys.contains(&k) {
                        keys.push(k);
                    }
                }
            }
        }
        keys.into_iter()
            .filter_map(|k| self.cells.get(&k))
            .flatten()
            .copied()
    }
}

fn apply(op: &CifSymmetryOperation, f: [f64; 3]) -> [f64; 3] {
    let mut out = [0.0; 3];
    for (i, o) in out.iter_mut().enumerate() {
        *o = op.translation[i].to_f64()
            + (0..3)
                .map(|j| f64::from(op.rotation[i][j]) * f[j])
                .sum::<f64>();
    }
    out
}

fn wrap(f: [f64; 3]) -> [f64; 3] {
    f.map(|x| {
        let w = x.rem_euclid(1.0);
        if w >= 1.0 - 1e-12 { 0.0 } else { w }
    })
}

fn to_cart(lattice: &Lattice, f: [f64; 3]) -> [f64; 3] {
    let m = lattice.matrix();
    [0, 1, 2].map(|k| f[0] * m[0][k] + f[1] * m[1][k] + f[2] * m[2][k])
}

fn sites_coincident(lattice: &Lattice, a: [f64; 3], b: [f64; 3]) -> Result<bool, CifMoleculeError> {
    let d = [0, 1, 2].map(|k| {
        let x = b[k] - a[k];
        x - x.round()
    });
    if norm(to_cart(lattice, d)) < SITE_MERGE_ANGSTROM {
        return Ok(true);
    }
    // Any image inside the Cartesian cutoff must satisfy the reciprocal
    // component bounds. This cheap rejection avoids exact searches for most
    // distinct sites, while preserving skewed-cell cases.
    let reciprocal = lattice.reciprocal_matrix();
    if (0..3).any(|k| d[k].abs() > SITE_MERGE_ANGSTROM * norm(reciprocal[k])) {
        return Ok(false);
    }
    // Search only images that can be within the merge cutoff, instead of
    // enumerating the much larger box needed for a full minimum-image search.
    let mut ranges = [(0i32, 0i32); 3];
    let mut count = 1u64;
    for k in 0..3 {
        let bound = SITE_MERGE_ANGSTROM * norm(reciprocal[k]);
        let lo = (-bound - d[k]).floor() - 1.0;
        let hi = (bound - d[k]).ceil() + 1.0;
        if !lo.is_finite()
            || !hi.is_finite()
            || lo < f64::from(i32::MIN)
            || hi > f64::from(i32::MAX)
        {
            return Err(CifMoleculeError::NeighborSearchTooLarge);
        }
        ranges[k] = (lo as i32, hi as i32);
        let width = (i64::from(ranges[k].1) - i64::from(ranges[k].0) + 1) as u64;
        count = count
            .checked_mul(width)
            .ok_or(CifMoleculeError::NeighborSearchTooLarge)?;
        if count > 1_000_000 {
            return Err(CifMoleculeError::NeighborSearchTooLarge);
        }
    }
    for x in ranges[0].0..=ranges[0].1 {
        for y in ranges[1].0..=ranges[1].1 {
            for z in ranges[2].0..=ranges[2].1 {
                let image = [
                    d[0] + f64::from(x),
                    d[1] + f64::from(y),
                    d[2] + f64::from(z),
                ];
                if norm(to_cart(lattice, image)) < SITE_MERGE_ANGSTROM {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

// ---------------------------------------------------------------------------
// Periodic bond graph
// ---------------------------------------------------------------------------

/// Bonded neighbour `to`, found at lattice translation `shift` from the
/// cell copy of the atom.
#[derive(Clone, Copy)]
struct Edge {
    to: usize,
    shift: [i32; 3],
    length: f64,
}

struct PeriodicGraph {
    adjacency: Vec<Vec<Edge>>,
}

/// A connected component of the periodic graph.
struct Component {
    atoms: Vec<usize>,
    /// Lattice translation of each atom (parallel to `atoms`).
    shifts: Vec<[i32; 3]>,
    dimensionality: u8,
}

impl PeriodicGraph {
    fn build(atoms: &[CellAtom], rows: &[Row], lattice: &Lattice, tolerance: f64) -> Self {
        let radius: Vec<f64> = atoms
            .iter()
            .map(|a| f64::from(rows[a.row].element.covalent_radius()))
            .collect();
        let bonding: Vec<bool> = atoms
            .iter()
            .map(|a| max_bonds(rows[a.row].element.atomic_number()) > 0)
            .collect();
        let rmax = radius.iter().copied().fold(0.0, f64::max);
        let cells = CellList::new(lattice, atoms, 2.0 * rmax + tolerance);
        let m = lattice.matrix();
        let mut adjacency = vec![Vec::new(); atoms.len()];
        for i in (0..atoms.len()).filter(|&i| bonding[i]) {
            for (j, shift) in cells.candidates(atoms[i].fractional) {
                // Each pair once: j > i, or the atom's own image (positive shift).
                if !bonding[j] || j < i || (j == i && shift <= [0, 0, 0]) {
                    continue;
                }
                // H–H contacts are overlapping disorder images or riding
                // hydrogens, never bonds in a molecular crystal.
                if rows[atoms[i].row].element == Element::H
                    && rows[atoms[j].row].element == Element::H
                {
                    continue;
                }
                let n = shift.map(f64::from);
                let v = [0, 1, 2].map(|k| {
                    atoms[j].cartesian[k] - atoms[i].cartesian[k]
                        + n[0] * m[0][k]
                        + n[1] * m[1][k]
                        + n[2] * m[2][k]
                });
                let length = norm(v);
                if length <= MIN_BOND || length > radius[i] + radius[j] + tolerance {
                    continue;
                }
                adjacency[i].push(Edge {
                    to: j,
                    shift,
                    length,
                });
                adjacency[j].push(Edge {
                    to: i,
                    shift: shift.map(|s| -s),
                    length,
                });
            }
        }
        // A Cl/Br/I bonded to anything but another Cl/Br/I (C–Cl, C–I)
        // has no halogen–halogen bond: such a contact is an overlapping
        // disorder image (solvent in two orientations) or a halogen bond.
        // Cl2, Br2 and polyiodides keep theirs.
        let heavy_halogen =
            |k: usize| matches!(rows[atoms[k].row].element.atomic_number(), 17 | 35 | 53);
        let substituent: Vec<bool> = (0..atoms.len())
            .map(|k| heavy_halogen(k) && adjacency[k].iter().any(|e: &Edge| !heavy_halogen(e.to)))
            .collect();
        for (k, list) in adjacency.iter_mut().enumerate() {
            if heavy_halogen(k) {
                list.retain(|e| !(heavy_halogen(e.to) && (substituent[k] || substituent[e.to])));
            }
        }
        let mut graph = Self { adjacency };
        graph.trim_overbonded(atoms, rows);
        graph
    }

    /// Remove the longest bonds of atoms bonded past their element maximum
    /// (as the hub does for Cartesian input). A non-metal atom's contacts
    /// to coordination metals become dative bonds and do not count toward
    /// its maximum, so a metal-bound ether, water or alcohol O keeps both
    /// its own bonds and the metal.
    fn trim_overbonded(&mut self, atoms: &[CellAtom], rows: &[Row]) {
        let metal = |k: usize| chem::is_coordination_metal(rows[atoms[k].row].element);
        for i in 0..self.adjacency.len() {
            let max = max_bonds(rows[atoms[i].row].element.atomic_number());
            let counted = |e: &Edge| metal(i) || !metal(e.to);
            while self.adjacency[i].iter().filter(|e| counted(e)).count() > max {
                let (k, far) = self.adjacency[i]
                    .iter()
                    .copied()
                    .enumerate()
                    .filter(|(_, e)| counted(e))
                    .max_by(|a, b| {
                        // Longest first; ties broken by partner and
                        // translation so the result does not depend on
                        // search order.
                        a.1.length
                            .total_cmp(&b.1.length)
                            .then(a.1.to.cmp(&b.1.to))
                            .then(a.1.shift.cmp(&b.1.shift))
                    })
                    .expect("non-empty");
                self.adjacency[i].remove(k);
                let back = far.shift.map(|s| -s);
                if let Some(p) = self.adjacency[far.to]
                    .iter()
                    .position(|e| e.to == i && e.shift == back)
                {
                    self.adjacency[far.to].remove(p);
                }
            }
        }
    }

    fn components(&self) -> Vec<Component> {
        let n = self.adjacency.len();
        let mut shift: Vec<Option<[i32; 3]>> = vec![None; n];
        let mut out = Vec::new();
        for start in 0..n {
            if shift[start].is_some() {
                continue;
            }
            shift[start] = Some([0, 0, 0]);
            let mut atoms = vec![start];
            let mut cycles = Vec::new();
            let mut k = 0;
            while k < atoms.len() {
                let a = atoms[k];
                let sa = shift[a].expect("visited");
                for e in &self.adjacency[a] {
                    let want = [0, 1, 2].map(|d| sa[d] + e.shift[d]);
                    match shift[e.to] {
                        None => {
                            shift[e.to] = Some(want);
                            atoms.push(e.to);
                        }
                        Some(have) if have != want => {
                            cycles.push([0, 1, 2].map(|d| f64::from(want[d] - have[d])));
                        }
                        Some(_) => {}
                    }
                }
                k += 1;
            }
            let shifts = atoms.iter().map(|&a| shift[a].expect("visited")).collect();
            out.push(Component {
                dimensionality: rank(&cycles),
                atoms,
                shifts,
            });
        }
        out
    }
}

// Bound periodic-bin enumeration before creating any neighbor lists. The
// crystal crate uses the same per-query limit for periodic image searches.
fn check_neighbor_search(
    atoms: &[CellAtom],
    rows: &[Row],
    lattice: &Lattice,
    tolerance: f64,
) -> Result<(), CifMoleculeError> {
    let rmax = atoms
        .iter()
        .map(|atom| f64::from(rows[atom.row].element.covalent_radius()))
        .fold(0.0, f64::max);
    let cutoff = 2.0 * rmax + tolerance;
    if !cutoff.is_finite() || cutoff <= 0.0 {
        return Err(CifMoleculeError::NeighborSearchTooLarge);
    }
    let reciprocal = lattice.reciprocal_matrix();
    let mut count = 1.0;
    for vector in reciprocal {
        let spacing = 1.0 / norm(vector);
        let bins = (spacing / cutoff).floor().clamp(1.0, 256.0);
        let reach = (cutoff * bins / spacing).ceil().max(1.0);
        count *= 2.0 * reach + 1.0;
    }
    if !count.is_finite()
        || count > chematic_crystal::neighbor::MAX_NEIGHBOR_IMAGE_CANDIDATES as f64
    {
        return Err(CifMoleculeError::NeighborSearchTooLarge);
    }
    Ok(())
}

/// Fractional-space bins at least `cutoff` wide (perpendicular to each
/// face), so every partner within `cutoff` sits in a bin `reach` steps away;
/// bins past the cell edge are the wrapped bin plus a lattice translation.
struct CellList {
    bins: [i32; 3],
    reach: [i32; 3],
    members: Vec<Vec<usize>>,
}

impl CellList {
    fn new(lattice: &Lattice, atoms: &[CellAtom], cutoff: f64) -> Self {
        let r = lattice.reciprocal_matrix();
        let spacing = [0, 1, 2].map(|k| 1.0 / norm(r[k]));
        let bins = [0, 1, 2].map(|k| ((spacing[k] / cutoff).floor() as i32).clamp(1, 256));
        let reach =
            [0, 1, 2].map(|k| (cutoff * f64::from(bins[k]) / spacing[k]).ceil().max(1.0) as i32);
        let count = bins.iter().map(|&b| b as usize).product();
        let mut members = vec![Vec::new(); count];
        let mut list = Self {
            bins,
            reach,
            members: Vec::new(),
        };
        for (i, a) in atoms.iter().enumerate() {
            members[list.index(list.bin(a.fractional))].push(i);
        }
        list.members = members;
        list
    }

    fn bin(&self, f: [f64; 3]) -> [i32; 3] {
        [0, 1, 2].map(|k| ((f[k] * f64::from(self.bins[k])) as i32).clamp(0, self.bins[k] - 1))
    }

    fn index(&self, b: [i32; 3]) -> usize {
        ((b[0] * self.bins[1] + b[1]) * self.bins[2] + b[2]) as usize
    }

    /// Atoms (with the lattice translation of their image) in the bins
    /// around fractional position `f`.
    fn candidates(&self, f: [f64; 3]) -> Vec<(usize, [i32; 3])> {
        let c = self.bin(f);
        let mut out = Vec::new();
        for dx in -self.reach[0]..=self.reach[0] {
            for dy in -self.reach[1]..=self.reach[1] {
                for dz in -self.reach[2]..=self.reach[2] {
                    let t = [c[0] + dx, c[1] + dy, c[2] + dz];
                    let shift = [0, 1, 2].map(|k| t[k].div_euclid(self.bins[k]));
                    let wrapped = [0, 1, 2].map(|k| t[k].rem_euclid(self.bins[k]));
                    out.extend(
                        self.members[self.index(wrapped)]
                            .iter()
                            .map(|&j| (j, shift)),
                    );
                }
            }
        }
        out
    }
}

/// Rank of a set of integer cycle vectors (0 to 3).
fn rank(vectors: &[[f64; 3]]) -> u8 {
    let mut basis: Vec<[f64; 3]> = Vec::new();
    for v in vectors {
        let mut w = *v;
        for b in &basis {
            let pivot = (0..3).find(|&k| b[k].abs() > 1e-9).expect("non-zero basis");
            let f = w[pivot] / b[pivot];
            for k in 0..3 {
                w[k] -= f * b[k];
            }
        }
        if w.iter().any(|x| x.abs() > 1e-9) {
            basis.push(w);
            if basis.len() == 3 {
                break;
            }
        }
    }
    basis.len() as u8
}

// ---------------------------------------------------------------------------
// Molecules
// ---------------------------------------------------------------------------

/// Group components that are symmetry copies (same multiset of rows), in
/// order of first appearance.
fn classify(components: &[Component], atoms: &[CellAtom]) -> Vec<Vec<usize>> {
    let mut classes: Vec<(Vec<usize>, Vec<usize>)> = Vec::new();
    let mut by_key: std::collections::HashMap<Vec<usize>, usize> = std::collections::HashMap::new();
    for (c, comp) in components.iter().enumerate() {
        let mut key: Vec<usize> = comp.atoms.iter().map(|&a| atoms[a].row).collect();
        key.sort_unstable();
        match by_key.get(&key) {
            Some(&k) => classes[k].1.push(c),
            None => {
                by_key.insert(key.clone(), classes.len());
                classes.push((key, vec![c]));
            }
        }
    }
    let mut out: Vec<(usize, Vec<usize>)> = classes
        .into_iter()
        .map(|(key, members)| (key[0], members))
        .collect();
    out.sort_by_key(|(first, _)| *first);
    out.into_iter().map(|(_, m)| m).collect()
}

/// The copy holding the most asymmetric-unit atoms in place.
fn representative(class: &[usize], components: &[Component], atoms: &[CellAtom]) -> usize {
    *class
        .iter()
        .max_by_key(|&&c| {
            let comp = &components[c];
            let home = comp.atoms.iter().filter(|&&a| atoms[a].identity).count();
            (home, std::cmp::Reverse(c))
        })
        .expect("non-empty class")
}

fn extended_component(
    class: &[usize],
    components: &[Component],
    atoms: &[CellAtom],
    rows: &[Row],
) -> CrystalExtendedComponent {
    let first = &components[class[0]];
    let mut labels: Vec<String> = first
        .atoms
        .iter()
        .map(|&a| rows[atoms[a].row].label.clone())
        .collect();
    labels.sort();
    labels.dedup();
    CrystalExtendedComponent {
        dimensionality: first.dimensionality,
        source_labels: labels,
        atoms_in_cell: class.iter().map(|&c| components[c].atoms.len()).sum(),
    }
}

/// Neighbour lists of a finite component, indexed by position in `order`.
fn molecule_neighbors(comp: &Component, order: &[usize], graph: &PeriodicGraph) -> Vec<Vec<usize>> {
    let mut position = std::collections::HashMap::with_capacity(order.len());
    for (p, &k) in order.iter().enumerate() {
        position.insert((comp.atoms[k], comp.shifts[k]), p);
    }
    order
        .iter()
        .map(|&k| {
            let s = comp.shifts[k];
            let mut list: Vec<usize> = graph.adjacency[comp.atoms[k]]
                .iter()
                .filter_map(|e| {
                    let at = [0, 1, 2].map(|d| s[d] + e.shift[d]);
                    position.get(&(e.to, at)).copied()
                })
                .collect();
            list.sort_unstable();
            list.dedup();
            list
        })
        .collect()
}

fn build_molecule(
    comp: &Component,
    copies: usize,
    atoms: &[CellAtom],
    rows: &[Row],
    lattice: &Lattice,
    graph: &PeriodicGraph,
    may_omit_h: bool,
) -> CrystalMolecule {
    // Atom order: asymmetric-unit row order, in-place atoms first.
    let mut order: Vec<usize> = (0..comp.atoms.len()).collect();
    order.sort_by_key(|&k| {
        let a = &atoms[comp.atoms[k]];
        (a.row, !a.identity, comp.atoms[k])
    });
    // Translate so the first in-place atom sits at its CIF position.
    let anchor = order
        .iter()
        .copied()
        .find(|&k| atoms[comp.atoms[k]].identity)
        .unwrap_or(order[0]);
    let origin = comp.shifts[anchor];
    let m = lattice.matrix();
    let coordinates: Vec<[f64; 3]> = order
        .iter()
        .map(|&k| {
            let a = &atoms[comp.atoms[k]];
            let t = [0, 1, 2].map(|d| f64::from(comp.shifts[k][d] - origin[d]));
            [0, 1, 2].map(|j| a.cartesian[j] + t[0] * m[0][j] + t[1] * m[1][j] + t[2] * m[2][j])
        })
        .collect();
    let elements: Vec<Element> = order
        .iter()
        .map(|&k| rows[atoms[comp.atoms[k]].row].element)
        .collect();
    let neighbors = molecule_neighbors(comp, &order, graph);
    let mut molecule = chem::molecule(&elements, &coordinates, &neighbors, may_omit_h);
    if elements.len() == 1 {
        set_monatomic_ion(&mut molecule);
    }
    CrystalMolecule {
        molecule,
        coordinates,
        source_labels: order
            .iter()
            .map(|&k| rows[atoms[comp.atoms[k]].row].label.clone())
            .collect(),
        copies_in_cell: copies,
    }
}

/// Isolated halogen, alkali or alkaline-earth atoms are ions.
fn set_monatomic_ion(m: &mut Molecule) {
    let idx = AtomIdx(0);
    let charge = match m.atom(idx).element.atomic_number() {
        9 | 17 | 35 | 53 => -1,
        3 | 11 | 19 | 37 | 55 => 1,
        12 | 20 | 38 | 56 => 2,
        _ => return,
    };
    m.set_charge(idx, charge);
    m.set_hydrogen_count(idx, Some(0));
}

#[path = "cif_molecules_disorder.rs"]
mod disorder;
use disorder::resolve_clashes;

#[path = "cif_molecules_chem.rs"]
mod chem;

#[cfg(test)]
#[path = "cif_molecules_tests.rs"]
mod tests;
