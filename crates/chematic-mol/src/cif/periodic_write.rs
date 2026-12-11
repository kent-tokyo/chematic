//! Periodic-structure CIF writers and the space-group-aware reader.
use super::crystal_adapter::{CifPeriodicError, CifPeriodicResult, parse_periodic};
#[cfg(doc)]
use super::crystal_adapter::{CifSymmetryStatus, parse_cif_periodic_structure};
use crate::space_group::{SpaceGroup, SpaceGroupError};
use chematic_crystal::PeriodicStructure;
#[cfg(doc)]
use chematic_crystal::SiteSpecies;

/// Errors from [`parse_cif_periodic_structure_with_space_group`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CifSpaceGroupError {
    /// Reading or expanding the CIF failed.
    Periodic(CifPeriodicError),
    /// The declared space group is unknown, fits several settings, or
    /// disagrees with another declaration.
    SpaceGroup(SpaceGroupError),
}

impl core::fmt::Display for CifSpaceGroupError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Periodic(e) => write!(f, "{e}"),
            Self::SpaceGroup(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for CifSpaceGroupError {}

impl<E: Into<CifPeriodicError>> From<E> for CifSpaceGroupError {
    fn from(e: E) -> Self {
        Self::Periodic(e.into())
    }
}

/// [`parse_cif_periodic_structure`], and when the CIF lists no symmetry
/// operations, the operations of the space group it declares: Hall
/// symbol, else Hermann-Mauguin name, else an IT number with a single
/// standard setting (see [`crate::space_group`]). Hexagonal or
/// rhombohedral axes for `R` groups follow the cell. A name that fits
/// several settings (an unstated origin choice) is refused.
///
/// The result's status is then
/// [`CifSymmetryStatus::ExpandedExplicitOperations`] with the
/// generated operations counted, as if the file had listed them.
///
/// ```
/// use chematic_mol::cif::parse_cif_periodic_structure_with_space_group;
///
/// let cif = "data_x
/// _cell_length_a 5 _cell_length_b 6 _cell_length_c 7
/// _cell_angle_alpha 90 _cell_angle_beta 100 _cell_angle_gamma 90
/// _symmetry_space_group_name_H-M 'P 21/c'
/// loop_ _atom_site_label _atom_site_type_symbol
/// _atom_site_fract_x _atom_site_fract_y _atom_site_fract_z
/// C1 C 0.1 0.2 0.3
/// ";
/// let result = parse_cif_periodic_structure_with_space_group(cif).unwrap();
/// assert_eq!(result.structure.site_count(), 4);
/// ```
pub fn parse_cif_periodic_structure_with_space_group(
    input: &str,
) -> Result<CifPeriodicResult, CifSpaceGroupError> {
    parse_periodic(input, true, true)
}

/// Write a minimal CIF file (P1, no symmetry operators) from a
/// [`PeriodicStructure`].
///
/// Mirrors [`write_cif`](super::write_cif)'s shape (same cell-parameter
/// tags, same `'P 1'` declaration) but reads a structure's lattice and
/// sites directly instead of a `Molecule` + coordinate list, and
/// additionally emits `_atom_site_occupancy`. A site with more than one
/// [`SiteSpecies`] (disorder) is written as one row per species, all
/// sharing that site's fractional position; when a site has more than
/// one species, each row's label gets a letter suffix (`A`, `B`, ...)
/// appended so every emitted `_atom_site_label` is distinct, even if
/// the site itself carries no label (in which case a
/// `"{symbol}{site_number}"` label is generated).
///
/// This writer never expands or claims symmetry beyond P1 -- it writes
/// exactly the sites `structure` contains, which is honest regardless
/// of how those sites were originally obtained (e.g. round-tripping a
/// [`CifSymmetryStatus::P1`] structure from
/// [`parse_cif_periodic_structure`] is lossless; round-tripping an
/// [`CifSymmetryStatus::UnexpandedSymmetry`] one faithfully preserves
/// only the asymmetric unit that was actually parsed, same as before).
pub fn write_cif_periodic_structure(structure: &PeriodicStructure) -> String {
    write_periodic(structure, None)
}

/// Write `asymmetric_unit` as the asymmetric unit of `group`: the
/// Hermann-Mauguin name, Hall symbol, IT number and full operation list
/// are declared, and only the given sites are listed. Readers that
/// apply the operations (including
/// [`parse_cif_periodic_structure`]) rebuild the full cell.
///
/// The sites are written as given; they are not checked to form an
/// asymmetric unit of `group`.
///
/// ```
/// use chematic_mol::cif::{
///     parse_cif_periodic_structure, parse_cif_periodic_structure_with_options,
///     write_cif_periodic_structure_with_space_group, CifPeriodicParseOptions,
/// };
/// use chematic_mol::space_group::find_space_group;
///
/// let cif = "data_x
/// _cell_length_a 5 _cell_length_b 6 _cell_length_c 7
/// _cell_angle_alpha 90 _cell_angle_beta 100 _cell_angle_gamma 90
/// _symmetry_space_group_name_H-M 'P 21/c'
/// loop_ _atom_site_label _atom_site_type_symbol
/// _atom_site_fract_x _atom_site_fract_y _atom_site_fract_z
/// C1 C 0.1 0.2 0.3
/// ";
/// let asym = parse_cif_periodic_structure_with_options(
///     cif,
///     CifPeriodicParseOptions { expand_explicit_symmetry: false },
/// )
/// .unwrap();
/// let group = find_space_group("P 21/c").unwrap();
/// let text = write_cif_periodic_structure_with_space_group(&asym.structure, group);
/// assert!(text.contains("'-P 2ybc'"));
/// let full = parse_cif_periodic_structure(&text).unwrap();
/// assert_eq!(full.structure.site_count(), 4);
/// ```
pub fn write_cif_periodic_structure_with_space_group(
    asymmetric_unit: &PeriodicStructure,
    group: &SpaceGroup,
) -> String {
    write_periodic(asymmetric_unit, Some(group))
}

fn write_periodic(structure: &PeriodicStructure, group: Option<&SpaceGroup>) -> String {
    let mut out = String::from("data_chematic\n\n");

    let [a, b, c] = structure.lattice().lengths();
    let [alpha, beta, gamma] = structure.lattice().angles_degrees();
    out.push_str(&format!(
        "_cell_length_a   {a:.4}\n\
         _cell_length_b   {b:.4}\n\
         _cell_length_c   {c:.4}\n\
         _cell_angle_alpha  {alpha:.3}\n\
         _cell_angle_beta   {beta:.3}\n\
         _cell_angle_gamma  {gamma:.3}\n\n"
    ));
    match group {
        None => out.push_str("_symmetry_space_group_name_H-M  'P 1'\n\n"),
        Some(group) => {
            out.push_str(&format!(
                "_space_group_IT_number  {}\n\
                 _space_group_name_H-M_alt  '{}'\n\
                 _space_group_name_Hall  '{}'\n\n\
                 loop_\n_space_group_symop_id\n_space_group_symop_operation_xyz\n",
                group.number,
                group.xhm(),
                group.hall
            ));
            for (i, op) in group.operations().iter().enumerate() {
                out.push_str(&format!("{} '{}'\n", i + 1, op.to_xyz()));
            }
            out.push('\n');
        }
    }

    out.push_str(
        "loop_\n\
         _atom_site_label\n\
         _atom_site_type_symbol\n\
         _atom_site_fract_x\n\
         _atom_site_fract_y\n\
         _atom_site_fract_z\n\
         _atom_site_occupancy\n",
    );

    for (site_index, site) in structure.sites().iter().enumerate() {
        let [fx, fy, fz] = site.fractional.0;
        let multi_species = site.species.len() > 1;
        for (species_index, species) in site.species.iter().enumerate() {
            let sym = species.element.symbol();
            let base_label = site
                .label
                .clone()
                .unwrap_or_else(|| format!("{sym}{}", site_index + 1));
            let label = if multi_species {
                // ponytail: A-Z only (26 species at one site is not a
                // realistic disorder case -- occupancies must sum to
                // <=~1.0, so this ceiling is never reached in practice).
                let suffix = (b'A' + (species_index as u8 % 26)) as char;
                format!("{base_label}{suffix}")
            } else {
                base_label
            };
            out.push_str(&format!(
                "{label} {sym}  {fx:.5}  {fy:.5}  {fz:.5}  {:.4}\n",
                species.occupancy.value()
            ));
        }
    }
    out
}
