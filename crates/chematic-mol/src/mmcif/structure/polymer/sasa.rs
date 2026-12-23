//! Solvent-accessible surface area of a selection of one macromolecular
//! structure (Shrake-Rupley).
//!
//! Each selected atom is a sphere of its van der Waals radius plus the probe
//! radius. `sphere_points` test points are placed on that sphere with the
//! golden-section spiral FreeSASA uses; a point is accessible when it lies
//! outside every other inflated sphere of the selection. The atom's area is
//! the accessible fraction of its sphere's area. Atoms outside the selection
//! are absent, so a selected chain is measured as if it were alone.

mod protor;

use std::collections::HashMap;

use chematic_core::Element;

use super::selection::grid::Grid;
use super::selection::xyz;
use super::{MmcifMacromolecule, MmcifSelection, MmcifStructureError};

/// Settings for [`MmcifMacromolecule::sasa`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct MmcifSasaOptions {
    /// Probe (solvent) radius in Å; 1.4 Å is water.
    pub probe_radius: f64,
    /// Test points per atom sphere, 1 to 100,000. More points: smaller
    /// sampling error, proportionally more work.
    pub sphere_points: usize,
    /// Whether selected hydrogen atoms take part. ProtOr radii are united-atom
    /// radii that already include hydrogens, so the default leaves them out
    /// (they are listed in [`MmcifSasa::skipped_hydrogens`]), as FreeSASA does.
    pub include_hydrogens: bool,
}

impl Default for MmcifSasaOptions {
    fn default() -> Self {
        Self {
            probe_radius: 1.4,
            sphere_points: 100,
            include_hydrogens: false,
        }
    }
}

impl MmcifSasaOptions {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn probe_radius(mut self, radius: f64) -> Self {
        self.probe_radius = radius;
        self
    }

    pub fn sphere_points(mut self, points: usize) -> Self {
        self.sphere_points = points;
        self
    }

    pub fn include_hydrogens(mut self, include: bool) -> Self {
        self.include_hydrogens = include;
        self
    }
}

/// Where an atom's radius came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MmcifSasaRadiusSource {
    /// ProtOr radius for this residue and atom name (FreeSASA's default
    /// classifier), with its polar/apolar class.
    ProtOr,
    /// Element radius; the atom is neither polar nor apolar.
    Element,
}

/// Accessible area of one selected atom.
#[derive(Debug, Clone, PartialEq)]
pub struct MmcifAtomSasa {
    /// Zero-based source `_atom_site` row.
    pub atom_index: usize,
    /// Van der Waals radius used, in Å (without the probe).
    pub radius: f64,
    pub radius_source: MmcifSasaRadiusSource,
    /// `Some(true)` polar, `Some(false)` apolar, `None` unclassified
    /// (element radius).
    pub polar: Option<bool>,
    /// Accessible area in Å².
    pub area: f64,
}

/// Accessible area of one residue's selected atoms, in Å².
#[derive(Debug, Clone, PartialEq)]
pub struct MmcifResidueSasa {
    pub residue_index: usize,
    pub total: f64,
    pub polar: f64,
    pub apolar: f64,
    /// Area of atoms with an element radius (neither polar nor apolar).
    pub unclassified: f64,
}

/// Solvent-accessible surface area of a selection, in Å².
#[derive(Debug, Clone, PartialEq)]
pub struct MmcifSasa {
    pub total: f64,
    pub polar: f64,
    pub apolar: f64,
    pub unclassified: f64,
    /// One entry per atom that took part, in source order.
    pub atoms: Vec<MmcifAtomSasa>,
    /// One entry per residue with at least one atom that took part.
    pub residues: Vec<MmcifResidueSasa>,
    /// Selected hydrogen rows left out (`include_hydrogens == false`).
    pub skipped_hydrogens: Vec<usize>,
}

const MAX_SPHERE_POINTS: usize = 100_000;

impl MmcifMacromolecule {
    /// Shrake-Rupley solvent-accessible surface area of `selection`.
    ///
    /// The selection must lie in one model and hold at most one alternate
    /// location per residue (select with `MmcifAltLocFilter::First` or
    /// `Only`). Radii are ProtOr radii for standard amino-acid and
    /// nucleotide atoms and water, and element radii otherwise; an element
    /// without a radius is refused with [`MmcifStructureError::SasaRadius`].
    pub fn sasa(
        &self,
        selection: &MmcifSelection,
        options: &MmcifSasaOptions,
    ) -> Result<MmcifSasa, MmcifStructureError> {
        validate_options(options)?;
        if selection.is_empty() {
            return Err(MmcifStructureError::EmptySelection);
        }
        let document = self.structure().document();
        let records = &document.parsed.atoms;
        if let Some(&bad) = selection
            .atom_indices()
            .iter()
            .find(|&&i| i >= records.len())
        {
            return Err(MmcifStructureError::AtomIndex(bad));
        }
        self.check_one_model_one_alt(selection)?;
        let mut atoms = Vec::new();
        let mut skipped_hydrogens = Vec::new();
        for &row in selection.atom_indices() {
            let record = &records[row];
            if !options.include_hydrogens && record.element == Element::H {
                skipped_hydrogens.push(row);
                continue;
            }
            let residue = &document.residues[document.atom_to_residue[row]].identity;
            let comp = residue
                .label_comp_id
                .as_deref()
                .or(residue.auth_comp_id.as_deref())
                .unwrap_or(&record.res_name);
            let ids = &document.atom_ids[row];
            let name = ids
                .label_atom_id
                .as_deref()
                .or(ids.auth_atom_id.as_deref())
                .unwrap_or(&record.atom_name);
            let (radius, radius_source, polar) = radius_for(comp, name, record.element)
                .ok_or(MmcifStructureError::SasaRadius(row))?;
            atoms.push(MmcifAtomSasa {
                atom_index: row,
                radius,
                radius_source,
                polar,
                area: 0.0,
            });
        }
        let centres: Vec<[f64; 3]> = atoms.iter().map(|a| xyz(&records[a.atom_index])).collect();
        let radii: Vec<f64> = atoms.iter().map(|a| a.radius).collect();
        let areas = shrake_rupley(
            &centres,
            &radii,
            options.probe_radius,
            options.sphere_points,
        );
        for (atom, area) in atoms.iter_mut().zip(areas) {
            atom.area = area;
        }
        Ok(summarise(
            atoms,
            &document.atom_to_residue,
            skipped_hydrogens,
        ))
    }

    fn check_one_model_one_alt(
        &self,
        selection: &MmcifSelection,
    ) -> Result<(), MmcifStructureError> {
        let document = self.structure().document();
        let mut models: Vec<i32> = selection
            .atom_indices()
            .iter()
            .map(|&row| document.parsed.atoms[row].model_num)
            .collect();
        models.sort_unstable();
        models.dedup();
        if models.len() > 1 {
            return Err(MmcifStructureError::MultipleModels(models));
        }
        let mut alts: HashMap<usize, Vec<String>> = HashMap::new();
        for &row in selection.atom_indices() {
            if let Some(alt) = &document.atom_ids[row].alt_id {
                let seen = alts.entry(document.atom_to_residue[row]).or_default();
                if !seen.contains(alt) {
                    seen.push(alt.clone());
                }
            }
        }
        let mut residues: Vec<_> = alts.into_iter().filter(|(_, ids)| ids.len() > 1).collect();
        residues.sort_by_key(|(residue, _)| *residue);
        match residues.into_iter().next() {
            Some((_, ids)) => Err(MmcifStructureError::AlternateLocationRequired(ids)),
            None => Ok(()),
        }
    }
}

fn validate_options(options: &MmcifSasaOptions) -> Result<(), MmcifStructureError> {
    if !options.probe_radius.is_finite() || options.probe_radius < 0.0 {
        return Err(MmcifStructureError::InvalidSasaOptions(
            "probe_radius must be finite and nonnegative",
        ));
    }
    if options.sphere_points == 0 || options.sphere_points > MAX_SPHERE_POINTS {
        return Err(MmcifStructureError::InvalidSasaOptions(
            "sphere_points must be in 1..=100000",
        ));
    }
    Ok(())
}

/// ProtOr radius and class, or an element radius.
fn radius_for(
    comp: &str,
    atom: &str,
    element: Element,
) -> Option<(f64, MmcifSasaRadiusSource, Option<bool>)> {
    let comp = comp.to_ascii_uppercase();
    let atom = atom.to_ascii_uppercase();
    if let Some(&(_, _, radius, polar)) = protor::PROTOR
        .iter()
        .find(|(c, a, _, _)| *c == comp && *a == atom)
    {
        return Some((radius, MmcifSasaRadiusSource::ProtOr, Some(polar)));
    }
    element_radius(element).map(|r| (r, MmcifSasaRadiusSource::Element, None))
}

/// Element radii in Å for atoms without a ProtOr type (Bondi 1964; H and Se
/// as FreeSASA's ProtOr set). Other elements, metals included, have no
/// default and are refused rather than guessed.
fn element_radius(element: Element) -> Option<f64> {
    Some(match element.atomic_number() {
        1 => 1.10,
        6 => 1.70,
        7 => 1.55,
        8 => 1.52,
        9 => 1.47,
        15 => 1.80,
        16 => 1.80,
        17 => 1.75,
        34 => 1.90,
        35 => 1.85,
        53 => 1.98,
        _ => return None,
    })
}

/// FreeSASA's golden-section spiral of `n` unit vectors.
fn sphere_points(n: usize) -> Vec<[f64; 3]> {
    let dlong = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
    let dz = 2.0 / n as f64;
    let (mut longitude, mut z) = (0.0_f64, 1.0 - dz / 2.0);
    let mut points = Vec::with_capacity(n);
    for _ in 0..n {
        let r = (1.0 - z * z).max(0.0).sqrt();
        points.push([longitude.cos() * r, longitude.sin() * r, z]);
        z -= dz;
        longitude += dlong;
    }
    points
}

/// Accessible area of each sphere.
fn shrake_rupley(centres: &[[f64; 3]], radii: &[f64], probe: f64, n: usize) -> Vec<f64> {
    let inflated: Vec<f64> = radii.iter().map(|r| r + probe).collect();
    let largest = inflated.iter().copied().fold(0.0, f64::max);
    let grid = Grid::new(centres.to_vec(), (2.0 * largest).max(1e-6));
    let points = sphere_points(n);
    let mut areas = Vec::with_capacity(centres.len());
    let mut neighbours: Vec<usize> = Vec::new();
    for (i, (&c, &ri)) in centres.iter().zip(&inflated).enumerate() {
        neighbours.clear();
        grid.for_each_within(c, |j, d| {
            if j != i && d < ri + inflated[j] {
                neighbours.push(j);
            }
        });
        // Fixed neighbour order keeps the result independent of the grid.
        neighbours.sort_unstable();
        let mut exposed = 0usize;
        let mut last = 0usize;
        for p in &points {
            let q = [c[0] + ri * p[0], c[1] + ri * p[1], c[2] + ri * p[2]];
            let buried = |j: usize| {
                let (dx, dy, dz) = (
                    q[0] - centres[j][0],
                    q[1] - centres[j][1],
                    q[2] - centres[j][2],
                );
                dx * dx + dy * dy + dz * dz < inflated[j] * inflated[j]
            };
            // The neighbour that buried the previous point usually buries
            // this one too.
            if !neighbours.is_empty() && buried(neighbours[last]) {
                continue;
            }
            match neighbours.iter().position(|&j| buried(j)) {
                Some(k) => last = k,
                None => exposed += 1,
            }
        }
        let sphere = 4.0 * std::f64::consts::PI * ri * ri;
        areas.push(sphere * exposed as f64 / n as f64);
    }
    areas
}

fn summarise(
    atoms: Vec<MmcifAtomSasa>,
    atom_to_residue: &[usize],
    skipped_hydrogens: Vec<usize>,
) -> MmcifSasa {
    let mut residues: Vec<MmcifResidueSasa> = Vec::new();
    let mut index: HashMap<usize, usize> = HashMap::new();
    let mut total = MmcifResidueSasa {
        residue_index: 0,
        total: 0.0,
        polar: 0.0,
        apolar: 0.0,
        unclassified: 0.0,
    };
    for atom in &atoms {
        let residue_index = atom_to_residue[atom.atom_index];
        let slot = *index.entry(residue_index).or_insert_with(|| {
            residues.push(MmcifResidueSasa {
                residue_index,
                total: 0.0,
                polar: 0.0,
                apolar: 0.0,
                unclassified: 0.0,
            });
            residues.len() - 1
        });
        for sums in [&mut residues[slot], &mut total] {
            sums.total += atom.area;
            match atom.polar {
                Some(true) => sums.polar += atom.area,
                Some(false) => sums.apolar += atom.area,
                None => sums.unclassified += atom.area,
            }
        }
    }
    residues.sort_by_key(|r| r.residue_index);
    MmcifSasa {
        total: total.total,
        polar: total.polar,
        apolar: total.apolar,
        unclassified: total.unclassified,
        atoms,
        residues,
        skipped_hydrogens,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spiral_points_are_unit_vectors_and_cover_both_poles() {
        let points = sphere_points(100);
        assert_eq!(points.len(), 100);
        for p in &points {
            assert!((p[0] * p[0] + p[1] * p[1] + p[2] * p[2] - 1.0).abs() < 1e-12);
        }
        assert!(points[0][2] > 0.98 && points[99][2] < -0.98);
    }

    #[test]
    fn isolated_and_touching_spheres() {
        let r = 1.0;
        let probe = 1.4;
        let full = 4.0 * std::f64::consts::PI * (r + probe) * (r + probe);
        let lone = shrake_rupley(&[[0.0; 3]], &[r], probe, 100);
        assert!((lone[0] - full).abs() < 1e-9);
        // Far apart: no overlap.
        let apart = shrake_rupley(&[[0.0; 3], [10.0, 0.0, 0.0]], &[r, r], probe, 100);
        assert!((apart[0] - full).abs() < 1e-9 && (apart[1] - full).abs() < 1e-9);
        // Two equal spheres one inflated radius apart: each loses a cap of
        // height R/2, a quarter of its area (exact), sampled within 3 %.
        let close = shrake_rupley(&[[0.0; 3], [r + probe, 0.0, 0.0]], &[r, r], probe, 2000);
        for area in close {
            assert!((area / full - 0.75).abs() < 0.03, "{area}");
        }
        // A sphere inside a larger one is buried.
        let nested = shrake_rupley(&[[0.0; 3], [0.1, 0.0, 0.0]], &[0.5, 3.0], probe, 100);
        assert_eq!(nested[0], 0.0);
    }

    #[test]
    fn radii_come_from_protor_then_element() {
        assert_eq!(
            radius_for("ALA", "CB", Element::C),
            Some((1.88, MmcifSasaRadiusSource::ProtOr, Some(false)))
        );
        assert_eq!(
            radius_for("asp", "od2", Element::O),
            Some((1.46, MmcifSasaRadiusSource::ProtOr, Some(true)))
        );
        assert_eq!(
            radius_for("HEM", "FE", Element::FE),
            None,
            "unlisted element is refused"
        );
        assert_eq!(
            radius_for("LIG", "C1", Element::C),
            Some((1.70, MmcifSasaRadiusSource::Element, None))
        );
    }

    #[test]
    fn invalid_options_are_refused() {
        for options in [
            MmcifSasaOptions::new().probe_radius(-1.0),
            MmcifSasaOptions::new().probe_radius(f64::NAN),
            MmcifSasaOptions::new().sphere_points(0),
            MmcifSasaOptions::new().sphere_points(MAX_SPHERE_POINTS + 1),
        ] {
            assert!(matches!(
                validate_options(&options),
                Err(MmcifStructureError::InvalidSasaOptions(_))
            ));
        }
        assert!(validate_options(&MmcifSasaOptions::new().include_hydrogens(true)).is_ok());
    }

    #[test]
    fn ligand_atoms_use_element_radii_and_metals_are_refused() {
        for (symbol, radius) in [
            ("H", 1.10),
            ("F", 1.47),
            ("P", 1.80),
            ("S", 1.80),
            ("Cl", 1.75),
            ("Se", 1.90),
            ("Br", 1.85),
            ("I", 1.98),
        ] {
            let element = Element::from_symbol(symbol).unwrap();
            assert_eq!(
                radius_for("LIG", "X1", element),
                Some((radius, MmcifSasaRadiusSource::Element, None)),
                "{symbol}"
            );
        }
        let zinc = Element::from_symbol("Zn").unwrap();
        assert_eq!(radius_for("ZN", "ZN", zinc), None);
    }
}
