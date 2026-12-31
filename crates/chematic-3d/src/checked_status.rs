//! 3D helpers that say what happened instead of returning coordinates that
//! look optimized or embedded when they are not.

use chematic_core::{Coords3D, Molecule, Point3};

use crate::rdkit_embed::{
    RdkitEmbedError, RdkitEmbedExtraOptions, RdkitEmbedOptions, rdkit_embed_molecule,
    rdkit_embed_molecule_ext,
};

/// Coordinates in `mol`'s atom order and how they were obtained.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct EmbeddedCoords {
    pub coords: Coords3D,
    /// `None` for ETKDG coordinates. Otherwise why ETKDG failed; `coords`
    /// are then DREIDING-minimized ones.
    pub etkdg_error: Option<String>,
}

/// RDKit-compatible ETKDG (seed 42) with hydrogens added for the embedding,
/// falling back to DREIDING minimization when embedding fails.
pub fn embed_or_dreiding(mol: &Molecule) -> EmbeddedCoords {
    let explicit = chematic_chem::add_hydrogens(mol);
    match embed_etkdg(&explicit) {
        // `add_hydrogens` appends the new hydrogens after `mol`'s atoms.
        Ok(points) => {
            let mut coords = Coords3D::new_zeroed(mol.atom_count());
            for (point, &[x, y, z]) in coords.points.iter_mut().zip(&points) {
                *point = Point3::new(x, y, z);
            }
            EmbeddedCoords {
                coords,
                etkdg_error: None,
            }
        }
        Err(error) => EmbeddedCoords {
            coords: crate::generate_and_minimize_dreiding(mol),
            etkdg_error: Some(error.to_string()),
        },
    }
}

/// ETKDG, then once more from random coordinates (RDKit's `useRandomCoords`,
/// its advice for large or constrained molecules) if no conformer came out.
/// The DREIDING fallback after these does not keep stereochemistry.
fn embed_etkdg(explicit: &Molecule) -> Result<Vec<[f64; 3]>, RdkitEmbedError> {
    let options = RdkitEmbedOptions::default();
    match rdkit_embed_molecule(explicit, &options) {
        Err(RdkitEmbedError::Failed) => rdkit_embed_molecule_ext(
            explicit,
            &RdkitEmbedOptions {
                // Bounds the time spent on molecules that cannot be embedded.
                max_iterations: 3,
                ..options
            },
            &RdkitEmbedExtraOptions {
                use_random_coords: true,
                ..Default::default()
            },
        ),
        result => result,
    }
}

/// Outcome of [`minimize_mmff94_report`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Mmff94Status {
    Converged,
    /// The iteration limit was reached first.
    NotConverged,
    /// The line search failed; the coordinates are those reached so far.
    LineSearchFailed,
    /// MMFF94 has no parameters for this molecule; nothing was optimized.
    MmffUnavailable,
    /// The wrong number of points, or a component that is not finite or lies
    /// beyond 1,000,000 Angstrom; nothing was optimized.
    InvalidCoordinates,
}

impl Mmff94Status {
    /// The name used by the Python and WASM bindings.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Converged => "converged",
            Self::NotConverged => "not_converged",
            Self::LineSearchFailed => "line_search_failed",
            Self::MmffUnavailable => "mmff_unavailable",
            Self::InvalidCoordinates => "invalid_coordinates",
        }
    }
}

/// Result of [`minimize_mmff94_report`].
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct Mmff94Report {
    /// Optimized coordinates, or the input ones when nothing was optimized.
    pub coords: Coords3D,
    pub status: Mmff94Status,
    /// MMFF94 energy in kcal/mol; `None` when nothing was optimized.
    pub energy: Option<f64>,
    /// Why MMFF94 could not be set up.
    pub detail: Option<String>,
    /// Some atom of the molecule carries hydrogens that are not atoms, so they
    /// took no part in the optimization. Add them first for real geometries.
    pub implicit_hydrogens: bool,
}

/// RDKit-compatible MMFF94 optimization (BFGS, interactions between fragments
/// ignored) that reports whether it worked.
pub fn minimize_mmff94_report(
    mol: &Molecule,
    coords: &Coords3D,
    max_iterations: u32,
) -> Mmff94Report {
    let implicit_hydrogens = mol
        .atoms()
        .any(|(idx, _)| chematic_core::implicit_hcount(mol, idx) > 0);
    let unchanged = |status, detail| Mmff94Report {
        coords: coords.clone(),
        status,
        energy: None,
        detail,
        implicit_hydrogens,
    };
    let usable = |v: f64| v.is_finite() && v.abs() <= 1.0e6;
    if mol.atom_count() == 0
        || coords.points.len() != mol.atom_count()
        || !coords
            .points
            .iter()
            .all(|p| usable(p.x) && usable(p.y) && usable(p.z))
    {
        return unchanged(Mmff94Status::InvalidCoordinates, None);
    }
    let start: Vec<[f64; 3]> = coords.points.iter().map(|p| [p.x, p.y, p.z]).collect();
    let field = match chematic_ff::rdkit_mmff::RdkitMmffField::new(mol, &start, 100.0, true) {
        Ok(field) => field,
        Err(error) => return unchanged(Mmff94Status::MmffUnavailable, Some(error.to_string())),
    };
    let mut positions = start.as_flattened().to_vec();
    let (status, energy) = field.optimize(&mut positions, max_iterations);
    if !energy.is_finite() || !positions.iter().all(|&v| usable(v)) {
        return unchanged(Mmff94Status::InvalidCoordinates, None);
    }
    let mut optimized = Coords3D::new_zeroed(mol.atom_count());
    for (point, p) in optimized
        .points
        .iter_mut()
        .zip(positions.as_chunks::<3>().0)
    {
        *point = Point3::new(p[0], p[1], p[2]);
    }
    Mmff94Report {
        coords: optimized,
        status: match status {
            0 => Mmff94Status::Converged,
            1 => Mmff94Status::NotConverged,
            _ => Mmff94Status::LineSearchFailed,
        },
        energy: Some(energy),
        detail: None,
        implicit_hydrogens,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn explicit(smiles: &str) -> (Molecule, Coords3D) {
        let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
        let coords = crate::generate_coords(&mol);
        (mol, coords)
    }

    #[test]
    fn minimization_names_every_outcome() {
        let (mol, coords) = explicit("CCO");
        let done = minimize_mmff94_report(&mol, &coords, 2000);
        assert_eq!(done.status, Mmff94Status::Converged);
        assert!(done.energy.is_some() && !done.implicit_hydrogens);
        let short = minimize_mmff94_report(&mol, &coords, 1);
        assert_eq!(short.status, Mmff94Status::NotConverged);

        // A metal complex MMFF94 cannot type keeps its input coordinates.
        let (metal, start) = explicit("Cl[Pt](Cl)(N)N");
        let untyped = minimize_mmff94_report(&metal, &start, 200);
        assert_eq!(untyped.status, Mmff94Status::MmffUnavailable);
        assert!(untyped.energy.is_none() && untyped.detail.is_some());
        assert_eq!(untyped.coords.points[0].x, start.points[0].x);

        let short_input = Coords3D::new_zeroed(mol.atom_count() - 1);
        let invalid = minimize_mmff94_report(&mol, &short_input, 200);
        assert_eq!(invalid.status, Mmff94Status::InvalidCoordinates);
        let implicit = chematic_smiles::parse("CCO").unwrap();
        let heavy = crate::generate_coords(&implicit);
        assert!(minimize_mmff94_report(&implicit, &heavy, 10).implicit_hydrogens);
        assert_eq!(
            [
                Mmff94Status::Converged,
                Mmff94Status::NotConverged,
                Mmff94Status::LineSearchFailed,
                Mmff94Status::MmffUnavailable,
                Mmff94Status::InvalidCoordinates,
            ]
            .map(Mmff94Status::as_str),
            [
                "converged",
                "not_converged",
                "line_search_failed",
                "mmff_unavailable",
                "invalid_coordinates"
            ]
        );
    }

    #[test]
    fn embedding_names_its_source() {
        let mol = chematic_smiles::parse("CCO").unwrap();
        let embedded = embed_or_dreiding(&mol);
        assert!(embedded.etkdg_error.is_none());
        assert_eq!(embedded.coords.atom_count(), 3);
    }
}
