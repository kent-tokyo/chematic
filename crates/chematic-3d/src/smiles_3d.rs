//! One-call, checked 3D coordinates from a SMILES string.

use chematic_core::{AtomIdx, Coords3D, Molecule, Point3};

use crate::geometry_check::{GeometryCheckConfig, GeometryCheckError, check_geometry};
use crate::rdkit_embed::{RdkitEmbedMmffError, RdkitEmbedOptions, rdkit_embed_multiple_confs_mmff};

/// Settings for [`embed_smiles_checked`].
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct EmbedSmilesOptions {
    /// Conformers to embed; the lowest-energy one that passes is returned.
    pub num_confs: usize,
    /// MMFF94 iteration budget per conformer.
    pub max_iterations: u32,
    /// Embedding seed. The same input and seed give the same result.
    pub random_seed: i32,
}

impl Default for EmbedSmilesOptions {
    fn default() -> Self {
        Self {
            num_confs: 5,
            max_iterations: 2000,
            random_seed: 42,
        }
    }
}

/// A conformer that passed every check of [`embed_smiles_checked`].
#[derive(Clone)]
#[non_exhaustive]
pub struct CheckedConformer {
    /// The parsed molecule with all hydrogens explicit.
    pub molecule: Molecule,
    /// Coordinates in Angstrom, one per atom of `molecule`. The first
    /// `parsed_atom_count` belong to the atoms written in the SMILES, in order.
    pub coords: Coords3D,
    /// Number of atoms before hydrogens were added.
    pub parsed_atom_count: usize,
    /// MMFF94 energy in kcal/mol, as RDKit reports it.
    pub mmff_energy: f64,
}

impl core::fmt::Debug for CheckedConformer {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("CheckedConformer")
            .field("atom_count", &self.molecule.atom_count())
            .field("parsed_atom_count", &self.parsed_atom_count)
            .field("mmff_energy", &self.mmff_energy)
            .finish_non_exhaustive()
    }
}

/// Why [`embed_smiles_checked`] returned no conformer.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum EmbedSmilesError {
    /// The SMILES could not be parsed.
    Parse(chematic_smiles::SmilesError),
    /// The SMILES has more than one fragment (a salt or a mixture). Fragments
    /// have no defined relative position; embed them one at a time.
    Disconnected,
    /// Embedding failed or MMFF94 has no parameters for the molecule.
    Embed(RdkitEmbedMmffError),
    /// The molecule is empty or too large to check.
    Check(GeometryCheckError),
    /// No conformer converged with sound bond lengths, no overlapping atoms
    /// and the declared stereochemistry.
    NoAcceptableConformer {
        /// Number of conformers that were embedded and rejected (0: none
        /// could be embedded).
        rejected: usize,
        /// Of those, how many did not converge.
        not_converged: usize,
        /// Converged ones with a bad bond length or overlapping atoms.
        bad_geometry: usize,
        /// Converged ones that violate declared stereochemistry only.
        stereo_violated: usize,
    },
}

impl core::fmt::Display for EmbedSmilesError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Parse(error) => error.fmt(f),
            Self::Embed(error) => error.fmt(f),
            Self::Disconnected => write!(f, "3D embedding needs a single connected molecule"),
            Self::Check(error) => error.fmt(f),
            Self::NoAcceptableConformer { rejected: 0, .. } => {
                write!(f, "embedding produced no conformer")
            }
            Self::NoAcceptableConformer {
                rejected,
                not_converged,
                bad_geometry,
                stereo_violated,
            } => write!(
                f,
                "none of {rejected} conformers passed the 3D checks \
                 ({not_converged} not converged, {bad_geometry} bad geometry, \
                 {stereo_violated} stereo violated)"
            ),
        }
    }
}

impl std::error::Error for EmbedSmilesError {}

impl EmbedSmilesError {
    /// A short stable name for the failure, used by the Python and WASM
    /// bindings.
    pub fn code(&self) -> &'static str {
        match self {
            Self::Parse(_) => "parse_error",
            Self::Disconnected => "disconnected",
            Self::Embed(RdkitEmbedMmffError::Embed(_)) => "embed_failed",
            Self::Embed(RdkitEmbedMmffError::ForceField(_)) => "mmff_unavailable",
            Self::Check(_) => "invalid_molecule",
            Self::NoAcceptableConformer { .. } => "no_acceptable_conformer",
        }
    }
}

/// Parse `smiles`, add hydrogens, embed with ETKDG, optimize with MMFF94 and
/// return the lowest-energy conformer that passes all checks:
///
/// - the optimization converged,
/// - no bond deviates more than 20% from its reference length,
/// - no unbonded atoms are closer than 1.0 Angstrom,
/// - declared tetrahedral and E/Z stereochemistry is not violated.
///
/// Input with several fragments is an error. Molecules that MMFF94 cannot type (most metal complexes) are an error, not
/// unoptimized coordinates.
///
/// ```
/// use chematic_3d::{EmbedSmilesOptions, embed_smiles_checked};
///
/// let conformer = embed_smiles_checked("C[C@H](O)CC", &EmbedSmilesOptions::default())?;
/// assert_eq!(conformer.parsed_atom_count, 5);
/// assert_eq!(conformer.coords.atom_count(), conformer.molecule.atom_count());
/// # Ok::<(), chematic_3d::EmbedSmilesError>(())
/// ```
pub fn embed_smiles_checked(
    smiles: &str,
    options: &EmbedSmilesOptions,
) -> Result<CheckedConformer, EmbedSmilesError> {
    let parsed = chematic_smiles::parse(smiles).map_err(EmbedSmilesError::Parse)?;
    if parsed.atom_count() == 0 {
        return Err(EmbedSmilesError::Check(GeometryCheckError::EmptyMolecule));
    }
    if is_disconnected(&parsed) {
        return Err(EmbedSmilesError::Disconnected);
    }
    let molecule = chematic_chem::add_hydrogens(&parsed);
    let embed_options = RdkitEmbedOptions {
        random_seed: options.random_seed,
        ..Default::default()
    };
    let mut conformers = rdkit_embed_multiple_confs_mmff(
        &molecule,
        options.num_confs,
        &embed_options,
        options.max_iterations,
    )
    .map_err(EmbedSmilesError::Embed)?;
    conformers.sort_by(|a, b| a.energy.total_cmp(&b.energy));
    let rejected = conformers.len();
    let config = GeometryCheckConfig {
        bond_relative_tolerance: 0.2,
        nonbonded_min_distance: 1.0,
    };
    let (mut not_converged, mut bad_geometry, mut stereo_violated) = (0, 0, 0);
    for conformer in conformers {
        if conformer.status != 0 {
            not_converged += 1;
            continue;
        }
        let mut coords = Coords3D::new_zeroed(molecule.atom_count());
        for (point, &[x, y, z]) in coords.points.iter_mut().zip(&conformer.coords) {
            *point = Point3::new(x, y, z);
        }
        let report =
            check_geometry(&molecule, &coords, &config).map_err(EmbedSmilesError::Check)?;
        if !report.bond_violations.is_empty() || !report.nonbonded_clashes.is_empty() {
            bad_geometry += 1;
        } else if !report.stereo.is_fully_satisfied() {
            stereo_violated += 1;
        } else {
            return Ok(CheckedConformer {
                parsed_atom_count: parsed.atom_count(),
                molecule,
                coords,
                mmff_energy: conformer.energy,
            });
        }
    }
    Err(EmbedSmilesError::NoAcceptableConformer {
        rejected,
        not_converged,
        bad_geometry,
        stereo_violated,
    })
}

fn is_disconnected(mol: &Molecule) -> bool {
    let mut seen = vec![false; mol.atom_count()];
    let mut stack = vec![AtomIdx(0)];
    seen[0] = true;
    while let Some(atom) = stack.pop() {
        for (next, _) in mol.neighbors(atom) {
            if !std::mem::replace(&mut seen[next.0 as usize], true) {
                stack.push(next);
            }
        }
    }
    seen.contains(&false)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(smiles: &str) -> Result<CheckedConformer, EmbedSmilesError> {
        embed_smiles_checked(smiles, &EmbedSmilesOptions::default())
    }

    #[test]
    fn drug_like_molecules_pass() {
        for smiles in [
            "CC(=O)Oc1ccccc1C(=O)O",
            "C[C@@H](C(=O)O)c1ccc(CC(C)C)cc1",
            "C/C=C/C(=O)N[C@@H](C)c1ccncc1",
            "C1CC2CCC1CC2",
        ] {
            let conformer = run(smiles).unwrap_or_else(|e| panic!("{smiles}: {e}"));
            assert_eq!(
                conformer.coords.atom_count(),
                conformer.molecule.atom_count()
            );
            assert!(conformer.parsed_atom_count < conformer.molecule.atom_count());
        }
    }

    #[test]
    fn same_seed_gives_the_same_coordinates() {
        let [a, b] = [run("CCCCO").unwrap(), run("CCCCO").unwrap()];
        assert_eq!(a.coords.points, b.coords.points);
    }

    #[test]
    fn failures_have_stable_codes() {
        for (smiles, code) in [
            ("C1CC", "parse_error"),
            ("", "parse_error"),
            ("CC.O", "disconnected"),
            ("C[Zn]C", "mmff_unavailable"),
        ] {
            assert_eq!(run(smiles).unwrap_err().code(), code, "{smiles}");
        }
        let short = EmbedSmilesOptions {
            max_iterations: 1,
            ..Default::default()
        };
        let error = embed_smiles_checked("CCCCCCO", &short).unwrap_err();
        assert_eq!(error.code(), "no_acceptable_conformer");
        assert!(error.to_string().contains("5 not converged"), "{error}");
    }

    #[test]
    fn failures_are_reported() {
        assert!(matches!(run("C1CC"), Err(EmbedSmilesError::Parse(_))));
        assert!(run("").is_err());
        assert!(matches!(run("CC.O"), Err(EmbedSmilesError::Disconnected)));
        let metal = run("C[Zn]C");
        assert!(
            matches!(metal, Err(EmbedSmilesError::Embed(_))),
            "{metal:?}"
        );
        let none = EmbedSmilesOptions {
            num_confs: 0,
            ..Default::default()
        };
        assert!(matches!(
            embed_smiles_checked("CC", &none),
            Err(EmbedSmilesError::NoAcceptableConformer { rejected: 0, .. })
        ));
    }

    #[test]
    fn errors_and_conformers_are_readable() {
        let single = EmbedSmilesError::Disconnected.to_string();
        assert!(single.contains("single connected molecule"), "{single}");
        let none = EmbedSmilesError::NoAcceptableConformer {
            rejected: 0,
            not_converged: 0,
            bad_geometry: 0,
            stereo_violated: 0,
        }
        .to_string();
        assert!(none.contains("produced no conformer"), "{none}");
        let some = EmbedSmilesError::NoAcceptableConformer {
            rejected: 3,
            not_converged: 0,
            bad_geometry: 0,
            stereo_violated: 0,
        }
        .to_string();
        assert!(some.contains("none of 3 conformers"), "{some}");
        // Wrapped errors keep the message of the step that failed.
        assert_eq!(
            run("C1CC").unwrap_err().to_string(),
            chematic_smiles::parse("C1CC").err().unwrap().to_string()
        );
        assert_eq!(
            EmbedSmilesError::Check(GeometryCheckError::EmptyMolecule).to_string(),
            GeometryCheckError::EmptyMolecule.to_string()
        );
        let Err(EmbedSmilesError::Embed(inner)) = run("C[Zn]C") else {
            panic!("zinc has no MMFF94 parameters");
        };
        assert_eq!(
            EmbedSmilesError::Embed(inner.clone()).to_string(),
            inner.to_string()
        );

        // Debug prints a summary, not the molecule and every coordinate.
        let debug = format!("{:?}", run("CCO").unwrap());
        assert!(debug.contains("atom_count: 9"), "{debug}");
        assert!(debug.contains("parsed_atom_count: 3"), "{debug}");
        assert!(!debug.contains("coords"), "{debug}");
    }
}
