//! Explicit corrected-gradient retry with bounded, conservative geometry checks.
use super::{PreparedCorrectedEmbedding, RdkitEmbedError, RdkitEmbedOptions, conformer_seed};
use crate::geometry_check::{GeometryCheckConfig, MAX_GEOMETRY_CHECK_ATOMS, check_geometry};
use chematic_core::{AtomIdx, BondOrder, Chirality, Coords3D, Molecule, Point3};

/// Outcome and rejection counts for checked corrected-gradient embedding.
#[derive(Clone, Debug, PartialEq)]
pub struct CheckedCorrectedEmbedding {
    /// A conformer in input atom order, or `None` if the budget was exhausted.
    pub coordinates: Option<Vec<[f64; 3]>>,
    /// Seed producing the accepted conformer, or `None` on exhaustion.
    pub seed: Option<i32>,
    /// Number of seed attempts, including the accepted attempt if present.
    pub attempts: usize,
    /// Attempts that failed to generate coordinates.
    pub embedding_failures: usize,
    /// Generated conformers rejected by the bond, finite-coordinate or close-contact screen.
    pub geometry_rejections: usize,
    /// Generated conformers with a violated declared stereo element.
    pub stereo_rejections: usize,
    /// Generated conformers with declared stereo that could not be evaluated.
    pub unevaluable_stereo: usize,
}

// A deliberately limited set of RDKit 2026.09.3 periodic-table radii (Å).
// Missing elements and pseudoatoms are rejected, not assigned a fallback.
fn radius(z: u8) -> Option<f64> {
    match z {
        1 => Some(1.20),
        5 => Some(1.80),
        6 => Some(1.70),
        7 => Some(1.60),
        8 => Some(1.55),
        9 => Some(1.50),
        14 => Some(2.10),
        15 => Some(1.95),
        16 => Some(1.80),
        17 => Some(1.80),
        34 => Some(1.90),
        35 => Some(1.90),
        53 => Some(2.10),
        _ => None,
    }
}

pub(super) fn validate_supported(mol: &Molecule) -> Result<(), RdkitEmbedError> {
    let n = mol.atom_count();
    if n == 0 || n > MAX_GEOMETRY_CHECK_ATOMS {
        return Err(RdkitEmbedError::Unsupported(
            "checked embedding requires 1–2048 atoms".into(),
        ));
    }
    if !mol.stereo_groups().is_empty() {
        return Err(RdkitEmbedError::Unsupported(
            "checked embedding does not verify enhanced stereo groups".into(),
        ));
    }
    for (index, atom) in mol.atoms() {
        if atom.wildcard || radius(atom.element.atomic_number()).is_none() {
            return Err(RdkitEmbedError::Unsupported(format!(
                "checked embedding has no contact radius for atom {}",
                index.0
            )));
        }
        if mol.is_allene_stereo(index)
            || !matches!(
                atom.chirality,
                Chirality::None | Chirality::Clockwise | Chirality::CounterClockwise
            )
        {
            return Err(RdkitEmbedError::Unsupported(format!(
                "checked embedding cannot verify atom stereo at {}",
                index.0
            )));
        }
    }
    for (index, bond) in mol.bonds() {
        if !matches!(
            bond.order,
            BondOrder::Single
                | BondOrder::Up
                | BondOrder::Down
                | BondOrder::Double
                | BondOrder::Triple
                | BondOrder::Aromatic
        ) {
            return Err(RdkitEmbedError::Unsupported(format!(
                "checked embedding has no bond-length reference for bond {}",
                index.0
            )));
        }
    }
    let mut seen = vec![false; n];
    let mut stack = vec![AtomIdx(0)];
    seen[0] = true;
    while let Some(atom) = stack.pop() {
        for (neighbor, _) in mol.neighbors(atom) {
            if !seen[neighbor.0 as usize] {
                seen[neighbor.0 as usize] = true;
                stack.push(neighbor);
            }
        }
    }
    if seen.iter().any(|v| !v) {
        return Err(RdkitEmbedError::Unsupported(
            "checked embedding requires one connected component".into(),
        ));
    }
    Ok(())
}

/// The fixed screen rejects supported bond-length deviations over 50%, heavy
/// atom contacts below 0.65 times the summed reference radii for pairs more
/// than two bonds apart, and declared stereo that is violated or unevaluable.
/// It does not check bond angles, energies or experimental conformer quality.
/// Unsupported elements, bonds, enhanced stereo and non-tetrahedral atom
/// stereo fail explicitly. This is a heuristic screen, not chemical proof.
/// Each seed can consume a full embedding budget; at most 16 are allowed.
pub fn etkdg_embed_corrected_checked(
    molecule: &Molecule,
    options: &RdkitEmbedOptions,
    max_seeds: usize,
) -> Result<CheckedCorrectedEmbedding, RdkitEmbedError> {
    if !(1..=16).contains(&max_seeds) || options.random_seed < 0 {
        return Err(RdkitEmbedError::Unsupported(
            "checked embedding requires 1–16 seeds and a nonnegative seed".into(),
        ));
    }
    conformer_seed(options.random_seed, max_seeds - 1)?;
    validate_supported(molecule)?;
    let prepared = PreparedCorrectedEmbedding::new(molecule, options)?;
    let mut out = CheckedCorrectedEmbedding {
        coordinates: None,
        seed: None,
        attempts: 0,
        embedding_failures: 0,
        geometry_rejections: 0,
        stereo_rejections: 0,
        unevaluable_stereo: 0,
    };
    for index in 0..max_seeds {
        let seed = conformer_seed(options.random_seed, index)?;
        out.attempts += 1;
        let Some(coordinates) = prepared.embed(seed)? else {
            out.embedding_failures += 1;
            continue;
        };
        let points = Coords3D {
            points: coordinates
                .iter()
                .map(|&[x, y, z]| Point3::new(x, y, z))
                .collect(),
        };
        let Ok(report) = check_geometry(molecule, &points, &GeometryCheckConfig::default()) else {
            out.geometry_rejections += 1;
            continue;
        };
        if !report.skipped_bonds.is_empty() {
            return Err(RdkitEmbedError::Unsupported(
                "checked embedding has unsupported bond lengths".into(),
            ));
        }
        if report.stereo.n_violations() != 0 {
            out.stereo_rejections += 1;
            continue;
        }
        if report.stereo.n_unevaluable() != 0 {
            out.unevaluable_stereo += 1;
            continue;
        }
        if !report.bond_violations.is_empty() || has_heavy_clash(molecule, &points) {
            out.geometry_rejections += 1;
            continue;
        }
        out.coordinates = Some(coordinates);
        out.seed = Some(seed);
        break;
    }
    Ok(out)
}

pub(super) fn has_heavy_clash(mol: &Molecule, points: &Coords3D) -> bool {
    for i in 0..mol.atom_count() {
        let a = AtomIdx(i as u32);
        let za = mol.atom(a).element.atomic_number();
        if za == 1 {
            continue;
        }
        let mut within_two = vec![false; mol.atom_count()];
        within_two[i] = true;
        for (neighbor, _) in mol.neighbors(a) {
            within_two[neighbor.0 as usize] = true;
            for (next, _) in mol.neighbors(neighbor) {
                within_two[next.0 as usize] = true;
            }
        }
        for (j, is_near) in within_two.iter().enumerate().skip(i + 1) {
            if *is_near {
                continue;
            }
            let b = AtomIdx(j as u32);
            let zb = mol.atom(b).element.atomic_number();
            if zb == 1 {
                continue;
            }
            let p = points.get(a);
            let q = points.get(b);
            let distance = libm::hypot(libm::hypot(p.x - q.x, p.y - q.y), p.z - q.z);
            if distance < 0.65 * (radius(za).expect("validated") + radius(zb).expect("validated")) {
                return true;
            }
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn retries_flagged_nonbonded_contact_without_switching_gradients() {
        // A seed whose first conformer has a flagged contact; arm64 rounds
        // multiply-adds as RDKit's macOS wheel does, so the case differs.
        let (smiles, seed, recovered_seed) = if chematic_ff::rdkit_fp::RDKIT_FMA {
            (
                "CCCNC(=O)N[C@@H](CCSC)C(=O)N[C@@H](CC(C)C)C(=O)N[C@@H](Cc1ccccc1)C(=O)O",
                8,
                16,
            )
        } else {
            (
                "COc1ccc([C@@H]2[C@@H](C(=O)O)[C@H](c3ccc4c(c3)OCO4)CN2C(=O)N2CCOCC2)cc1",
                6,
                12,
            )
        };
        let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
        let opts = RdkitEmbedOptions {
            random_seed: seed,
            et_version: 4,
            ..Default::default()
        };
        let first = etkdg_embed_corrected_checked(&mol, &opts, 1).unwrap();
        assert!(first.coordinates.is_none());
        assert_eq!((first.attempts, first.geometry_rejections), (1, 1));
        let recovered = etkdg_embed_corrected_checked(&mol, &opts, 2).unwrap();
        assert_eq!(
            (
                recovered.seed,
                recovered.attempts,
                recovered.geometry_rejections
            ),
            (Some(recovered_seed), 2, 1)
        );
        assert_eq!(
            recovered.coordinates,
            PreparedCorrectedEmbedding::new(&mol, &opts)
                .unwrap()
                .embed(recovered_seed)
                .unwrap()
        );
    }

    #[test]
    fn unsupported_inputs_fail_closed() {
        for smiles in ["[Na+]", "C.C", "*C"] {
            let mol = chematic_smiles::parse(smiles).unwrap();
            assert!(matches!(
                etkdg_embed_corrected_checked(&mol, &RdkitEmbedOptions::default(), 2),
                Err(RdkitEmbedError::Unsupported(_))
            ));
        }
    }

    #[test]
    fn invalid_budgets_and_unsupported_structures_fail_closed() {
        let ethanol = chematic_smiles::parse("CCO").unwrap();
        for (seed, max_seeds) in [(0, 0), (0, 17), (-1, 1)] {
            let opts = RdkitEmbedOptions {
                random_seed: seed,
                ..Default::default()
            };
            assert!(matches!(
                etkdg_embed_corrected_checked(&ethanol, &opts, max_seeds),
                Err(RdkitEmbedError::Unsupported(_))
            ));
        }
        let molecules = vec![
            chematic_core::MoleculeBuilder::new().build(),
            chematic_smiles::parse_cxsmiles("C[C@H](O)F |o1:1|")
                .unwrap()
                .mol,
            chematic_smiles::parse("CC=[C@]=CC").unwrap(),
            chematic_smiles::parse("F[S@SP1](F)(F)F").unwrap(),
            chematic_smiles::parse("C$C").unwrap(),
        ];
        for mol in molecules {
            assert!(matches!(
                etkdg_embed_corrected_checked(&mol, &RdkitEmbedOptions::default(), 2),
                Err(RdkitEmbedError::Unsupported(_))
            ));
        }
    }

    #[test]
    fn accepts_a_clean_conformer_with_declared_stereo() {
        let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](O)CBr").unwrap());
        let opts = RdkitEmbedOptions {
            random_seed: 7,
            et_version: 4,
            ..Default::default()
        };
        let checked = etkdg_embed_corrected_checked(&mol, &opts, 4).unwrap();
        let coordinates = checked.coordinates.expect("a clean conformer");
        assert_eq!(coordinates.len(), mol.atom_count());
        let seed = checked.seed.expect("accepted seed");
        assert_eq!(
            checked.attempts,
            1 + checked.embedding_failures
                + checked.geometry_rejections
                + checked.stereo_rejections
                + checked.unevaluable_stereo
        );
        assert_eq!(
            Some(coordinates),
            PreparedCorrectedEmbedding::new(&mol, &opts)
                .unwrap()
                .embed(seed)
                .unwrap()
        );
    }

    #[test]
    fn every_supported_element_has_a_contact_radius() {
        for smiles in ["FC(Cl)(Br)C(I)CN", "C[Si](C)(C)CP(C)CSC", "C[Se]CB(O)O"] {
            let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
            let opts = RdkitEmbedOptions {
                random_seed: 11,
                et_version: 4,
                ..Default::default()
            };
            let checked = etkdg_embed_corrected_checked(&mol, &opts, 3)
                .unwrap_or_else(|e| panic!("{smiles}: {e}"));
            assert!(checked.attempts >= 1 && checked.attempts <= 3, "{smiles}");
            assert_eq!(checked.coordinates.is_some(), checked.seed.is_some());
        }
    }

    #[test]
    fn exhausted_budget_reports_every_failed_attempt() {
        // A bridged lactam this small has no embeddable geometry.
        let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("O=C1N2CCC1C2").unwrap());
        let opts = RdkitEmbedOptions {
            random_seed: 42,
            et_version: 4,
            ..Default::default()
        };
        let checked = etkdg_embed_corrected_checked(&mol, &opts, 2).unwrap();
        assert_eq!((checked.coordinates, checked.seed), (None, None));
        assert_eq!(checked.attempts, 2);
        assert_eq!(
            checked.embedding_failures
                + checked.geometry_rejections
                + checked.stereo_rejections
                + checked.unevaluable_stereo,
            2
        );
    }

    #[test]
    fn contact_screen_excludes_one_two_and_one_three_pairs() {
        let chain3 = chematic_smiles::parse("CCC").unwrap();
        let close_13 = Coords3D {
            points: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.5, 0.0, 0.0),
                Point3::new(0.1, 0.0, 0.0),
            ],
        };
        assert!(!has_heavy_clash(&chain3, &close_13));
        let chain4 = chematic_smiles::parse("CCCC").unwrap();
        let close_14 = Coords3D {
            points: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.5, 0.0, 0.0),
                Point3::new(3.0, 0.0, 0.0),
                Point3::new(0.1, 0.0, 0.0),
            ],
        };
        assert!(has_heavy_clash(&chain4, &close_14));
    }
}
