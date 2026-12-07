//! Bounded opt-in recovery from a short-angle UFF optimizer stall.
use super::geometry_checked_retry::{has_heavy_clash, validate_supported};
use crate::geometry_check::{GeometryCheckConfig, check_geometry};
use chematic_core::{AtomIdx, Coords3D, Molecule, Point3};
use chematic_ff::rdkit_uff::{RdkitUffField, RdkitUffOptimizationReport, rdkit_uff_has_all_params};

/// Results of a bounded experimental UFF recovery using the original field.
#[derive(Clone, Debug)]
pub struct UffTerminalRescueReport {
    /// Unmodified first optimization; its status is RDKit-compatible.
    pub baseline: RdkitUffOptimizationReport,
    /// Selected optimization, or baseline if no recovery was accepted.
    pub result: RdkitUffOptimizationReport,
    /// Coordinates at which `result` was evaluated, in original atom order.
    pub coordinates: Vec<[f64; 3]>,
    /// Number of moved-terminal candidates actually optimized.
    pub attempts: usize,
    /// Whether a lower-energy, screened trial replaced the baseline.
    pub rescued: bool,
    /// Whether result meets the requested status, gradient and geometry screens.
    pub passes_screen: bool,
}

/// Optimize and optionally rotate a terminal heavy ligand away from a severe
/// short-angle stall. Trials use the original RDKit-compatible UFF field.
/// A trial replaces the baseline only when it has lower energy, optimizer status
/// 0, raw maximum gradient <= `gradient_tolerance`, and passes bounded geometry
/// and declared-stereo screens. This is experimental: unspecified stereo and
/// physical/experimental conformer quality are not certified. Requires one
/// connected explicit-H molecule with supported stereo, radii and UFF types.
pub fn uff_terminal_angle_rescue(
    mol: &Molecule,
    coords: &[[f64; 3]],
    max_iters: u32,
    gradient_tolerance: f64,
    max_trials: usize,
) -> Result<UffTerminalRescueReport, String> {
    validate_input(mol, coords, max_iters, gradient_tolerance, max_trials)?;
    let field = RdkitUffField::new(mol, coords, 10.0, true);
    let mut pos = coords.as_flattened().to_vec();
    let baseline = field
        .optimize_with_report(&mut pos, max_iters)
        .map_err(str::to_owned)?;
    let baseline_pos = pos.clone();
    let baseline_passes = passes(mol, &pos, &baseline, gradient_tolerance);
    let mut output = UffTerminalRescueReport {
        baseline,
        result: baseline,
        coordinates: as_coords(&pos),
        attempts: 0,
        rescued: false,
        passes_screen: baseline_passes,
    };
    if baseline_passes || baseline.max_abs_gradient <= gradient_tolerance {
        return Ok(output);
    }
    for (a, center, b) in stalled_angles(&field, &baseline_pos) {
        for (stationary, moving) in [(a, b), (b, a)] {
            if output.attempts >= max_trials {
                return Ok(output);
            }
            let Some(mut trial) = moved_terminal(mol, &baseline_pos, stationary, center, moving)
            else {
                continue;
            };
            output.attempts += 1;
            let Ok(report) = field.optimize_with_report(&mut trial, max_iters) else {
                continue;
            };
            if report.energy_at_position < output.result.energy_at_position
                && passes(mol, &trial, &report, gradient_tolerance)
            {
                output.result = report;
                output.coordinates = as_coords(&trial);
                output.rescued = true;
                output.passes_screen = true;
            }
        }
    }
    Ok(output)
}

fn validate_input(
    mol: &Molecule,
    coords: &[[f64; 3]],
    iters: u32,
    tol: f64,
    trials: usize,
) -> Result<(), String> {
    if mol.atom_count() > 512
        || coords.len() != mol.atom_count()
        || coords.iter().flatten().any(|x| !x.is_finite())
    {
        return Err("invalid coordinates or molecule exceeds 512 atoms".into());
    }
    if !(1..=10_000).contains(&iters)
        || !(1..=16).contains(&trials)
        || !tol.is_finite()
        || tol <= 0.0
    {
        return Err("invalid iteration, trial or gradient limit".into());
    }
    if mol
        .atoms()
        .any(|(index, _)| mol.implicit_hydrogen_count(index) != 0)
    {
        return Err("explicit hydrogens are required".into());
    }
    validate_supported(mol).map_err(|e| e.to_string())?;
    if mol.has_atropisomers() || !rdkit_uff_has_all_params(mol) {
        return Err("unsupported atropisomer or missing UFF parameters".into());
    }
    Ok(())
}

fn passes(mol: &Molecule, pos: &[f64], report: &RdkitUffOptimizationReport, tol: f64) -> bool {
    if report.status != 0 || report.max_abs_gradient > tol {
        return false;
    }
    let points = Coords3D {
        points: pos
            .chunks(3)
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect(),
    };
    let Ok(check) = check_geometry(mol, &points, &GeometryCheckConfig::default()) else {
        return false;
    };
    check.skipped_bonds.is_empty()
        && check.bond_violations.is_empty()
        && check.nonbonded_clashes.is_empty()
        && check.stereo_groups_not_evaluated == 0
        && check.stereo.n_violations() == 0
        && check.stereo.n_unevaluable() == 0
        && !has_heavy_clash(mol, &points)
}

fn as_coords(pos: &[f64]) -> Vec<[f64; 3]> {
    pos.chunks(3).map(|p| [p[0], p[1], p[2]]).collect()
}

fn stalled_angles(field: &RdkitUffField, pos: &[f64]) -> Vec<(usize, usize, usize)> {
    field
        .debug_terms()
        .into_iter()
        .filter_map(|(kind, atoms, params)| {
            if kind != "angle"
                || atoms.len() != 3
                || params.len() != 3
                || !(1.0..=4.0).contains(&params[2])
            {
                return None;
            }
            let (a, c, b) = (atoms[0], atoms[1], atoms[2]);
            let u = direction(pos, a, c)?;
            let v = direction(pos, b, c)?;
            (dot(u, v) >= 0.86).then_some((a, c, b))
        })
        .collect()
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn unit(v: [f64; 3]) -> Option<[f64; 3]> {
    let n = dot(v, v).sqrt();
    (n.is_finite() && n > 1e-10).then(|| v.map(|x| x / n))
}
fn direction(pos: &[f64], a: usize, b: usize) -> Option<[f64; 3]> {
    unit(std::array::from_fn(|i| pos[3 * a + i] - pos[3 * b + i]))
}

fn moved_terminal(
    mol: &Molecule,
    pos: &[f64],
    fixed: usize,
    center: usize,
    moving: usize,
) -> Option<Vec<f64>> {
    let atom = AtomIdx(moving as u32);
    if mol.atom(atom).element.atomic_number() <= 1 || mol.neighbors(atom).count() != 1 {
        return None;
    }
    let u = direction(pos, fixed, center)?;
    let v = direction(pos, moving, center)?;
    let d = dot(u, v);
    let w = unit(std::array::from_fn(|i| v[i] - d * u[i]))?;
    let length = (0..3)
        .map(|i| (pos[3 * moving + i] - pos[3 * center + i]).powi(2))
        .sum::<f64>()
        .sqrt();
    let mut out = pos.to_vec();
    for i in 0..3 {
        out[3 * moving + i] =
            pos[3 * center + i] + length * (-0.5 * u[i] + (3.0_f64.sqrt() / 2.0) * w[i]);
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rdkit_embed::{RdkitEmbedOptions, rdkit_embed_multiple_confs};

    #[test]
    fn recovers_short_angle_stall_without_changing_force_field() {
        let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("FP(F)(F)(F)F").unwrap());
        let embedded = rdkit_embed_multiple_confs(
            &mol,
            8,
            &RdkitEmbedOptions {
                random_seed: 42,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(embedded.len(), 8);
        let report = uff_terminal_angle_rescue(&mol, &embedded[4], 200, 0.01, 16).unwrap();
        assert!(report.baseline.max_abs_gradient > 10.0, "{report:?}");
        assert!(report.rescued && report.passes_screen, "{report:?}");
        assert!(report.attempts > 0 && report.attempts <= 16);
        assert!(report.result.max_abs_gradient <= 0.01);
        assert!(report.result.energy_at_position < report.baseline.energy_at_position);
        let same_field = RdkitUffField::new(&mol, &embedded[4], 10.0, true);
        assert!(
            (same_field.energy(report.coordinates.as_flattened())
                - report.result.energy_at_position)
                .abs()
                < 1e-9
        );
        assert!(passes(
            &mol,
            report.coordinates.as_flattened(),
            &report.result,
            0.01
        ));
    }

    #[test]
    fn screen_rejects_mirrored_declared_stereo() {
        let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](O)F").unwrap());
        let embedded = rdkit_embed_multiple_confs(
            &mol,
            1,
            &RdkitEmbedOptions {
                random_seed: 42,
                ..Default::default()
            },
        )
        .unwrap();
        let mut mirrored = embedded[0].clone();
        for point in &mut mirrored {
            point[0] = -point[0];
        }
        let fake = RdkitUffOptimizationReport {
            status: 0,
            cached_energy: 0.0,
            energy_at_position: 0.0,
            max_abs_gradient: 0.0,
        };
        assert!(!passes(&mol, mirrored.as_flattened(), &fake, 0.01));
    }

    #[test]
    fn healthy_baseline_is_not_modified_and_bad_options_refuse() {
        let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("FP(F)(F)(F)F").unwrap());
        let coords = rdkit_embed_multiple_confs(
            &mol,
            1,
            &RdkitEmbedOptions {
                random_seed: 42,
                ..Default::default()
            },
        )
        .unwrap();
        let report = uff_terminal_angle_rescue(&mol, &coords[0], 200, 0.01, 16).unwrap();
        assert!(
            report.passes_screen && !report.rescued && report.attempts == 0,
            "{report:?}"
        );
        assert_eq!(report.baseline, report.result);
        assert!(uff_terminal_angle_rescue(&mol, &coords[0], 0, 0.01, 16).is_err());
        assert!(uff_terminal_angle_rescue(&mol, &coords[0], 200, f64::NAN, 16).is_err());
        assert!(uff_terminal_angle_rescue(&mol, &coords[0], 200, 0.01, 0).is_err());
        assert!(uff_terminal_angle_rescue(&mol, &coords[0][..5], 200, 0.01, 16).is_err());
        let implicit = chematic_smiles::parse("CC").unwrap();
        let error =
            uff_terminal_angle_rescue(&implicit, &[[0.0; 3], [1.5, 0.0, 0.0]], 200, 0.01, 16)
                .unwrap_err();
        assert!(error.contains("explicit hydrogens"), "{error}");
    }
}
