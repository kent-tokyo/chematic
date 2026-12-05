//! Sequential ETKDG version-4 Gaussian torsion term preparation.

use super::*;

/// Construct sequential version-4 Gaussian terms in RDKit order: forced
/// cis/trans terms, experimental patterns, then remaining flat-ring terms.
pub(in crate::rdkit_embed) fn prepare_gaussian_v4_terms(
    view: &RdkitMolView,
    forced_torsions: &[ForcedTorsion],
    use_exp_torsions: bool,
    use_basic_knowledge: bool,
    use_small_ring_torsions: bool,
    use_macrocycle_torsions: bool,
) -> Result<
    (
        crate::rdkit_embed::gaussian_torsion_field::GaussianTorsionField,
        Vec<[usize; 4]>,
    ),
    String,
> {
    prepare_gaussian_v4_terms_scaled(
        view,
        forced_torsions,
        use_exp_torsions,
        use_basic_knowledge,
        use_small_ring_torsions,
        use_macrocycle_torsions,
        false,
    )
}

/// All-in-one uses a smaller experimental/forced and aromatic-ring weight
/// than the sequential ETKDGv4 field.
pub(in crate::rdkit_embed) fn prepare_gaussian_v4_aio_terms(
    view: &RdkitMolView,
    forced_torsions: &[ForcedTorsion],
    use_exp_torsions: bool,
    use_basic_knowledge: bool,
    use_small_ring_torsions: bool,
    use_macrocycle_torsions: bool,
) -> Result<
    (
        crate::rdkit_embed::gaussian_torsion_field::GaussianTorsionField,
        Vec<[usize; 4]>,
    ),
    String,
> {
    prepare_gaussian_v4_terms_scaled(
        view,
        forced_torsions,
        use_exp_torsions,
        use_basic_knowledge,
        use_small_ring_torsions,
        use_macrocycle_torsions,
        true,
    )
}

pub(super) fn prepare_gaussian_v4_terms_scaled(
    view: &RdkitMolView,
    forced_torsions: &[ForcedTorsion],
    use_exp_torsions: bool,
    use_basic_knowledge: bool,
    use_small_ring_torsions: bool,
    use_macrocycle_torsions: bool,
    all_in_one: bool,
) -> Result<
    (
        crate::rdkit_embed::gaussian_torsion_field::GaussianTorsionField,
        Vec<[usize; 4]>,
    ),
    String,
> {
    use crate::rdkit_embed::gaussian_torsion::GaussianPeak;
    use crate::rdkit_embed::gaussian_torsion_field::{GaussianTorsionField, GaussianTorsionTerm};
    use crate::rdkit_embed::gaussian_torsion_patterns::match_v4_experimental_torsions_with_done;

    let mut done = vec![false; view.num_bonds()];
    let excluded = excluded_fused_ring_bonds(view);
    let ring_counts = bond_ring_counts(view);
    let mut terms = Vec::new();
    if use_basic_knowledge {
        for forced in forced_torsions {
            let atoms = forced.atoms;
            let bond = view
                .bond_between(atoms[1], atoms[2])
                .ok_or("forced torsion central bond missing")?;
            if excluded[bond] || ring_counts[bond] > 3 {
                done[bond] = true;
            }
            if done[bond] {
                continue;
            }
            terms.push(GaussianTorsionTerm {
                atoms,
                peaks: vec![GaussianPeak {
                    height: 2.305,
                    position: if forced.cis {
                        0.0
                    } else {
                        std::f64::consts::PI
                    },
                    width: 0.251,
                }],
                scale: if all_in_one { 0.05 } else { 1.0 },
            });
        }
    }
    if use_exp_torsions {
        let matches = match_v4_experimental_torsions_with_done(
            view,
            use_small_ring_torsions,
            use_macrocycle_torsions,
            &mut done,
        )
        .map_err(|e| e.to_string())?;
        terms.extend(matches.into_iter().map(|m| GaussianTorsionTerm {
            atoms: m.atoms,
            peaks: m.peaks,
            scale: if all_in_one { 0.05 } else { 1.0 },
        }));
    }
    if use_basic_knowledge {
        for ring in &view.atom_rings {
            if !(4..=6).contains(&ring.len()) {
                continue;
            }
            for position in 0..ring.len() {
                let atoms = std::array::from_fn(|offset| ring[(position + offset) % ring.len()]);
                let bond = view
                    .bond_between(atoms[1], atoms[2])
                    .ok_or("flat-ring central bond missing")?;
                if done[bond]
                    || !atoms
                        .iter()
                        .all(|&atom| view.atoms[atom].hybridization == 3)
                {
                    continue;
                }
                done[bond] = true;
                terms.push(GaussianTorsionTerm {
                    atoms,
                    peaks: vec![GaussianPeak {
                        height: 2.305,
                        position: 0.0,
                        width: 0.251,
                    }],
                    scale: if all_in_one { 0.75 } else { 100.0 },
                });
            }
        }
    }
    // RDKit can collect both forced and experimental candidates for the
    // same bond, but its force-field builder adds only the first candidate.
    // Only the retained term's end pair is excluded from distance restraints.
    let mut applied = vec![false; view.num_bonds()];
    terms.retain(|term| {
        let bond = view
            .bond_between(term.atoms[1], term.atoms[2])
            .expect("torsion central bond");
        if applied[bond] {
            false
        } else {
            applied[bond] = true;
            true
        }
    });
    let exclusions = terms.iter().map(|term| term.atoms).collect();
    let field = GaussianTorsionField::new(view.num_atoms(), terms).map_err(|e| e.to_string())?;
    Ok((field, exclusions))
}
