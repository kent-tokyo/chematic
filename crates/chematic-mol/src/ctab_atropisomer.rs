//! Atropisomers of a CTAB, read from its wedges as RDKit 2026.09.3
//! `Chem.MolFromMolBlock` does (`detectAtropisomerChirality`).

use chematic_core::{AtomIdx, BondIdx, BondOrder, Molecule, Point3};
use chematic_perception::atropisomer::{AtropFrame, Wedge, detect_atropisomers};

/// The CTAB wedge pass: tetrahedral parities from the wedges, then the
/// atropisomers they fix (before the E/Z pass reuses the wedge orders).
pub(crate) fn apply_ctab_wedge_stereo(
    mol: &mut Molecule,
    coords: &[(f64, f64)],
    raw_z: &[f64],
) -> Vec<chematic_perception::StereoDiagnostic> {
    let diagnostics =
        chematic_perception::apply_ctab_local_parity_from_wedges_with_diagnostics(mol, coords);
    perceive_ctab_atropisomers(mol, coords, raw_z);
    diagnostics
}

/// Record the atropisomers the CTAB's wedges and coordinates fix. Runs
/// before the E/Z pass reuses the wedge bond orders. RDKit treats a block
/// with any non-zero z as 3D, where the coordinates alone decide.
pub(crate) fn perceive_ctab_atropisomers(mol: &mut Molecule, coords: &[(f64, f64)], raw_z: &[f64]) {
    let wedges: std::collections::HashMap<BondIdx, (AtomIdx, Wedge)> = mol
        .bonds()
        .filter_map(|(idx, bond)| match bond.order {
            BondOrder::Up => Some((idx, (bond.atom1, Wedge::Up))),
            BondOrder::Down => Some((idx, (bond.atom1, Wedge::Down))),
            _ => None,
        })
        .collect();
    if wedges.is_empty() || coords.len() != mol.atom_count() || !has_axis_candidate(mol, &wedges) {
        return;
    }
    let points: Vec<Point3> = coords
        .iter()
        .enumerate()
        .map(|(i, &(x, y))| Point3::new(x, y, raw_z.get(i).copied().unwrap_or(0.0)))
        .collect();
    let frame = if raw_z.iter().any(|&z| z != 0.0) {
        AtropFrame::ThreeD(&points)
    } else {
        AtropFrame::TwoD(&points)
    };
    let sp2: Vec<bool> = chematic_chem::hybridization_per_atom(mol)
        .into_iter()
        .map(|h| h == 2)
        .collect();
    for (bond, atropisomer) in detect_atropisomers(mol, &wedges, &sp2, frame) {
        mol.set_atropisomer(bond, atropisomer);
    }
}

/// Whether any bond next to a wedge's starting atom has the degrees of an
/// atropisomer axis. A wedge at a tetrahedral centre has none, so the
/// aromaticity and hybridization below are not needed for it.
fn has_axis_candidate(
    mol: &Molecule,
    wedges: &std::collections::HashMap<BondIdx, (AtomIdx, Wedge)>,
) -> bool {
    let fits = |end: AtomIdx| {
        (2..=3).contains(&(mol.degree(end) + chematic_core::implicit_hcount(mol, end) as usize))
    };
    wedges.iter().any(|(&wedged, &(start, _))| {
        fits(start)
            && mol
                .neighbors(start)
                .any(|(other, bond)| bond != wedged && fits(other))
    })
}

#[cfg(test)]
mod tests {
    use chematic_core::BondIdx;

    /// RDKit 2026.09.3 `Chem.MolFromMolBlock` on RDKit's own blocks for
    /// `Cc1cccc(Cl)c1-c1c(C)cccc1Br` with the axis (bond 7, atoms 7-8)
    /// tagged CW or CCW: 2D wedges (V2000, V3000) and an ETKDG conformer.
    fn rdkit_clockwise(block: &str) -> Vec<(BondIdx, Option<bool>)> {
        let mol = if block.contains("V3000") {
            crate::mol3000::read_mol_v3000_with_diagnostics(block)
                .unwrap()
                .mol
        } else {
            crate::mol2000::read_mol_with_diagnostics(block)
                .unwrap()
                .mol
        };
        mol.atropisomers()
            .into_iter()
            .map(|(bond, _)| (bond, mol.atropisomer_rdkit_clockwise(bond)))
            .collect()
    }

    macro_rules! fixture {
        ($name:literal) => {
            include_str!(concat!("../tests/fixtures/rdkit_atropisomer/", $name))
        };
    }

    #[test]
    fn wedged_biaryls_read_as_rdkit_does() {
        for (block, clockwise) in [
            (fixture!("biaryl_cw_2d.mol"), true),
            (fixture!("biaryl_cw_2d_v3000.mol"), true),
            (fixture!("biaryl_cw_3d.mol"), true),
            (fixture!("biaryl_ccw_2d.mol"), false),
            (fixture!("biaryl_ccw_2d_v3000.mol"), false),
            (fixture!("biaryl_ccw_3d.mol"), false),
        ] {
            assert_eq!(rdkit_clockwise(block), vec![(BondIdx(7), Some(clockwise))]);
        }
    }

    #[test]
    fn blocks_without_wedges_have_no_atropisomers() {
        let plain: String = fixture!("biaryl_cw_2d.mol")
            .lines()
            .map(|line| {
                // Clear the bond stereo field (columns 10-12) of bond lines.
                if line.split_whitespace().count() == 4 {
                    format!("{}  0", &line[..9])
                } else {
                    line.to_string()
                }
            })
            .collect::<Vec<_>>()
            .join("\n");
        assert!(rdkit_clockwise(&plain).is_empty());
    }
}
