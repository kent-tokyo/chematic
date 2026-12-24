use chematic_core::{AtomIdx, Molecule};

/// A three-neighbour centre (with an implicit H or a lone pair) whose two
/// plain bonds are drawn opposite each other (a T shape with the wedge on the stem) does
/// not decide the configuration (IUPAC 2006 ST-1.2): Open Babel and CDK
/// read the enantiomer of what RDKit reads. Wedge one of the opposite
/// bonds instead.
pub(super) fn wedge_on_stem(
    mol: &Molecule,
    centre: AtomIdx,
    wedged: AtomIdx,
    angles: &[f64],
    min_separation_deg: f64,
) -> bool {
    if angles.len() == 3 && chematic_core::implicit_hcount(mol, centre) <= 1 {
        let plain: Vec<f64> = mol
            .neighbors(centre)
            .zip(angles)
            .filter(|&((nb, _), _)| nb != wedged)
            .map(|(_, &a)| a)
            .collect();
        if let [a, b] = plain[..] {
            let d = (a - b).rem_euclid(std::f64::consts::TAU);
            let between = d.min(std::f64::consts::TAU - d);
            if std::f64::consts::PI - between < min_separation_deg.to_radians() {
                return true;
            }
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    /// VS132 of the CIP Validation Suite is a lone-pair nitrogen; before, only
    /// a centre with a hydrogen was protected.
    #[test]
    fn the_stem_of_a_t_is_not_wedged_with_a_hydrogen_or_a_lone_pair() {
        for smiles in ["FC(Cl)Br", "CN(CC)CCC"] {
            let mol = chematic_smiles::parse(smiles).unwrap();
            let centre = AtomIdx(1);
            let neighbors: Vec<AtomIdx> = mol.neighbors(centre).map(|(n, _)| n).collect();
            // Two bonds opposite each other, the third at a right angle.
            let angles = [0.0, std::f64::consts::PI, std::f64::consts::FRAC_PI_2];
            assert!(
                wedge_on_stem(&mol, centre, neighbors[2], &angles, 10.0),
                "{smiles}"
            );
            assert!(
                !wedge_on_stem(&mol, centre, neighbors[0], &angles, 10.0),
                "{smiles}"
            );
        }
    }
}
