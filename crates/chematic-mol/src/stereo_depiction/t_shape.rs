use chematic_core::{AtomIdx, Molecule};

/// A three-neighbour centre with an implicit H whose two plain bonds are
/// drawn opposite each other (a T shape with the wedge on the stem) does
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
    if angles.len() == 3 && chematic_core::implicit_hcount(mol, centre) == 1 {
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
