use chematic_mol::stereo_depiction::with_stereo_depiction;
use chematic_smiles::parse;

#[test]
fn exposed_narrow_stereo_cases_are_widened() {
    // These eleven cases were selected from an already-exposed PubChem sample;
    // they are regression cases, not an independent quality estimate.
    let lines: Vec<_> = include_str!("fixtures/exposed_narrow_stereo_11.smi")
        .lines()
        .collect();
    assert_eq!(lines.len(), 11);
    for smiles in lines {
        let mol = parse(smiles).unwrap();
        let ring = chematic_perception::ring_bond_flags_shared(&mol);
        with_stereo_depiction(&mol, |_, layout| {
            for (atom, _) in mol.atoms() {
                if mol.degree(atom) != 3 || mol.neighbors(atom).any(|(_, b)| ring[b.0 as usize]) {
                    continue;
                }
                let origin = layout.coords[atom.0 as usize];
                let mut angles: Vec<f64> = mol
                    .neighbors(atom)
                    .map(|(n, _)| {
                        let p = layout.coords[n.0 as usize];
                        (p.y - origin.y)
                            .atan2(p.x - origin.x)
                            .rem_euclid(std::f64::consts::TAU)
                    })
                    .collect();
                angles.sort_by(f64::total_cmp);
                for i in 0..3 {
                    let gap = (angles[(i + 1) % 3] - angles[i]).rem_euclid(std::f64::consts::TAU);
                    assert!(
                        gap >= std::f64::consts::FRAC_PI_2 - 1e-6,
                        "{smiles}: atom {} gap {}",
                        atom.0,
                        gap.to_degrees()
                    );
                }
            }
        });
    }
}
