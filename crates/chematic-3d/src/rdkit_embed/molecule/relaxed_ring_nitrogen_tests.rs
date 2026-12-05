use super::*;

fn molecule(smiles: &str) -> Molecule {
    chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap())
}

#[test]
fn unaffected_molecules_and_invalid_inputs_preserve_contract() {
    let mol = molecule("C[C@H](O)F");
    for et_version in [2, 4] {
        let options = RdkitEmbedOptions {
            et_version,
            ..Default::default()
        };
        assert_eq!(
            etkdg_embed_molecule_corrected(&mol, &options).unwrap(),
            etkdg_embed_corrected_relaxed_ring_nitrogen(&mol, &options).unwrap()
        );
    }
    // These four-membered N ring systems are not beta-lactams; the
    // experimental policy must not change their coordinates.
    for smiles in [
        "c1ccc2c(c1)SC1=[S+][Cu]3([S+]=C4Sc5ccccc5[N]43)[N]12",
        "c1ccc(N2N=C3N(c4ccccc4)C2N3c2ccccc2)cc1",
    ] {
        let atypical = molecule(smiles);
        let options = RdkitEmbedOptions {
            et_version: 4,
            ..Default::default()
        };
        assert_eq!(
            etkdg_embed_molecule_corrected(&atypical, &options),
            etkdg_embed_corrected_relaxed_ring_nitrogen(&atypical, &options)
        );
    }
    let multi = molecule("C.C");
    assert!(matches!(
        etkdg_embed_corrected_relaxed_ring_nitrogen(&multi, &Default::default()),
        Err(RdkitEmbedError::Unsupported(_))
    ));
    let invalid = RdkitEmbedOptions {
        et_version: 3,
        ..Default::default()
    };
    assert!(etkdg_embed_corrected_relaxed_ring_nitrogen(&mol, &invalid).is_err());
}

#[test]
#[cfg(all(target_os = "macos", target_arch = "aarch64"))]
fn fused_beta_lactam_seed_42_has_less_extreme_angle() {
    let mol = molecule("C[C@@H](O)[C@H]1C(=O)N2C(C(=O)[O-])=C([C@H]3CCCO3)S[C@H]12");
    let options = RdkitEmbedOptions {
        et_version: 4,
        ..Default::default()
    };
    let original = etkdg_embed_molecule_corrected(&mol, &options).unwrap();
    let relaxed = etkdg_embed_corrected_relaxed_ring_nitrogen(&mol, &options).unwrap();
    fn angle(coords: &[[f64; 3]]) -> f64 {
        let u = std::array::from_fn::<_, 3, _>(|i| coords[4][i] - coords[6][i]);
        let v = std::array::from_fn::<_, 3, _>(|i| coords[7][i] - coords[6][i]);
        let dot = (0..3).map(|i| u[i] * v[i]).sum::<f64>();
        let norm =
            (u.iter().map(|x| x * x).sum::<f64>() * v.iter().map(|x| x * x).sum::<f64>()).sqrt();
        (dot / norm).clamp(-1.0, 1.0).acos().to_degrees()
    }
    assert!(angle(&original) > 155.0);
    assert!((140.0..150.0).contains(&angle(&relaxed)));
    let coords = chematic_core::Coords3D {
        points: relaxed
            .iter()
            .map(|p| chematic_core::Point3::new(p[0], p[1], p[2]))
            .collect(),
    };
    assert!(crate::stereo_constraints::verify_stereo(&mol, &coords).is_fully_satisfied());
}
