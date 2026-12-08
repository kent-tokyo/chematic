//! RDKit's distance-dependent MMFF dielectric (`SetMMFFDielectricModel(2)`),
//! goldens from `scripts/generators/gen_mmff_distance_dielectric.py`.
use chematic_core::Molecule;
use chematic_ff::rdkit_mmff::{MmffVariant, RdkitMmffField};

fn fixture() -> serde_json::Value {
    serde_json::from_str(include_str!(
        "../../../validation/openbabel_issues/mmff-distance-dielectric/cases.json"
    ))
    .unwrap()
}
fn field(
    smiles: &str,
    coords: &serde_json::Value,
    variant: MmffVariant,
) -> (RdkitMmffField, Vec<f64>) {
    let mol: Molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
    let coords: Vec<[f64; 3]> = serde_json::from_value(coords.clone()).unwrap();
    let f = RdkitMmffField::with_terms(&mol, &coords, variant, 100., false, [true; 7]).unwrap();
    (f, coords.into_iter().flatten().collect())
}
fn near(actual: f64, expected: f64, tol: f64) {
    assert!(
        (actual - expected).abs() <= tol * (1. + expected.abs()),
        "{actual} != {expected}"
    );
}

#[test]
fn energy_and_gradient_match_rdkit_distance_model() {
    let data = fixture();
    assert_eq!(data["dielectric_model"], "distance");
    for row in data["cases"].as_array().unwrap() {
        for reference in row["references"].as_array().unwrap() {
            let variant = if reference["variant"] == "MMFF94" {
                MmffVariant::Mmff94
            } else {
                MmffVariant::Mmff94s
            };
            let (mut f, pos) = field(row["smiles"].as_str().unwrap(), &row["coords"], variant);
            let constant = f.energy(&pos);
            assert!(!f.distance_dependent_dielectric());
            f.set_dielectric_constant(reference["epsilon"].as_f64().unwrap())
                .unwrap();
            f.set_distance_dependent_dielectric(true);
            assert!(f.distance_dependent_dielectric());
            near(f.energy(&pos), reference["energy"].as_f64().unwrap(), 1e-11);
            let mut g = vec![0.; pos.len()];
            f.gradient(&pos, &mut g);
            for (a, e) in g.iter().zip(reference["gradient"].as_array().unwrap()) {
                near(*a, e.as_f64().unwrap(), 1e-10);
            }
            f.set_distance_dependent_dielectric(false);
            f.set_dielectric_constant(1.).unwrap();
            assert_eq!(f.energy(&pos).to_bits(), constant.to_bits());
        }
    }
}

#[test]
fn minimization_matches_rdkit_distance_model() {
    let data = fixture();
    for row in data["minimized"].as_array().unwrap() {
        let (mut f, mut pos) = field(
            row["smiles"].as_str().unwrap(),
            &row["start"],
            MmffVariant::Mmff94,
        );
        f.set_dielectric_constant(row["epsilon"].as_f64().unwrap())
            .unwrap();
        f.set_distance_dependent_dielectric(true);
        let (status, energy) = f.optimize(&mut pos, 2000);
        assert_eq!(i64::from(status), row["status"].as_i64().unwrap());
        near(energy, row["energy"].as_f64().unwrap(), 1e-6);
        let expected: Vec<[f64; 3]> = serde_json::from_value(row["coords"].clone()).unwrap();
        for (a, e) in pos.iter().zip(expected.iter().flatten()) {
            assert!((a - e).abs() < 1e-2, "{a} != {e} ({})", row["smiles"]);
        }
    }
}
