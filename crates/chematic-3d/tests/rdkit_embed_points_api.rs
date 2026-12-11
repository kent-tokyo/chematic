//! The public bounds-matrix entry points `embed_points` and
//! `embed_initial_points` on a plain triangle with no stereo constraints.
use chematic_3d::rdkit_embed::{
    BoundsMatrix, EmbedArgs, EmbedParams, embed_initial_points, embed_points,
};

fn triangle() -> BoundsMatrix {
    let n = 3;
    let mut raw = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            if i < j {
                raw[i * n + j] = 1.6; // upper bound
            } else if i > j {
                raw[i * n + j] = 1.4; // lower bound
            }
        }
    }
    BoundsMatrix::from_raw(n, raw)
}

fn distance(p: &[f64], i: usize, j: usize) -> f64 {
    (0..3)
        .map(|k| (p[3 * i + k] - p[3 * j + k]).powi(2))
        .sum::<f64>()
        .sqrt()
}

#[test]
fn triangle_embeds_within_its_bounds() {
    let mmat = triangle();
    let args = EmbedArgs {
        mmat: &mmat,
        chiral_centers: &[],
        tetrahedral_centers: &[],
        double_bond_ends: &[],
        stereo_double_bonds: &[],
        exp_torsions: None,
    };
    let params = EmbedParams::default();
    for points in [
        embed_points(3, &args, &params, 42).unwrap().unwrap(),
        embed_initial_points(3, &args, &params, 42)
            .unwrap()
            .unwrap(),
    ] {
        assert_eq!(points.len(), 9);
        assert!(points.iter().all(|v| v.is_finite()));
        for (i, j) in [(0, 1), (0, 2), (1, 2)] {
            let d = distance(&points, i, j);
            assert!((1.0..=2.0).contains(&d), "{i}-{j}: {d}");
        }
    }
    // The same seed gives the same embedding.
    assert_eq!(
        embed_points(3, &args, &params, 7).unwrap(),
        embed_points(3, &args, &params, 7).unwrap()
    );
}

#[test]
fn extra_options_refuse_molecules_outside_the_rdkit_model() {
    use chematic_3d::rdkit_embed::{
        RdkitEmbedExtraOptions, RdkitEmbedOptions, rdkit_embed_multiple_confs_ext,
    };
    let mol = chematic_smiles::parse("C(C)(C)(C)(C)C").unwrap();
    let options = RdkitEmbedOptions {
        random_seed: 42,
        ..Default::default()
    };
    let extra = RdkitEmbedExtraOptions::default().with_random_coords(true);
    assert!(rdkit_embed_multiple_confs_ext(&mol, 2, &options, &extra).is_err());
    let ethyne = chematic_chem::add_hydrogens(&chematic_smiles::parse("C#C").unwrap());
    let confs = rdkit_embed_multiple_confs_ext(&ethyne, 2, &options, &extra).unwrap();
    assert_eq!(confs.len(), 2);
}
