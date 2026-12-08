//! chematic's torsion fingerprint deviation against RDKit 2026.09.3
//! `rdkit.Chem.TorsionFingerprints`.

use chematic_3d::{
    RdkitTfdError, RdkitTfdMaxDev, RdkitTfdOptions, rdkit_tfd, rdkit_tfd_matrix,
    rdkit_torsion_lists, rdkit_torsion_weights,
};
use chematic_core::Molecule;
use serde_json::Value;

const FIXTURE: &str = include_str!("data/rdkit-tfd-2026.09.3.json");

fn molecule(rec: &Value) -> Molecule {
    match rec["kind"].as_str().unwrap() {
        "molblock" => {
            chematic_mol::parse_mol(rec["molblock"].as_str().unwrap())
                .unwrap()
                .0
        }
        _ => chematic_smiles::parse(rec["smiles"].as_str().unwrap()).unwrap(),
    }
}

fn rows(v: &Value) -> Vec<[f64; 3]> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|p| {
            let p = p.as_array().unwrap();
            [
                p[0].as_f64().unwrap(),
                p[1].as_f64().unwrap(),
                p[2].as_f64().unwrap(),
            ]
        })
        .collect()
}

fn torsions(v: &Value) -> Vec<(Vec<[usize; 4]>, f64)> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|t| {
            let q = t[0]
                .as_array()
                .unwrap()
                .iter()
                .map(|q| {
                    let q: Vec<usize> = q
                        .as_array()
                        .unwrap()
                        .iter()
                        .map(|x| x.as_u64().unwrap() as usize)
                        .collect();
                    [q[0], q[1], q[2], q[3]]
                })
                .collect();
            (q, t[1].as_f64().unwrap())
        })
        .collect()
}

fn floats(v: &Value) -> Vec<f64> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_f64().unwrap())
        .collect()
}

#[test]
fn tfd_matches_rdkit_2026_09_3() {
    let fixture: Value = serde_json::from_str(FIXTURE).unwrap();
    for rec in fixture["molecules"].as_array().unwrap() {
        let mol = molecule(rec);
        let confs: Vec<Vec<[f64; 3]>> = rec["confs"].as_array().unwrap().iter().map(rows).collect();
        let refs: Vec<&[[f64; 3]]> = confs.iter().map(|c| c.as_slice()).collect();
        let smi = rec["smiles"].as_str().unwrap();

        let lists = rdkit_torsion_lists(&mol, &RdkitTfdOptions::default()).unwrap();
        let got = |l: &[chematic_3d::RdkitTorsion]| -> Vec<(Vec<[usize; 4]>, f64)> {
            l.iter().map(|t| (t.quartets.clone(), t.max_dev)).collect()
        };
        assert_eq!(got(&lists.non_ring), torsions(&rec["non_ring"]), "{smi}");
        assert_eq!(got(&lists.ring), torsions(&rec["ring"]), "{smi}");
        assert_eq!(
            rdkit_torsion_weights(&mol, true).unwrap(),
            floats(&rec["weights"]),
            "{smi}"
        );

        let d = RdkitTfdOptions::default();
        let settings = [
            ("default", d),
            (
                "no_weights",
                RdkitTfdOptions {
                    use_weights: false,
                    ..d
                },
            ),
            (
                "spec",
                RdkitTfdOptions {
                    max_dev: RdkitTfdMaxDev::Spec,
                    ..d
                },
            ),
            (
                "colinear",
                RdkitTfdOptions {
                    ignore_colinear_bonds: false,
                    ..d
                },
            ),
        ];
        for (name, o) in settings {
            let m = rdkit_tfd_matrix(&mol, &refs, &o).unwrap();
            assert_eq!(m, floats(&rec["tfd"][name]), "{smi} {name}");
        }
        assert_eq!(
            rdkit_tfd(&mol, &confs[1], &confs[0], &d).unwrap(),
            floats(&rec["tfd"]["default"])[0]
        );
    }
}

#[test]
fn tfd_refuses_what_rdkit_cannot_weight() {
    // Ethanol: no atom has two heavy neighbours, so RDKit's
    // _findCentralBond raises IndexError.
    let mol = chematic_smiles::parse("CCO").unwrap();
    let c = vec![[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [2.0, 1.4, 0.0]];
    assert_eq!(
        rdkit_tfd(&mol, &c, &c, &RdkitTfdOptions::default()),
        Err(RdkitTfdError::NoCentralBond)
    );
    // Without weights RDKit returns 0.0 (no torsions, nothing to divide).
    let o = RdkitTfdOptions {
        use_weights: false,
        ..RdkitTfdOptions::default()
    };
    assert_eq!(rdkit_tfd(&mol, &c, &c, &o), Ok(0.0));
    assert_eq!(
        rdkit_tfd(&mol, &c[..2], &c, &o),
        Err(RdkitTfdError::LengthMismatch { atoms: 3, rows: 2 })
    );
    let bad = vec![[0.0, 0.0, 0.0], [f64::NAN, 0.0, 0.0], [2.0, 1.4, 0.0]];
    assert_eq!(
        rdkit_tfd(&mol, &c, &bad, &o),
        Err(RdkitTfdError::NonFiniteCoordinate { atom_index: 1 })
    );
    for e in [
        RdkitTfdError::NoCentralBond,
        RdkitTfdError::LengthMismatch { atoms: 3, rows: 2 },
        RdkitTfdError::NonFiniteCoordinate { atom_index: 1 },
        RdkitTfdError::Morgan("x".into()),
    ] {
        assert!(!e.to_string().is_empty());
    }
}
