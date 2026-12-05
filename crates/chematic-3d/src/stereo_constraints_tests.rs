use super::*;

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smiles::parse;

    fn mol(s: &str) -> Molecule {
        parse(s).unwrap_or_else(|e| panic!("parse '{s}': {e:?}"))
    }

    #[test]
    fn bridgehead_nitrogen_checks_declared_pyramidal_parity() {
        let smiles = "Cn1cc(C2=NC[C@@]3(C[N@@]4CC[C@@H]3C4)O2)c2ccccc21";
        let molecule = chematic_chem::add_hydrogens(&mol(smiles));
        let points = include_str!("../tests/fixtures/bridgehead-nitrogen-rdkit.dat")
            .lines()
            .filter(|line| !line.starts_with('#'))
            .map(|line| {
                let v: Vec<f64> = line
                    .split_whitespace()
                    .map(|s| s.parse().unwrap())
                    .collect();
                assert_eq!(v.len(), 3);
                Point3::new(v[0], v[1], v[2])
            })
            .collect();
        let coords = Coords3D { points };
        assert_eq!(coords.points.len(), molecule.atom_count());
        let status = |coords: &Coords3D| {
            verify_stereo(&molecule, coords)
                .tetrahedral
                .into_iter()
                .find(|row| row.atom == AtomIdx(9))
                .unwrap()
                .status
        };
        assert_eq!(status(&coords), StereoStatus::Satisfied);

        // Reflect just the pyramidal center through its three-neighbor plane.
        let [a, b, c] = [coords.points[8], coords.points[10], coords.points[13]];
        let normal = b.sub(&a).cross(&c.sub(&a)).try_normalize().unwrap();
        let distance = coords.points[9].sub(&a).dot(&normal);
        let projection = coords.points[9].sub(&normal.scale(distance));
        let mut inverted = coords.clone();
        inverted.points[9] = coords.points[9].sub(&normal.scale(2.0 * distance));
        assert_eq!(status(&inverted), StereoStatus::Violated);
        let failure = repair_stereo(&molecule, &inverted).unwrap_err();
        assert!(failure.failures.contains(&(
            StereoElement::Tetrahedral(AtomIdx(9)),
            RepairRejectionReason::NoBridgeEligibleSubstituent,
        )));
        let mut planar = coords.clone();
        planar.points[9] = projection.add(&normal.scale(1e-5));
        assert_eq!(
            status(&planar),
            StereoStatus::Unevaluable(StereoRejectionReason::DegenerateGeometry)
        );

        // Both the RDKit-compatible graph and a graph whose provenance was
        // cleared by an unrelated edit must retain the same spatial meaning.
        let heavy = mol(smiles);
        let heavy_coords = Coords3D {
            points: coords.points[..heavy.atom_count()].to_vec(),
        };
        let compatible = chematic_smiles::rdkit_parsed_molecule(&heavy).unwrap();
        let mut edited = mol(&format!("{smiles}.C"));
        edited.remove_atom(AtomIdx((edited.atom_count() - 1) as u32));
        for graph in [&compatible, &edited] {
            let report = verify_stereo(graph, &heavy_coords);
            let n = report
                .tetrahedral
                .iter()
                .find(|item| item.atom == AtomIdx(9))
                .unwrap();
            assert_eq!(n.status, StereoStatus::Satisfied);
        }
    }

    #[test]
    fn bridgehead_nitrogen_geometry_survives_random_smiles_order() {
        let original: Vec<Point3> = include_str!("../tests/fixtures/bridgehead-nitrogen-rdkit.dat")
            .lines()
            .filter(|line| !line.starts_with('#'))
            .map(|line| {
                let v: Vec<f64> = line
                    .split_whitespace()
                    .map(|s| s.parse().unwrap())
                    .collect();
                Point3::new(v[0], v[1], v[2])
            })
            .collect();
        let [a, b, c] = [original[8], original[10], original[13]];
        let normal = b.sub(&a).cross(&c.sub(&a)).try_normalize().unwrap();
        let mut reflected = original.clone();
        let height = original[9].sub(&a).dot(&normal);
        reflected[9] = original[9].sub(&normal.scale(2.0 * height));
        for line in include_str!("../tests/fixtures/bridgehead-nitrogen-rdkit-random.tsv").lines() {
            let parts: Vec<_> = line.split('\t').collect();
            let molecule = mol(parts[0]);
            let points = (0..molecule.atom_count())
                .map(|index| {
                    let map = molecule.atom(AtomIdx(index as u32)).atom_map.unwrap() as usize;
                    original[map - 1]
                })
                .collect();
            let nitrogen = AtomIdx(parts[1].parse().unwrap());
            let report = verify_stereo(&molecule, &Coords3D { points });
            let row = report
                .tetrahedral
                .iter()
                .find(|row| row.atom == nitrogen)
                .unwrap();
            assert_eq!(row.status, StereoStatus::Satisfied, "{}", parts[0]);
            let mirrored = (0..molecule.atom_count())
                .map(|index| {
                    let map = molecule.atom(AtomIdx(index as u32)).atom_map.unwrap() as usize;
                    reflected[map - 1]
                })
                .collect();
            let report = verify_stereo(&molecule, &Coords3D { points: mirrored });
            let row = report
                .tetrahedral
                .iter()
                .find(|row| row.atom == nitrogen)
                .unwrap();
            assert_eq!(row.status, StereoStatus::Violated, "{}", parts[0]);
        }
    }

    #[test]
    fn nitrogen_geometry_matches_rdkit_carbon_proxy() {
        // RDKit's 3D inference does not retain these nitrogen tags. The
        // fixture uses an explicit-H carbon proxy with the same three ligand
        // positions and records RDKit's inferred tetrahedral tag; it compares
        // parity, not force-field quality or nitrogen inversion stability.
        let rows: Vec<serde_json::Value> = serde_json::from_str(include_str!(
            "../tests/fixtures/nitrogen-carbon-proxy-rdkit.json"
        ))
        .unwrap();
        assert_eq!(rows.len(), 14);
        for row in rows {
            let smiles = row["smiles"].as_str().unwrap();
            let molecule = chematic_chem::add_hydrogens(&mol(smiles));
            let points = row["coords"]
                .as_array()
                .unwrap()
                .iter()
                .map(|point| {
                    let xyz = point.as_array().unwrap();
                    Point3::new(
                        xyz[0].as_f64().unwrap(),
                        xyz[1].as_f64().unwrap(),
                        xyz[2].as_f64().unwrap(),
                    )
                })
                .collect();
            let index = AtomIdx(row["atom"].as_u64().unwrap() as u32);
            let report = verify_stereo(&molecule, &Coords3D { points });
            let status = report
                .tetrahedral
                .iter()
                .find(|item| item.atom == index)
                .unwrap()
                .status;
            let expected = match row["expected"].as_str().unwrap() {
                "satisfied" => StereoStatus::Satisfied,
                "violated" => StereoStatus::Violated,
                value => panic!("unexpected oracle result: {value}"),
            };
            assert_eq!(status, expected, "{smiles} reflected={}", row["reflected"]);
        }
    }

    #[test]
    fn acyclic_nitrogen_repair_rechecks_the_result() {
        let molecule = mol("C[N@](F)Cl");
        let mut coords = Coords3D {
            points: vec![
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(0.0, 0.0, 1.0),
            ],
        };
        let status = |coords: &Coords3D| verify_stereo(&molecule, coords).tetrahedral[0].status;
        if status(&coords) == StereoStatus::Satisfied {
            coords.points.swap(2, 3);
        }
        assert_eq!(status(&coords), StereoStatus::Violated);
        let repaired = repair_stereo(&molecule, &coords).unwrap();
        assert_eq!(status(&repaired.coords), StereoStatus::Satisfied);
        assert!(repaired.unevaluable.is_empty());
    }

    #[test]
    fn nitrogen_with_a_hydrogen_ligand_remains_unevaluable() {
        let molecule = chematic_chem::add_hydrogens(&mol("[N@H]1C(F)C1Cl"));
        let report = verify_stereo(&molecule, &Coords3D::new_zeroed(molecule.atom_count()));
        let n = report
            .tetrahedral
            .iter()
            .find(|row| row.atom == AtomIdx(0))
            .unwrap();
        assert_eq!(
            n.status,
            StereoStatus::Unevaluable(StereoRejectionReason::UnsupportedCoordination)
        );
    }

    #[test]
    fn nitrogen_planarity_guard_is_scale_independent() {
        let molecule = mol("C[N@](F)Cl");
        let sqrt3 = 3.0_f64.sqrt();
        let make = |height: f64, scale: f64| Coords3D {
            points: vec![
                Point3::new(scale, 0.0, height * scale),
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(-0.5 * scale, 0.5 * sqrt3 * scale, height * scale),
                Point3::new(-0.5 * scale, -0.5 * sqrt3 * scale, height * scale),
            ],
        };
        for scale in [0.5, 1.0, 2.0] {
            let near = verify_stereo(&molecule, &make(0.01, scale)).tetrahedral[0].status;
            assert_eq!(
                near,
                StereoStatus::Unevaluable(StereoRejectionReason::DegenerateGeometry)
            );
            let puckered = verify_stereo(&molecule, &make(0.10, scale)).tetrahedral[0].status;
            assert!(matches!(
                puckered,
                StereoStatus::Satisfied | StereoStatus::Violated
            ));
        }
    }

    #[test]
    fn alternative_repair_rejects_extreme_ligand_geometry() {
        // RDKit identifies the variant-1 geometry as the wrong enantiomer,
        // although the signed ligand-volume verifier reports it as satisfied.
        let molecule = mol("O=C1OC(c2ccccc2)=N[C@]1(Cc1ccccc1)SCc1ccccc1");
        let initial = crate::generate_coords_etkdg(&molecule);
        let alternative = repair_stereo_with_variant(&molecule, &initial, 1).unwrap();
        assert_eq!(
            verify_stereo(&molecule, &alternative.coords).n_satisfied(),
            1
        );
        assert!(!satisfied_tetrahedral_geometry_is_regular(
            &molecule,
            &alternative.coords
        ));
        let screened = verify_stereo_with_geometry_screen(&molecule, &alternative.coords);
        assert_eq!(screened.distorted_tetrahedral, vec![AtomIdx(11)]);
        assert_eq!(
            screened.report.tetrahedral[0].status,
            StereoStatus::Unevaluable(StereoRejectionReason::DegenerateGeometry)
        );

        let molecule = mol("CC[C@H](NS(=O)(=O)c1ccc(C)cc1)c1n[nH]c(=S)o1");
        let initial = crate::generate_coords_etkdg(&molecule);
        let alternative = repair_stereo_with_variant(&molecule, &initial, 2).unwrap();
        assert!(satisfied_tetrahedral_geometry_is_regular(
            &molecule,
            &alternative.coords
        ));
        assert_eq!(
            verify_stereo_with_geometry_screen(&molecule, &alternative.coords)
                .report
                .tetrahedral[0]
                .status,
            StereoStatus::Satisfied
        );
        assert!(!satisfied_tetrahedral_geometry_is_regular(
            &molecule,
            &Coords3D::default()
        ));
    }

    #[test]
    fn final_reconciliation_rejects_loss_of_previously_satisfied_stereo() {
        let initial = StereoVerification {
            tetrahedral: vec![TetrahedralReport {
                atom: AtomIdx(1),
                status: StereoStatus::Satisfied,
            }],
            double_bond: vec![DoubleBondReport {
                bond: BondIdx(2),
                status: StereoStatus::Satisfied,
            }],
        };
        for status in [
            StereoStatus::Violated,
            StereoStatus::Unevaluable(StereoRejectionReason::DegenerateGeometry),
        ] {
            let final_check = StereoVerification {
                tetrahedral: vec![TetrahedralReport {
                    atom: AtomIdx(1),
                    status,
                }],
                double_bond: vec![DoubleBondReport {
                    bond: BondIdx(2),
                    status,
                }],
            };
            let mut failures = Vec::new();
            record_stereo_regressions(&initial, &final_check, &mut failures);
            assert_eq!(
                failures,
                vec![
                    (
                        StereoElement::Tetrahedral(AtomIdx(1)),
                        RepairRejectionReason::RepairCausedNewViolation
                    ),
                    (
                        StereoElement::DoubleBond(BondIdx(2)),
                        RepairRejectionReason::RepairCausedNewViolation
                    ),
                ]
            );
        }
        let mut failures = Vec::new();
        record_stereo_regressions(
            &initial,
            &StereoVerification {
                tetrahedral: vec![],
                double_bond: vec![],
            },
            &mut failures,
        );
        assert_eq!(failures.len(), 2);
        failures.clear();
        record_stereo_regressions(&initial, &initial, &mut failures);
        assert!(failures.is_empty());
        assert!(stereo_status_regressed(
            StereoStatus::Unevaluable(StereoRejectionReason::DegenerateGeometry),
            Some(StereoStatus::Violated)
        ));
        assert!(!stereo_status_regressed(
            StereoStatus::Unevaluable(StereoRejectionReason::DegenerateGeometry),
            Some(StereoStatus::Satisfied)
        ));
    }

    #[test]
    fn phosphorus_and_sulfur_stereo_matches_rdkit_and_mirrors() {
        let fixtures = [
            (include_str!("stereo_constraints_ps_oracle.json"), 17),
            (include_str!("stereo_constraints_ps_controls.json"), 20),
        ];
        for (fixture, expected) in fixtures {
            let fixture: serde_json::Value = serde_json::from_str(fixture).unwrap();
            let rows = fixture["rows"].as_array().unwrap();
            assert_eq!(rows.len(), expected);
            for row in rows {
                let molecule = chematic_chem::add_hydrogens(&mol(row["smiles"].as_str().unwrap()));
                let center = AtomIdx(row["center"].as_u64().unwrap() as u32);
                let points: Vec<[f64; 3]> = serde_json::from_value(row["coords"].clone()).unwrap();
                assert_eq!(points.len(), molecule.atom_count());
                let coords = Coords3D {
                    points: points
                        .iter()
                        .map(|&[x, y, z]| Point3::new(x, y, z))
                        .collect(),
                };
                let mirror = Coords3D {
                    points: points
                        .iter()
                        .map(|&[x, y, z]| Point3::new(-x, y, z))
                        .collect(),
                };
                let original_report = verify_stereo(&molecule, &coords);
                assert_eq!(original_report.n_violations(), 0, "{}", row["name"]);
                assert_eq!(original_report.n_unevaluable(), 0, "{}", row["name"]);
                let status = |geometry: &Coords3D| {
                    verify_stereo(&molecule, geometry)
                        .tetrahedral
                        .into_iter()
                        .find(|report| report.atom == center)
                        .unwrap()
                        .status
                };
                assert_eq!(status(&coords), StereoStatus::Satisfied, "{}", row["name"]);
                assert_eq!(status(&mirror), StereoStatus::Violated, "{}", row["name"]);
            }
        }
    }

    #[test]
    fn unverified_four_coordinate_sulfur_remains_unevaluable() {
        let molecule = chematic_chem::add_hydrogens(&mol("C[S@](=NC)(O)CC"));
        assert!(molecule.atom(AtomIdx(1)).chirality.is_tetrahedral());
        assert!(matches!(
            tetrahedral_constraint_for(&molecule, AtomIdx(1)),
            Err(StereoRejectionReason::UnsupportedCoordination)
        ));
    }

    #[test]
    fn unverified_sulfur_double_bond_pair_remains_unevaluable() {
        let molecule = chematic_chem::add_hydrogens(&mol("C[S@](=O)(=O)CC"));
        assert!(molecule.atom(AtomIdx(1)).chirality.is_tetrahedral());
        assert!(matches!(
            tetrahedral_constraint_for(&molecule, AtomIdx(1)),
            Err(StereoRejectionReason::UnsupportedCoordination)
        ));
    }

    #[test]
    fn neutral_selenium_double_bond_stereo_matches_rdkit_and_mirrors() {
        let fixture: serde_json::Value =
            serde_json::from_str(include_str!("stereo_constraints_se_neutral_oracle.json"))
                .unwrap();
        let rows = fixture["rows"].as_array().unwrap();
        assert_eq!(rows.len(), 24);
        for row in rows {
            let smiles = row["smiles"].as_str().unwrap();
            let molecule = chematic_chem::add_hydrogens(&mol(smiles));
            let points: Vec<[f64; 3]> = serde_json::from_value(row["coords"].clone()).unwrap();
            assert_eq!(points.len(), molecule.atom_count());
            let coords = Coords3D {
                points: points
                    .iter()
                    .map(|&[x, y, z]| Point3::new(x, y, z))
                    .collect(),
            };
            let mirror = Coords3D {
                points: points
                    .iter()
                    .map(|&[x, y, z]| Point3::new(-x, y, z))
                    .collect(),
            };
            let original = verify_stereo(&molecule, &coords);
            let reflected = verify_stereo(&molecule, &mirror);
            assert_eq!(original.n_declared(), 1, "{smiles}");
            assert_eq!(original.n_unevaluable(), 0, "{smiles}");
            assert_eq!(original.n_violations(), 0, "{smiles}");
            assert_eq!(reflected.n_violations(), 1, "{smiles}");
            assert_eq!(reflected.n_unevaluable(), 0, "{smiles}");
        }
    }

    #[test]
    fn neutral_selenium_repair_rechecks_declared_stereo() {
        let fixture: serde_json::Value =
            serde_json::from_str(include_str!("stereo_constraints_se_neutral_oracle.json"))
                .unwrap();
        let row = fixture["rows"].as_array().unwrap().first().unwrap();
        let molecule = chematic_chem::add_hydrogens(&mol(row["smiles"].as_str().unwrap()));
        let points: Vec<[f64; 3]> = serde_json::from_value(row["coords"].clone()).unwrap();
        let mirror = Coords3D {
            points: points
                .iter()
                .map(|&[x, y, z]| Point3::new(-x, y, z))
                .collect(),
        };
        assert_eq!(verify_stereo(&molecule, &mirror).n_violations(), 1);
        let outcome = repair_stereo(&molecule, &mirror).expect("acyclic repair should succeed");
        assert_eq!(outcome.repaired.len(), 1);
        let checked = verify_stereo(&molecule, &outcome.coords);
        assert_eq!((checked.n_violations(), checked.n_unevaluable()), (0, 0));
    }

    #[test]
    fn selenium_other_double_bond_coordination_stays_unevaluable() {
        for smiles in ["C[Se@](=C)F", "C[Se@+](=O)F", "C[Se@H](=O)F"] {
            let molecule = chematic_chem::add_hydrogens(&mol(smiles));
            assert!(
                matches!(
                    tetrahedral_constraint_for(&molecule, AtomIdx(1)),
                    Err(StereoRejectionReason::UnsupportedCoordination)
                ),
                "{smiles}"
            );
        }
        let implicit_h = mol("C[Se@H](=O)F");
        assert!(matches!(
            tetrahedral_constraint_for(&implicit_h, AtomIdx(1)),
            Err(StereoRejectionReason::UnsupportedCoordination)
        ));
    }

    #[test]
    fn sulfoxide_parity_matches_rdkit_coordinates_and_repair() {
        // RDKit 2026.09.2 ETKDG, seed 42, C[S@](=O)CC.
        let m = mol("C[S@](=O)CC");
        let opposite = mol("C[S@@](=O)CC");
        let mut coords = Coords3D::new_zeroed(m.atom_count());
        for (i, point) in [
            [2.1873, -0.2531, -0.1457],
            [0.5095, -0.9180, -0.0778],
            [0.1373, -1.6378, -1.3669],
            [-0.5588, 0.5257, 0.1932],
            [-1.5, 1.5, 0.4],
        ]
        .iter()
        .enumerate()
        {
            coords.set(AtomIdx(i as u32), Point3::new(point[0], point[1], point[2]));
        }
        assert_eq!(
            verify_stereo(&m, &coords).tetrahedral[0].status,
            StereoStatus::Satisfied
        );
        assert_eq!(
            verify_stereo(&opposite, &coords).tetrahedral[0].status,
            StereoStatus::Violated
        );
        let repaired = repair_stereo(&opposite, &coords).expect("sulfoxide repair should succeed");
        assert_eq!(
            verify_stereo(&opposite, &repaired.coords).tetrahedral[0].status,
            StereoStatus::Satisfied
        );
    }

    #[test]
    fn phosphoryl_tetrahedral_parity_matches_rdkit_coordinates() {
        // RDKit 2026.09.2 ETKDGv3, seed 42, O=[P@](F)(Cl)Br; RDKit S.
        let m = mol("O=[P@](F)(Cl)Br");
        let opposite = mol("O=[P@@](F)(Cl)Br");
        let mut coords = Coords3D::new_zeroed(m.atom_count());
        for (i, point) in [
            [-0.281553, 0.721104, 1.413827],
            [-0.039448, 0.154520, 0.041940],
            [-0.108940, 1.353457, -1.124199],
            [-1.489760, -1.310310, -0.263919],
            [1.919700, -0.918771, -0.067649],
        ]
        .iter()
        .enumerate()
        {
            coords.set(AtomIdx(i as u32), Point3::new(point[0], point[1], point[2]));
        }
        assert_eq!(
            verify_stereo(&m, &coords).tetrahedral[0].status,
            StereoStatus::Satisfied
        );
        assert_eq!(
            verify_stereo(&opposite, &coords).tetrahedral[0].status,
            StereoStatus::Violated
        );
    }

    // -------------------------------------------------------------------------
    // Sign-convention empirical verification, against an EXTERNAL oracle (RDKit),
    // not internal hand-derived math.
    // -------------------------------------------------------------------------
    //
    // An earlier version of this test suite anchored the sign convention on
    // `stereo3d.rs`'s own `signed_volume_positive_ccw` test and on hand-derived
    // "CCW/CW when viewed from n0" reasoning. Both turned out unreliable: the
    // "CCW" label in that borrowed fixture doesn't mean what it was assumed to
    // mean here (harmless in `stereo3d.rs`, where the volume sign maps straight to
    // R/S without ever naming an intermediate CCW/CW concept -- but load-bearing
    // once this module built an actual CCW/CW predicate on top of it), and hand
    // math independently re-derived the same wrong sign twice. Every fixture below
    // instead uses coordinates generated by RDKit (`AllChem.EmbedMolecule` +
    // `AllChem.MMFFOptimizeMolecule`, ETKDGv3, `randomSeed=0xF00D`) and confirmed
    // by RDKit's OWN `Chem.AssignStereochemistryFrom3D` to reproduce the declared
    // `@`/`@@` tag (or E/Z bond stereo) -- i.e. ground truth from a second,
    // independent cheminformatics engine's 3D-structure re-perception, not from
    // reasoning about this codebase's own conventions.

    /// RDKit ETKDGv3-embedded, MMFF-optimized coordinates for `[C@](Br)(Cl)(F)I`,
    /// confirmed by `Chem.AssignStereochemistryFrom3D` to reproduce the declared
    /// `@` (R) configuration.
    fn rdkit_quaternary_ccw_coords(m: &Molecule) -> Coords3D {
        let mut c = Coords3D::new_zeroed(m.atom_count());
        c.set(AtomIdx(0), Point3::new(-0.038544, 0.056669, -0.102453)); // C
        c.set(AtomIdx(1), Point3::new(-1.336020, -1.293737, 0.415705)); // Br
        c.set(AtomIdx(2), Point3::new(-0.374767, 1.560598, 0.764440)); // Cl
        c.set(AtomIdx(3), Point3::new(-0.129589, 0.278956, -1.439801)); // F
        c.set(AtomIdx(4), Point3::new(1.878920, -0.602486, 0.362108)); // I
        c
    }

    /// RDKit-confirmed coordinates for `[C@@](Br)(Cl)(F)I` (declared `@@` / S).
    fn rdkit_quaternary_cw_coords(m: &Molecule) -> Coords3D {
        let mut c = Coords3D::new_zeroed(m.atom_count());
        c.set(AtomIdx(0), Point3::new(-0.040296, 0.057521, 0.101297)); // C
        c.set(AtomIdx(1), Point3::new(-1.320960, -1.308229, -0.418469)); // Br
        c.set(AtomIdx(2), Point3::new(-0.376115, 1.549123, -0.786792)); // Cl
        c.set(AtomIdx(3), Point3::new(-0.150489, 0.294049, 1.434755)); // F
        c.set(AtomIdx(4), Point3::new(1.887860, -0.592463, -0.330791)); // I
        c
    }

    #[test]
    fn tetrahedral_matches_rdkit_quaternary_ccw() {
        let m = mol("[C@](Br)(Cl)(F)I");
        let coords = rdkit_quaternary_ccw_coords(&m);
        let report = verify_stereo(&m, &coords);
        assert_eq!(report.tetrahedral.len(), 1);
        assert_eq!(
            report.tetrahedral[0].status,
            StereoStatus::Satisfied,
            "RDKit confirmed this geometry reproduces declared `@` -- must be Satisfied"
        );
    }

    #[test]
    fn tetrahedral_matches_rdkit_quaternary_cw() {
        let m = mol("[C@@](Br)(Cl)(F)I");
        let coords = rdkit_quaternary_cw_coords(&m);
        let report = verify_stereo(&m, &coords);
        assert_eq!(
            report.tetrahedral[0].status,
            StereoStatus::Satisfied,
            "RDKit confirmed this geometry reproduces declared `@@` -- must be Satisfied"
        );
    }

    #[test]
    fn tetrahedral_rdkit_quaternary_flips_for_opposite_declared_tag() {
        // Same RDKit-confirmed-correct-for-`@` coordinates, but paired with the
        // OPPOSITE declared tag (`@@`) -> must read Violated. Proves the predicate
        // discriminates rather than always returning Satisfied.
        let m_wrong_tag = mol("[C@@](Br)(Cl)(F)I");
        let coords = rdkit_quaternary_ccw_coords(&m_wrong_tag);
        let report = verify_stereo(&m_wrong_tag, &coords);
        assert_eq!(report.tetrahedral[0].status, StereoStatus::Violated);
        assert_eq!(
            report.violations(),
            vec![StereoElement::Tetrahedral(report.tetrahedral[0].atom)]
        );
    }

    #[test]
    fn tetrahedral_swapped_rdkit_coords_violate() {
        // Swapping two substituent positions in an RDKit-confirmed-correct geometry
        // is a mechanically guaranteed sign flip (odd permutation of the signed-
        // volume arguments), independent of any CCW/CW framing -- must be Violated.
        let m = mol("[C@](Br)(Cl)(F)I");
        let mut coords = rdkit_quaternary_ccw_coords(&m);
        let p1 = coords.get(AtomIdx(1));
        let p2 = coords.get(AtomIdx(2));
        coords.set(AtomIdx(1), p2);
        coords.set(AtomIdx(2), p1);
        let report = verify_stereo(&m, &coords);
        assert_eq!(report.tetrahedral[0].status, StereoStatus::Violated);
    }

    // -------------------------------------------------------------------------
    // Implicit-H (phantom) tetrahedral verification
    // -------------------------------------------------------------------------

    #[test]
    fn implicit_h_stereocenter_evaluable_and_direction_sensitive() {
        // L-alanine: N[C@@H](C)C(=O)O -- 3 heavy neighbors + 1 implicit H at atom 1.
        // Coordinates: RDKit ETKDGv3-embedded, MMFF-optimized (all-atom, heavy atoms
        // only used below -- Coords3D is heavy-atom-only), confirmed by RDKit's own
        // `Chem.AssignStereochemistryFrom3D` to reproduce the declared `@@` (S)
        // configuration. This is the ground truth this test checks against -- not a
        // hand-derived phantom-position computation (which independently reproduced
        // the same inverted sign this module's core predicate had, see PR body).
        let m = mol("N[C@@H](C)C(=O)O");
        let idx = AtomIdx(1);
        assert_ne!(m.atom(idx).chirality, Chirality::None);
        assert_eq!(chematic_core::implicit_hcount(&m, idx), 1);

        let order = m.stereo_neighbor_order(idx).expect("stereo order recorded");
        assert_eq!(order.len(), 4);
        assert_eq!(order.iter().filter(|&&n| n == STEREO_H_SENTINEL).count(), 1);

        let mut coords = Coords3D::new_zeroed(m.atom_count());
        coords.set(AtomIdx(0), Point3::new(-1.029655, -1.350290, 0.249121)); // N
        coords.set(idx, Point3::new(-0.278484, -0.251876, -0.400037)); // C (stereocenter)
        coords.set(AtomIdx(2), Point3::new(-0.983462, 1.068581, -0.122130)); // C (methyl)
        coords.set(AtomIdx(3), Point3::new(1.164492, -0.221382, 0.114110)); // C (carboxyl)
        coords.set(AtomIdx(4), Point3::new(1.656783, -0.980050, 0.936364)); // O
        coords.set(AtomIdx(5), Point3::new(1.916290, 0.736776, -0.462302)); // O

        let report = verify_stereo(&m, &coords);
        let status = report
            .tetrahedral
            .iter()
            .find(|r| r.atom == idx)
            .unwrap()
            .status;
        assert_eq!(
            status,
            StereoStatus::Satisfied,
            "RDKit confirmed this geometry reproduces declared `@@` -- must be Satisfied, got {status:?}"
        );

        // Swapping two real substituent positions is a mechanically guaranteed sign
        // flip (odd permutation) -- must read Violated, proving the phantom-H
        // placement is actually direction-sensitive rather than degenerate/ignored.
        let mut coords2 = coords.clone();
        let p2 = coords2.get(AtomIdx(2));
        let p3 = coords2.get(AtomIdx(3));
        coords2.set(AtomIdx(2), p3);
        coords2.set(AtomIdx(3), p2);
        let report2 = verify_stereo(&m, &coords2);
        let status2 = report2
            .tetrahedral
            .iter()
            .find(|r| r.atom == idx)
            .unwrap()
            .status;
        assert_eq!(
            status2,
            StereoStatus::Violated,
            "swapping two real substituents must flip the verdict to Violated, got {status2:?}"
        );
    }

    #[test]
    fn implicit_h_stereocenter_matches_rdkit_ccw_tag() {
        // D-alanine: N[C@H](C)C(=O)O -- the `@` enantiomer of the fixture above.
        // Coordinates: RDKit-embedded/optimized, confirmed by
        // `Chem.AssignStereochemistryFrom3D` to reproduce declared `@` (R).
        let m = mol("N[C@H](C)C(=O)O");
        let idx = AtomIdx(1);
        let mut coords = Coords3D::new_zeroed(m.atom_count());
        coords.set(AtomIdx(0), Point3::new(-0.971481, -1.291400, -0.412620)); // N
        coords.set(idx, Point3::new(-0.243156, -0.218233, 0.293903)); // C (stereocenter)
        coords.set(AtomIdx(2), Point3::new(-0.879928, 1.117632, -0.065974)); // C (methyl)
        coords.set(AtomIdx(3), Point3::new(1.248347, -0.278606, -0.063537)); // C (carboxyl)
        coords.set(AtomIdx(4), Point3::new(1.861530, -1.270589, -0.432974)); // O
        coords.set(AtomIdx(5), Point3::new(1.911932, 0.873994, 0.154466)); // O

        let report = verify_stereo(&m, &coords);
        let status = report
            .tetrahedral
            .iter()
            .find(|r| r.atom == idx)
            .unwrap()
            .status;
        assert_eq!(
            status,
            StereoStatus::Satisfied,
            "RDKit confirmed this geometry reproduces declared `@` -- must be Satisfied, got {status:?}"
        );
    }

    #[test]
    fn unsupported_coordination_is_named_not_silently_dropped() {
        // Same molecule/geometry as above, but corrupt the count by using a
        // 2-heavy-neighbor atom with declared chirality is not constructible via
        // normal parsing; instead exercise the bond-order gate: an atom with a
        // double bond among its neighbors and (hypothetically) chirality set is
        // out of scope. Since real SMILES won't produce that combination easily,
        // this test instead checks the length/sentinel-count gate directly via a
        // molecule with a genuinely degenerate implicit-H count mismatch is hard to
        // construct from SMILES too -- so this test asserts the *documented*
        // behavior via the public API on a case that legitimately can't be built:
        // fewer than 4 total (heavy + implicit H) substituents.
        // `[C@H](F)Cl` has only 3 total substituents (F, Cl, + 1 H = 3, not 4).
        let m = mol("[C@H](F)Cl");
        let coords = Coords3D::new_zeroed(m.atom_count());
        let report = verify_stereo(&m, &coords);
        assert_eq!(report.tetrahedral.len(), 1);
        assert_eq!(
            report.tetrahedral[0].status,
            StereoStatus::Unevaluable(StereoRejectionReason::UnsupportedCoordination)
        );
    }

    /// Regression for the bug this PR fixes: a `SquarePlanar`-tagged center
    /// must never be coerced into a tetrahedral chiral-volume check. Before
    /// the fix, `tetrahedral_constraint_for`'s only guard was
    /// `debug_assert!(atom.chirality != Chirality::None)` -- a release-mode
    /// no-op that's also wrong even in debug, since `SquarePlanar` is also
    /// `!= None`. `requires_negative_volume: atom.chirality ==
    /// Chirality::CounterClockwise` is then always `false` for a
    /// `SquarePlanar` atom, silently treating it as a declared `@@`
    /// tetrahedral center and deciding Satisfied/Violated by
    /// `VOLUME_EPS = 1e-6` noise -- reachable via ordinary (non-dative)
    /// square-planar SMILES like `[Pt@SP1](Cl)(Cl)(N)N`, since plain SMILES
    /// bonds parse as `BondOrder::Single` and pass this function's own
    /// dative-bond exemption.
    ///
    /// Coordinates are deliberately puckered (z = +-0.05, not exactly
    /// coplanar) so `|signed_volume|` clears `VOLUME_EPS` -- with perfectly
    /// planar/zeroed coordinates the pre-fix code would degrade to
    /// `DegenerateGeometry` anyway, which would make this test pass for the
    /// wrong reason (never exercising the actual mis-coercion into a
    /// confident tetrahedral verdict).
    ///
    /// This is the full assertion chain for the bug, not just the
    /// `Unevaluable` verdict in isolation: (1) `tetrahedral_constraint_for`
    /// itself -- the exact function that had the bug -- rejects the atom as
    /// `UnsupportedCoordination`, i.e. it is not even a *candidate*
    /// tetrahedral center, not just one that later fails a geometry check;
    /// (2) `verify_stereo`'s public report reflects that same rejection,
    /// never `Satisfied`/`Violated`; (3) `chematic_chem::assign_cip` (a
    /// different crate, exercising a completely different code path)
    /// independently agrees the atom gets no CIP code at all -- the same
    /// property `chematic-chem/src/cip.rs`'s
    /// `square_planar_center_never_gets_a_bogus_tetrahedral_cip_code` and
    /// `chematic-cip/src/tests.rs`'s
    /// `square_planar_center_is_skipped_not_assigned_a_bogus_cip_code`
    /// already prove independently for the CIP layer specifically -- this
    /// test cross-checks the same invariant from the 3D-stereo-verification
    /// side; (4) the atom's stored `Chirality::SquarePlanar` value is
    /// unchanged after all of the above -- true by construction, not just
    /// by observation: `verify_stereo`, `repair_stereo`, and `assign_cip`
    /// all take `mol: &Molecule` (an immutable reference), so none of them
    /// can mutate `Chirality` even in principle: the borrow checker rules
    /// it out at compile time, this assertion just makes that guarantee
    /// visible in the test.
    #[test]
    fn square_planar_center_is_never_coerced_into_a_tetrahedral_chiral_volume_check() {
        let m = mol("[Pt@SP1](Cl)(Cl)(N)N");
        let pt = (0..m.atom_count())
            .map(|i| AtomIdx(i as u32))
            .find(|&i| m.atom(i).element == chematic_core::Element::PT)
            .expect("fixture has a Pt atom");
        let original_chirality = m.atom(pt).chirality;
        assert!(
            matches!(original_chirality, Chirality::SquarePlanar(_)),
            "fixture must actually carry a SquarePlanar tag"
        );

        // (1) Not even a tetrahedral *candidate* -- the exact function this
        // PR's guard was added to.
        assert_eq!(
            tetrahedral_constraint_for(&m, pt),
            Err(StereoRejectionReason::UnsupportedCoordination),
            "a square-planar center must be rejected as a tetrahedral candidate outright"
        );

        let mut coords = Coords3D::new_zeroed(m.atom_count());
        coords.set(pt, Point3::new(0.0, 0.0, 0.0));
        let order = m
            .stereo_neighbor_order(pt)
            .expect("square-planar center has a recorded neighbor order")
            .to_vec();
        // Deliberately asymmetric z-offsets (not a +/- mirror pattern) so
        // the resulting signed volume can't accidentally cancel to exactly
        // zero by symmetry -- verified directly below via the module's own
        // `signed_volume`/`tetrahedral_positions`, not just assumed.
        let puckered = [
            Point3::new(1.0, 0.0, 0.05),
            Point3::new(-1.0, 0.0, -0.03),
            Point3::new(0.0, 1.0, 0.07),
            Point3::new(0.0, -1.0, -0.02),
        ];
        for (&nb, &p) in order.iter().zip(puckered.iter()) {
            coords.set(AtomIdx(nb), p);
        }

        // Confirm this geometry is genuinely non-degenerate for a
        // tetrahedral-style volume check -- i.e. the pre-fix code, absent
        // this PR's guard, would have reached a confident Satisfied/Violated
        // verdict here, not fallen through to `DegenerateGeometry` for an
        // unrelated reason. This is what makes the assertion below a real
        // test of the guard, not a test of degenerate-geometry handling.
        let order_arr: [u32; 4] = order.clone().try_into().unwrap();
        let positions = tetrahedral_positions(&coords, pt, &order_arr).unwrap();
        let volume = signed_volume(positions[1], positions[2], positions[3], positions[0]);
        assert!(
            volume.abs() > VOLUME_EPS,
            "fixture must be non-degenerate (|volume|={} must exceed VOLUME_EPS={VOLUME_EPS}) \
             for this to be a real test of the coercion guard",
            volume.abs()
        );

        // (2) `verify_stereo`'s public report agrees.
        let report = verify_stereo(&m, &coords);
        let status = report
            .tetrahedral
            .iter()
            .find(|r| r.atom == pt)
            .expect("Pt center must still appear in the report")
            .status;
        assert_eq!(
            status,
            StereoStatus::Unevaluable(StereoRejectionReason::UnsupportedCoordination),
            "a square-planar center must never be evaluated as tetrahedral, got {status:?}"
        );
        assert!(!status.is_satisfied() && !status.is_violated());

        // (3) An independent crate/code path (chematic-chem's CIP engine,
        // not this module) agrees: no CIP code at all for this atom. Same
        // property `chematic-chem/src/cip.rs`'s
        // `square_planar_center_never_gets_a_bogus_tetrahedral_cip_code`
        // proves for the CIP layer in isolation; asserted again here so the
        // 3D-stereo-verification side and the CIP side are checked against
        // each other in one place, not just independently.
        assert_eq!(
            chematic_chem::assign_cip(&m).get(pt),
            None,
            "a square-planar center must never receive a tetrahedral CIP code"
        );

        // (4) The stored `Chirality` is byte-for-byte unchanged. Every
        // function called above takes `&Molecule`, so this is guaranteed by
        // the borrow checker, not just by these functions' current
        // implementations -- this assertion exists to make that guarantee
        // visible and regression-checked, not because it was ever in doubt.
        assert_eq!(
            m.atom(pt).chirality,
            original_chirality,
            "a square-planar center's declared Chirality must never be mutated by verification"
        );
    }

    // -------------------------------------------------------------------------
    // Degenerate geometry
    // -------------------------------------------------------------------------

    #[test]
    fn coplanar_neighbors_is_degenerate_not_silently_satisfied() {
        let m = mol("[C@](Br)(Cl)(F)I");
        let order = m.stereo_neighbor_order(AtomIdx(0)).unwrap();
        let mut coords = Coords3D::new_zeroed(m.atom_count());
        coords.set(AtomIdx(0), Point3::new(0.0, 0.0, 0.0));
        // All 4 substituents coplanar (z=0) -> degenerate signed volume.
        coords.set(AtomIdx(order[0]), Point3::new(1.0, 0.0, 0.0));
        coords.set(AtomIdx(order[1]), Point3::new(-1.0, 0.0, 0.0));
        coords.set(AtomIdx(order[2]), Point3::new(0.0, 1.0, 0.0));
        coords.set(AtomIdx(order[3]), Point3::new(0.0, -1.0, 0.0));

        let report = verify_stereo(&m, &coords);
        assert_eq!(
            report.tetrahedral[0].status,
            StereoStatus::Unevaluable(StereoRejectionReason::DegenerateGeometry)
        );
    }

    // -------------------------------------------------------------------------
    // E/Z verification
    // -------------------------------------------------------------------------

    fn trans_but2ene_coords(m: &Molecule) -> Coords3D {
        // C/C=C/C: atom0=C(methyl), atom1=C(alkene), atom2=C(alkene), atom3=C(methyl).
        let mut c = Coords3D::new_zeroed(m.atom_count());
        c.set(AtomIdx(0), Point3::new(-1.5, 0.5, 0.0));
        c.set(AtomIdx(1), Point3::new(-0.67, 0.0, 0.0));
        c.set(AtomIdx(2), Point3::new(0.67, 0.0, 0.0));
        c.set(AtomIdx(3), Point3::new(1.5, -0.5, 0.0)); // opposite side -> trans/E
        c
    }

    fn cis_but2ene_coords(m: &Molecule) -> Coords3D {
        let mut c = Coords3D::new_zeroed(m.atom_count());
        c.set(AtomIdx(0), Point3::new(-1.5, 0.5, 0.0));
        c.set(AtomIdx(1), Point3::new(-0.67, 0.0, 0.0));
        c.set(AtomIdx(2), Point3::new(0.67, 0.0, 0.0));
        c.set(AtomIdx(3), Point3::new(1.5, 0.5, 0.0)); // same side -> cis/Z
        c
    }

    #[test]
    fn ez_near_linear_substituents_are_unevaluable_at_either_end() {
        let m = mol("C/C=C/C");
        for scale in [0.1, 1.0, 10.0] {
            for atom in [0, 3] {
                let mut c = Coords3D::new_zeroed(m.atom_count());
                c.set(AtomIdx(0), Point3::new(-scale, 0.5 * scale, 0.0));
                c.set(AtomIdx(1), Point3::new(0.0, 0.0, 0.0));
                c.set(AtomIdx(2), Point3::new(scale, 0.0, 0.0));
                c.set(AtomIdx(3), Point3::new(2.0 * scale, -0.5 * scale, 0.0));
                let x = if atom == 0 { -scale } else { 2.0 * scale };
                c.set(AtomIdx(atom), Point3::new(x, 0.01 * scale, 0.0));
                let report = verify_stereo(&m, &c);
                assert_eq!(
                    report.double_bond[0].status,
                    StereoStatus::Unevaluable(StereoRejectionReason::DegenerateGeometry)
                );
                assert!(debug_double_bond(&m, &c, report.double_bond[0].bond).is_none());
            }
        }
    }

    #[test]
    fn ez_keeps_marked_substituent_when_other_arm_is_not_near_axis() {
        let m = chematic_chem::add_hydrogens(&mol("F/C=C/F"));
        let h = m
            .neighbors(AtomIdx(1))
            .map(|(neighbor, _)| neighbor)
            .find(|&neighbor| m.atom(neighbor).element.atomic_number() == 1)
            .unwrap();
        let mut c = Coords3D::new_zeroed(m.atom_count());
        c.set(AtomIdx(0), Point3::new(-1.0, 0.01, 0.0));
        c.set(AtomIdx(1), Point3::new(0.0, 0.0, 0.0));
        c.set(AtomIdx(2), Point3::new(1.0, 0.0, 0.0));
        c.set(AtomIdx(3), Point3::new(2.0, -1.0, 0.0));
        c.set(h, Point3::new(0.0, -1.0, 0.0));
        let report = verify_stereo(&m, &c);
        assert_eq!(report.double_bond[0].status, StereoStatus::Satisfied);
        let debug = debug_double_bond(&m, &c, report.double_bond[0].bond).unwrap();
        assert_eq!(debug.sub1, AtomIdx(0));
        assert_eq!(debug.status, StereoStatus::Satisfied);
    }

    #[test]
    fn ez_declared_e_matches_trans_geometry() {
        let m = mol("C/C=C/C"); // but2ene_E
        let coords = trans_but2ene_coords(&m);
        let report = verify_stereo(&m, &coords);
        assert_eq!(report.double_bond.len(), 1);
        assert_eq!(report.double_bond[0].status, StereoStatus::Satisfied);
        assert!(report.violations().is_empty());
    }

    #[test]
    fn ez_declared_e_violated_by_cis_geometry() {
        let m = mol("C/C=C/C"); // but2ene_E, declared trans
        let coords = cis_but2ene_coords(&m); // but built cis
        let report = verify_stereo(&m, &coords);
        assert_eq!(report.double_bond[0].status, StereoStatus::Violated);
        assert_eq!(
            report.violations(),
            vec![StereoElement::DoubleBond(report.double_bond[0].bond)]
        );
    }

    #[test]
    fn ez_matches_rdkit_e_and_z() {
        // Independent check against RDKit (ETKDGv3-embedded, MMFF-optimized,
        // confirmed by `Chem.AssignStereochemistryFrom3D` to reproduce the declared
        // E/Z bond stereo) -- not just the hand-built dihedral fixtures above.
        let m_e = mol("C/C=C/C");
        let mut c_e = Coords3D::new_zeroed(m_e.atom_count());
        c_e.set(AtomIdx(0), Point3::new(1.949328, 0.033766, 0.369285));
        c_e.set(AtomIdx(1), Point3::new(0.529189, -0.230326, 0.751313));
        c_e.set(AtomIdx(2), Point3::new(-0.529189, 0.230328, 0.067504));
        c_e.set(AtomIdx(3), Point3::new(-1.949328, -0.033765, 0.449532));
        assert_eq!(
            verify_stereo(&m_e, &c_e).double_bond[0].status,
            StereoStatus::Satisfied,
            "RDKit confirmed this geometry reproduces declared E"
        );

        let m_z = mol(r"C/C=C\C");
        let mut c_z = Coords3D::new_zeroed(m_z.atom_count());
        c_z.set(AtomIdx(0), Point3::new(1.550829, 0.471766, 0.248193));
        c_z.set(AtomIdx(1), Point3::new(0.731718, -0.628075, -0.345406));
        c_z.set(AtomIdx(2), Point3::new(-0.606159, -0.726762, -0.391896));
        c_z.set(AtomIdx(3), Point3::new(-1.616617, 0.238123, 0.138127));
        assert_eq!(
            verify_stereo(&m_z, &c_z).double_bond[0].status,
            StereoStatus::Satisfied,
            "RDKit confirmed this geometry reproduces declared Z"
        );

        // Cross-wiring (Z-declared molecule + E-shaped geometry) must violate.
        let mut c_wrong = Coords3D::new_zeroed(m_z.atom_count());
        c_wrong.set(AtomIdx(0), Point3::new(1.949328, 0.033766, 0.369285));
        c_wrong.set(AtomIdx(1), Point3::new(0.529189, -0.230326, 0.751313));
        c_wrong.set(AtomIdx(2), Point3::new(-0.529189, 0.230328, 0.067504));
        c_wrong.set(AtomIdx(3), Point3::new(-1.949328, -0.033765, 0.449532));
        assert_eq!(
            verify_stereo(&m_z, &c_wrong).double_bond[0].status,
            StereoStatus::Violated
        );
    }

    #[test]
    fn ez_declared_z_matches_cis_geometry() {
        let m = mol(r"C/C=C\C"); // but2ene_Z
        let coords = cis_but2ene_coords(&m);
        let report = verify_stereo(&m, &coords);
        assert_eq!(report.double_bond[0].status, StereoStatus::Satisfied);
    }

    #[test]
    fn ez_declared_z_violated_by_trans_geometry() {
        let m = mol(r"C/C=C\C"); // but2ene_Z, declared cis
        let coords = trans_but2ene_coords(&m);
        let report = verify_stereo(&m, &coords);
        assert_eq!(report.double_bond[0].status, StereoStatus::Violated);
    }

    #[test]
    fn no_declared_ez_is_not_reported_at_all() {
        let m = mol("CC=CC"); // plain 2-butene, no direction markers
        let coords = trans_but2ene_coords(&m);
        let report = verify_stereo(&m, &coords);
        assert!(report.double_bond.is_empty());
    }

    #[test]
    fn carbonyl_adjacent_to_marked_alkene_is_not_spuriously_reported() {
        // Regression test for a real bug found via examples/stereo_constraints_gap_check.rs:
        // the carbonyl C=O in `OC(=O)/C=C/c1ccccc1` (cinnamic acid) was being
        // misreported as "has declared E/Z" because its carbon is directly bonded to
        // the alkene carbon carrying that alkene's OWN `/` marker -- a cross-
        // contamination between two adjacent double bonds sharing a connector bond.
        // The carbonyl (terminal on the =O end) must not appear in the report at
        // all, and the real alkene bond must still be correctly evaluated.
        let m = mol(r"OC(=O)/C=C/c1ccccc1");
        let mut coords = Coords3D::new_zeroed(m.atom_count());
        coords.set(AtomIdx(1), Point3::new(-1.5, 0.5, 0.0));
        coords.set(AtomIdx(3), Point3::new(-0.67, 0.0, 0.0));
        coords.set(AtomIdx(4), Point3::new(0.67, 0.0, 0.0));
        coords.set(AtomIdx(5), Point3::new(1.5, -0.5, 0.0)); // trans -> declared E, matches

        let report = verify_stereo(&m, &coords);
        assert_eq!(
            report.double_bond.len(),
            1,
            "only the real alkene bond should be reported, not the adjacent carbonyl: {:?}",
            report.double_bond
        );
        assert_eq!(report.double_bond[0].status, StereoStatus::Satisfied);
    }

    // -------------------------------------------------------------------------
    // Repair: tetrahedral
    // -------------------------------------------------------------------------

    #[test]
    fn repair_tetrahedral_fixes_violation_without_moving_other_atoms() {
        let m = mol("[C@](Br)(Cl)(F)I");
        // Swap two substituents in the RDKit-confirmed-correct geometry -> a
        // mechanically guaranteed sign flip (odd permutation), i.e. a genuine
        // violation to repair.
        let mut coords = rdkit_quaternary_ccw_coords(&m);
        let p1 = coords.get(AtomIdx(1));
        let p2 = coords.get(AtomIdx(2));
        coords.set(AtomIdx(1), p2);
        coords.set(AtomIdx(2), p1);

        let before = verify_stereo(&m, &coords);
        assert_eq!(before.tetrahedral[0].status, StereoStatus::Violated);

        let outcome = repair_stereo(&m, &coords).expect("repair should succeed");
        assert_eq!(outcome.repaired.len(), 1);

        let after = verify_stereo(&m, &outcome.coords);
        assert_eq!(after.tetrahedral[0].status, StereoStatus::Satisfied);

        // Exactly one atom should have moved (a quaternary center's substituent has
        // no further subtree), and the center itself must not have moved.
        assert_eq!(outcome.repaired[0].atoms_moved, 1);
        assert_eq!(outcome.coords.get(AtomIdx(0)), coords.get(AtomIdx(0)));
    }

    #[test]
    fn repair_preserves_bond_length_to_center() {
        let m = mol("[C@](Br)(Cl)(F)I");
        let mut coords = rdkit_quaternary_ccw_coords(&m);
        let p1 = coords.get(AtomIdx(1));
        let p2 = coords.get(AtomIdx(2));
        coords.set(AtomIdx(1), p2);
        coords.set(AtomIdx(2), p1);
        assert_eq!(
            verify_stereo(&m, &coords).tetrahedral[0].status,
            StereoStatus::Violated,
            "this test exercises the actual-repair path, not the no-op path"
        );

        let order = m.stereo_neighbor_order(AtomIdx(0)).unwrap().to_vec();
        let before_lengths: Vec<f64> = order
            .iter()
            .map(|&n| coords.get(AtomIdx(0)).distance(&coords.get(AtomIdx(n))))
            .collect();

        let outcome = repair_stereo(&m, &coords).expect("repair should succeed");
        let after_lengths: Vec<f64> = order
            .iter()
            .map(|&n| {
                outcome
                    .coords
                    .get(AtomIdx(0))
                    .distance(&outcome.coords.get(AtomIdx(n)))
            })
            .collect();

        for (b, a) in before_lengths.iter().zip(after_lengths.iter()) {
            assert!(
                (b - a).abs() < 1e-9,
                "bond length to center must be preserved: {b} vs {a}"
            );
        }
    }

    #[test]
    fn repair_is_noop_success_when_already_satisfied() {
        let m = mol("[C@](Br)(Cl)(F)I");
        let coords = rdkit_quaternary_ccw_coords(&m); // RDKit-confirmed already correct
        assert_eq!(
            verify_stereo(&m, &coords).tetrahedral[0].status,
            StereoStatus::Satisfied
        );

        let outcome = repair_stereo(&m, &coords).expect("already satisfied -> ok");
        assert!(outcome.repaired.is_empty());
        for i in 0..m.atom_count() {
            assert_eq!(
                outcome.coords.get(AtomIdx(i as u32)),
                coords.get(AtomIdx(i as u32))
            );
        }
    }

    // -------------------------------------------------------------------------
    // Repair: E/Z
    // -------------------------------------------------------------------------

    #[test]
    fn repair_ez_fixes_violation() {
        let m = mol("C/C=C/C"); // declared E (trans)
        let coords = cis_but2ene_coords(&m); // built cis -> violated

        let before = verify_stereo(&m, &coords);
        assert_eq!(before.double_bond[0].status, StereoStatus::Violated);

        let outcome = repair_stereo(&m, &coords).expect("repair should succeed");
        let after = verify_stereo(&m, &outcome.coords);
        assert_eq!(after.double_bond[0].status, StereoStatus::Satisfied);
    }

    #[test]
    fn repair_ez_preserves_bond_lengths_within_rotated_group() {
        let m = mol("C/C=C/C");
        let coords = cis_but2ene_coords(&m);
        let before_len = coords.get(AtomIdx(2)).distance(&coords.get(AtomIdx(3)));

        let outcome = repair_stereo(&m, &coords).expect("repair should succeed");
        let after_len = outcome
            .coords
            .get(AtomIdx(2))
            .distance(&outcome.coords.get(AtomIdx(3)));
        assert!((before_len - after_len).abs() < 1e-9);
    }

    // -------------------------------------------------------------------------
    // Ring-bridge safety: a ring-fused stereocenter with no safe exocyclic
    // substituent should fail closed, not corrupt the ring.
    // -------------------------------------------------------------------------

    #[test]
    fn bridge_component_rejects_ring_closing_path() {
        // A 4-membered ring where every neighbor of atom 0 eventually loops back:
        // bridge_component from one ring neighbor, forbidding the other, must
        // detect the loop and return None.
        let m = mol("C1CCC1");
        // atom0's neighbors are atom1 and atom3 (ring). BFS from atom1, blocked=atom0,
        // forbidden=[atom3] must reach atom3 via atom1->atom2->atom3.
        let result = bridge_component(&m, &[AtomIdx(1)], AtomIdx(0), &[AtomIdx(3)]);
        assert!(
            result.is_none(),
            "ring-closing path must be detected, not treated as a bridge"
        );
    }

    #[test]
    fn bridge_component_accepts_genuine_branch() {
        // Butane: atom0-atom1-atom2-atom3, no ring. BFS from atom0 (blocked=atom1,
        // forbidden=[]) must succeed trivially (atom0 is a genuine leaf branch).
        let m = mol("CCCC");
        let result = bridge_component(&m, &[AtomIdx(0)], AtomIdx(1), &[]);
        assert!(result.is_some());
        assert_eq!(
            result.unwrap(),
            [AtomIdx(0)].into_iter().collect::<HashSet<_>>()
        );
    }

    // -------------------------------------------------------------------------
    // build_stereo_constraints: drift guards against verify_stereo /
    // RDKit-confirmed geometry -- the constraint set and the verifier must never
    // disagree about what's declared, checked directly rather than assumed from
    // both calling the same extraction functions.
    // -------------------------------------------------------------------------

    #[test]
    fn constraint_set_tetrahedral_quaternary_ccw_matches_rdkit_geometry() {
        let m = mol("[C@](Br)(Cl)(F)I");
        let coords = rdkit_quaternary_ccw_coords(&m);
        let set = build_stereo_constraints(&m);
        assert_eq!(set.tetrahedral.len(), 1);
        assert!(set.double_bond.is_empty());
        assert!(set.unsupported.is_empty());
        let c = &set.tetrahedral[0];
        assert_eq!(c.atom, AtomIdx(0));

        // Independently recompute the actual sign from the RDKit-confirmed
        // geometry (not just trusting verify_stereo's verdict) and check it
        // agrees with what the constraint requires.
        let positions = tetrahedral_positions(&coords, c.atom, &c.order).unwrap();
        let volume = signed_volume(positions[1], positions[2], positions[3], positions[0]);
        assert!(volume < 0.0, "RDKit-confirmed @ geometry must be negative");
        assert!(
            c.requires_negative_volume,
            "constraint for declared @ must require negative volume"
        );
        assert_eq!(
            verify_stereo(&m, &coords).tetrahedral[0].status,
            StereoStatus::Satisfied
        );
    }

    #[test]
    fn constraint_set_tetrahedral_quaternary_cw_matches_rdkit_geometry() {
        let m = mol("[C@@](Br)(Cl)(F)I");
        let coords = rdkit_quaternary_cw_coords(&m);
        let set = build_stereo_constraints(&m);
        let c = &set.tetrahedral[0];

        let positions = tetrahedral_positions(&coords, c.atom, &c.order).unwrap();
        let volume = signed_volume(positions[1], positions[2], positions[3], positions[0]);
        assert!(volume > 0.0, "RDKit-confirmed @@ geometry must be positive");
        assert!(
            !c.requires_negative_volume,
            "constraint for declared @@ must require positive (not negative) volume"
        );
        assert_eq!(
            verify_stereo(&m, &coords).tetrahedral[0].status,
            StereoStatus::Satisfied
        );
    }

    #[test]
    fn constraint_set_implicit_h_stereocenter_matches_rdkit_geometry() {
        // L-alanine: N[C@@H](C)C(=O)O -- exercises the STEREO_H_SENTINEL slot.
        let m = mol("N[C@@H](C)C(=O)O");
        let idx = AtomIdx(1);
        let mut coords = Coords3D::new_zeroed(m.atom_count());
        coords.set(AtomIdx(0), Point3::new(-1.029655, -1.350290, 0.249121));
        coords.set(idx, Point3::new(-0.278484, -0.251876, -0.400037));
        coords.set(AtomIdx(2), Point3::new(-0.983462, 1.068581, -0.122130));
        coords.set(AtomIdx(3), Point3::new(1.164492, -0.221382, 0.114110));
        coords.set(AtomIdx(4), Point3::new(1.656783, -0.980050, 0.936364));
        coords.set(AtomIdx(5), Point3::new(1.916290, 0.736776, -0.462302));

        let set = build_stereo_constraints(&m);
        let c = set
            .tetrahedral
            .iter()
            .find(|c| c.atom == idx)
            .expect("declared stereocenter must appear in the constraint set");
        assert!(
            c.order.contains(&STEREO_H_SENTINEL),
            "implicit-H stereocenter's constraint order must carry the sentinel"
        );

        let positions = tetrahedral_positions(&coords, c.atom, &c.order).unwrap();
        let volume = signed_volume(positions[1], positions[2], positions[3], positions[0]);
        let actual_negative = volume < 0.0;
        assert_eq!(
            actual_negative, c.requires_negative_volume,
            "constraint sign must agree with the RDKit-confirmed-Satisfied geometry"
        );
        assert_eq!(
            verify_stereo(&m, &coords)
                .tetrahedral
                .iter()
                .find(|r| r.atom == idx)
                .unwrap()
                .status,
            StereoStatus::Satisfied
        );
    }

    #[test]
    fn constraint_set_ez_e_and_z_match_rdkit_geometry() {
        let m_e = mol("C/C=C/C");
        let mut c_e = Coords3D::new_zeroed(m_e.atom_count());
        c_e.set(AtomIdx(0), Point3::new(1.949328, 0.033766, 0.369285));
        c_e.set(AtomIdx(1), Point3::new(0.529189, -0.230326, 0.751313));
        c_e.set(AtomIdx(2), Point3::new(-0.529189, 0.230328, 0.067504));
        c_e.set(AtomIdx(3), Point3::new(-1.949328, -0.033765, 0.449532));

        let set_e = build_stereo_constraints(&m_e);
        assert_eq!(set_e.double_bond.len(), 1);
        let ce = &set_e.double_bond[0];
        let angle = crate::stereo3d::dihedral(
            c_e.get(ce.end1),
            c_e.get(ce.end2),
            c_e.get(ce.sub1),
            c_e.get(ce.sub2),
        )
        .unwrap();
        let actual_same_side = angle.abs() < std::f64::consts::FRAC_PI_2;
        assert_eq!(
            actual_same_side, ce.same_side,
            "constraint's same_side must agree with the RDKit-confirmed-E geometry"
        );
        assert_eq!(
            verify_stereo(&m_e, &c_e).double_bond[0].status,
            StereoStatus::Satisfied
        );

        let m_z = mol(r"C/C=C\C");
        let mut c_z = Coords3D::new_zeroed(m_z.atom_count());
        c_z.set(AtomIdx(0), Point3::new(1.550829, 0.471766, 0.248193));
        c_z.set(AtomIdx(1), Point3::new(0.731718, -0.628075, -0.345406));
        c_z.set(AtomIdx(2), Point3::new(-0.606159, -0.726762, -0.391896));
        c_z.set(AtomIdx(3), Point3::new(-1.616617, 0.238123, 0.138127));

        let set_z = build_stereo_constraints(&m_z);
        let cz = &set_z.double_bond[0];
        let angle_z = crate::stereo3d::dihedral(
            c_z.get(cz.end1),
            c_z.get(cz.end2),
            c_z.get(cz.sub1),
            c_z.get(cz.sub2),
        )
        .unwrap();
        let actual_same_side_z = angle_z.abs() < std::f64::consts::FRAC_PI_2;
        assert_eq!(
            actual_same_side_z, cz.same_side,
            "constraint's same_side must agree with the RDKit-confirmed-Z geometry"
        );
        // E and Z constraints for the two enantiomeric-direction molecules must
        // disagree with each other -- proves same_side is discriminating, not a
        // constant.
        assert_ne!(ce.same_side, cz.same_side);
    }

    #[test]
    fn constraint_set_ordering_regression_carbonyl_adjacent_to_marked_alkene() {
        // Same molecule as the verify_stereo regression test above
        // (`carbonyl_adjacent_to_marked_alkene_is_not_spuriously_reported`): the
        // carbonyl C=O in cinnamic acid must produce NEITHER a constraint NOR an
        // `unsupported` entry -- it must not appear in the set at all, preserving
        // the same has_real_substituent-before-marker-scan check order that fix
        // depends on.
        let m = mol(r"OC(=O)/C=C/c1ccccc1");
        let set = build_stereo_constraints(&m);
        assert_eq!(
            set.double_bond.len(),
            1,
            "only the real alkene should produce a constraint: {:?}",
            set.double_bond
        );
        assert!(
            set.unsupported.is_empty(),
            "the carbonyl must not appear even as unsupported: {:?}",
            set.unsupported
        );
    }

    #[test]
    fn constraint_set_unsupported_tetrahedral_is_named_not_dropped() {
        // Same fixture as `unsupported_coordination_is_named_not_silently_dropped`:
        // `[C@H](F)Cl` has only 3 total substituents (F, Cl, + 1 H = 3, not 4).
        let m = mol("[C@H](F)Cl");
        let set = build_stereo_constraints(&m);
        assert!(set.tetrahedral.is_empty());
        assert_eq!(set.n_constraints(), 0);
        assert_eq!(
            set.unsupported,
            vec![(
                StereoElement::Tetrahedral(AtomIdx(0)),
                StereoRejectionReason::UnsupportedCoordination
            )]
        );
    }

    #[test]
    fn constraint_set_cumulated_diene_is_named_not_dropped() {
        // C/C=C=C/C: a substituted buta-1,2-diene (cumulated double bonds sharing
        // atom 2). Both double bonds carry direction markers and real substituents,
        // but neither is a simple isolated alkene -- must be reported as
        // TerminalOrCumulatedAlkene for both, not silently skipped and not treated
        // as a plain E/Z constraint (verified empirically against this exact
        // fixture before writing this assertion, not assumed).
        let m = mol("C/C=C=C/C");
        let set = build_stereo_constraints(&m);
        assert!(set.double_bond.is_empty());
        assert_eq!(set.unsupported.len(), 2);
        for (_, reason) in &set.unsupported {
            assert_eq!(*reason, StereoRejectionReason::TerminalOrCumulatedAlkene);
        }
    }

    #[test]
    fn constraint_set_ambiguous_direction_is_named_not_dropped() {
        // Only one alkene terminus carries a `/` marker; the other has two plain
        // substituents with no direction marker at all -- AmbiguousDirection, not
        // silently skipped (skipping is reserved for "no marker anywhere").
        let m = mol("C/C=C(C)C");
        let set = build_stereo_constraints(&m);
        assert!(set.double_bond.is_empty());
        assert_eq!(set.unsupported.len(), 1);
        assert_eq!(
            set.unsupported[0].1,
            StereoRejectionReason::AmbiguousDirection
        );
    }

    #[test]
    fn constraint_set_terminal_hydrogens_and_isotopes_match_rdkit() {
        // RDKit 2026.09.2 reports only the second double bond as E here. The
        // terminal CH2 must remain unspecified after explicit H expansion.
        let m = chematic_chem::add_hydrogens(&mol("C=C/C=C/C"));
        let set = build_stereo_constraints(&m);
        assert_eq!(set.double_bond.len(), 1);
        assert_eq!(set.double_bond[0].bond, BondIdx(2));
        assert!(set.unsupported.is_empty(), "{:?}", set.unsupported);

        // RDKit recognizes E/Z when H and 2H differ, and also distinguishes
        // an unspecified H from explicitly labelled 1H.
        for smiles in [
            r"[2H]/C([H])=C(/F)Cl",
            r"[2H]/C([H])=C(\F)Cl",
            r"[1H]/C([H])=C(/F)Cl",
        ] {
            let m = chematic_chem::add_hydrogens(&mol(smiles));
            let set = build_stereo_constraints(&m);
            assert_eq!(set.double_bond.len(), 1, "{smiles}: {set:?}");
            assert!(set.unsupported.is_empty(), "{smiles}: {set:?}");
        }
    }

    #[test]
    fn constraint_set_adjacent_marked_alkenes_match_rdkit() {
        // In each exposed COD development example, RDKit 2026.09.2 reports
        // one specified alkene. A marker on that bond is also adjacent to an
        // unspecified double bond and must not make the latter unsupported.
        for smiles in [
            "COc1ccccc1N/C=C1/C=CC=C(O)C1=O",
            "O=C1C=CC(Br)=C/C1=C/Nc1ccccc1O",
        ] {
            let m = chematic_chem::add_hydrogens(&mol(smiles));
            let set = build_stereo_constraints(&m);
            assert_eq!(set.double_bond.len(), 1, "{smiles}: {set:?}");
            assert!(set.unsupported.is_empty(), "{smiles}: {set:?}");
        }
    }

    #[test]
    fn constraint_set_cod_adjacent_marker_development_corpus() {
        let fixture: serde_json::Value = serde_json::from_str(include_str!(
            "../tests/fixtures/cod-adjacent-stereo-development.json"
        ))
        .unwrap();
        assert_eq!(fixture["rdkit_version"], "2026.09.2");
        let records = fixture["records"].as_array().unwrap();
        assert_eq!(records.len(), 12);
        for record in records {
            let smiles = record["smiles"].as_str().unwrap();
            let name = record["name"].as_str().unwrap();
            let expected = record["specified_ez"].as_u64().unwrap() as usize;
            let m = chematic_chem::add_hydrogens(&mol(smiles));
            let set = build_stereo_constraints(&m);
            assert_eq!(set.double_bond.len(), expected, "{name}: {set:?}");
            assert!(set.unsupported.is_empty(), "{name}: {set:?}");
        }
    }

    #[test]
    fn constraint_set_no_declared_stereo_is_empty_not_unsupported() {
        // Plain, fully unmarked molecule: must produce an empty set outright, not
        // a set full of `unsupported` entries -- "not declared" and "declared but
        // unsupported" must stay distinguishable everywhere in this module.
        let m = mol("CCCC");
        let set = build_stereo_constraints(&m);
        assert_eq!(set.n_constraints(), 0);
        assert!(set.unsupported.is_empty());
    }

    #[test]
    fn constraint_set_is_pure_function_of_molecule_no_coords_needed() {
        // Sanity check on the design itself: the same molecule always yields the
        // same constraint set regardless of how many times it's called -- there is
        // no hidden coordinate/geometry dependency anywhere in this code path.
        let m = mol("N[C@@H](C)C(=O)O");
        let set1 = build_stereo_constraints(&m);
        let set2 = build_stereo_constraints(&m);
        assert_eq!(set1.tetrahedral, set2.tetrahedral);
        assert_eq!(set1.double_bond, set2.double_bond);
        assert_eq!(set1.unsupported, set2.unsupported);
    }

    #[test]
    fn regular_tetrahedron_screen_rejects_degenerate_or_distorted_centres() {
        let points = |xyz: &[[f64; 3]]| Coords3D {
            points: xyz.iter().map(|&[x, y, z]| Point3::new(x, y, z)).collect(),
        };
        let s = 1.0 / 3.0_f64.sqrt();
        let tetrahedral = [[s, s, s], [s, -s, -s], [-s, s, -s], [-s, -s, s]];
        let halogens = mol("F[C@](Cl)(Br)I");
        let regular = points(&[
            tetrahedral[0],
            [0.0, 0.0, 0.0],
            tetrahedral[1],
            tetrahedral[2],
            tetrahedral[3],
        ]);
        assert!(tetrahedral_geometry_is_regular(
            &halogens,
            &regular,
            AtomIdx(1)
        ));
        // Not a stereocentre.
        assert!(!tetrahedral_geometry_is_regular(
            &halogens,
            &regular,
            AtomIdx(0)
        ));
        // A ligand on the centre, and a flattened (near-planar) centre.
        let mut collapsed = regular.clone();
        collapsed.points[0] = Point3::new(0.0, 0.0, 0.0);
        assert!(!tetrahedral_geometry_is_regular(
            &halogens,
            &collapsed,
            AtomIdx(1)
        ));
        let flat = points(&[
            [1.0, 0.0, 0.05],
            [0.0, 0.0, 0.0],
            [-0.5, 0.87, -0.05],
            [-0.5, -0.87, 0.05],
            [0.0, 1.0, -0.05],
        ]);
        assert!(!tetrahedral_geometry_is_regular(
            &halogens,
            &flat,
            AtomIdx(1)
        ));
        // Implicit-H carbon with a ligand on the centre.
        let implicit = mol("F[C@H](Cl)Br");
        let degenerate = points(&[
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            tetrahedral[1],
            tetrahedral[2],
        ]);
        assert!(!tetrahedral_geometry_is_regular(
            &implicit,
            &degenerate,
            AtomIdx(1)
        ));
    }
}
