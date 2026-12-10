use std::collections::{BTreeMap, BTreeSet};
use std::io::Read;

use chematic_mol::{
    MmcifAltLocFilter, MmcifEnvironment, MmcifEnvironmentOptions, MmcifMacromolecule,
    MmcifMoleculeKind, MmcifSelection, MmcifSelectionQuery, MmcifStructureError,
    parse_mmcif_macromolecule,
};
use flate2::read::GzDecoder;

fn read(bytes: &[u8]) -> MmcifMacromolecule {
    let mut input = String::new();
    GzDecoder::new(bytes).read_to_string(&mut input).unwrap();
    parse_mmcif_macromolecule(&input).unwrap()
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2])
}

/// Residue key as it appears in the official assembly file: copies of label
/// chain X made by operation k > 1 are named "X-k" there.
type Key = (String, String, String);

fn env_keys(structure: &MmcifMacromolecule, env: &MmcifEnvironment) -> BTreeMap<Key, f64> {
    let document = structure.structure().document();
    env.residues
        .iter()
        .filter(|residue| !residue.in_query)
        .map(|residue| {
            let instance = &env.instances[residue.instance];
            let id = &document.residues[residue.residue_index].identity;
            let label = match instance.operation_ids.as_slice() {
                [op] if op != "1" => format!("{}-{op}", instance.label_asym_id),
                _ => instance.label_asym_id.clone(),
            };
            (
                (
                    label,
                    id.auth_seq_id.clone().unwrap(),
                    id.label_comp_id.clone().unwrap(),
                ),
                residue.nearest.unwrap().2,
            )
        })
        .collect()
}

#[test]
fn separates_each_biotin_of_the_streptavidin_tetramer() {
    let structure = read(include_bytes!("fixtures/mmcif_macromolecule/1stp.cif.gz"));
    let official = read(include_bytes!(
        "fixtures/mmcif_macromolecule/1stp-assembly1.cif.gz"
    ));
    let biotin = structure
        .select(&MmcifSelectionQuery::new().component("BTN"))
        .unwrap();
    let envs = structure
        .environments(&biotin, &MmcifEnvironmentOptions::new(4.0).assembly("1"))
        .unwrap();
    assert_eq!(envs.len(), 4);
    let reference = official.structure().document();
    let atoms = &reference.parsed.atoms;
    let mut query_centres = Vec::new();
    for (env, op) in envs.iter().zip(["1", "2", "3", "4"]) {
        assert_eq!(env.operation_ids, [op]);
        assert_eq!(env.assembly_id.as_deref(), Some("1"));
        let query: Vec<_> = env.atoms.iter().filter(|a| a.in_query).collect();
        assert_eq!(query.len(), 16);
        query_centres.push(query[0].coordinates);
        // Independent all-pairs scan over the coordinates distributed by
        // the PDB for the assembly (3-decimal rounding).
        let label = if op == "1" {
            "B".to_owned()
        } else {
            format!("B-{op}")
        };
        let q: Vec<_> = (0..atoms.len())
            .filter(|&i| {
                reference.residues[reference.atom_to_residue[i]]
                    .identity
                    .label_asym_id
                    .as_deref()
                    == Some(label.as_str())
            })
            .collect();
        assert_eq!(q.len(), 16);
        let mut expected: BTreeMap<Key, f64> = BTreeMap::new();
        for (i, atom) in atoms.iter().enumerate() {
            let residue = &reference.residues[reference.atom_to_residue[i]].identity;
            if residue.label_asym_id.as_deref() == Some(label.as_str()) {
                continue;
            }
            let d = q
                .iter()
                .map(|&j| {
                    dist(
                        [atom.x, atom.y, atom.z],
                        [atoms[j].x, atoms[j].y, atoms[j].z],
                    )
                })
                .fold(f64::INFINITY, f64::min);
            if d <= 4.0 + 0.002 {
                let key = (
                    residue.label_asym_id.clone().unwrap(),
                    residue.auth_seq_id.clone().unwrap(),
                    residue.label_comp_id.clone().unwrap(),
                );
                let best = expected.entry(key).or_insert(d);
                *best = best.min(d);
            }
        }
        let actual = env_keys(&structure, env);
        for (key, distance) in &actual {
            let reference = expected
                .get(key)
                .unwrap_or_else(|| panic!("{key:?} missing"));
            assert!((distance - reference).abs() < 0.002, "{key:?}");
        }
        for (key, distance) in &expected {
            assert!(
                actual.contains_key(key) || *distance > 4.0 - 0.002,
                "{op}: {key:?} at {distance}"
            );
        }
        // Trp120 of a neighbouring subunit closes each biotin pocket.
        let own = if op == "1" {
            "A".to_owned()
        } else {
            format!("A-{op}")
        };
        assert!(
            actual
                .keys()
                .any(|(chain, seq, comp)| comp == "TRP" && seq == "120" && *chain != own),
            "{op}: {actual:?}"
        );
        // Coordinates of every environment atom agree with the official file.
        for atom in &env.atoms {
            let instance = &env.instances[atom.instance];
            assert!(atom.in_query || atom.distance_angstrom > 0.0);
            let source = &structure.structure().document().parsed.atoms[atom.atom_index];
            let name = match instance.operation_ids.as_slice() {
                [op] if op != "1" => format!("{}-{op}", instance.label_asym_id),
                _ => instance.label_asym_id.clone(),
            };
            let twin = (0..atoms.len())
                .find(|&i| {
                    reference.residues[reference.atom_to_residue[i]]
                        .identity
                        .label_asym_id
                        .as_deref()
                        == Some(name.as_str())
                        && atoms[i].atom_name == source.atom_name
                        && atoms[i].res_seq == source.res_seq
                        && atoms[i].alt_loc == source.alt_loc
                })
                .unwrap();
            let expected = [atoms[twin].x, atoms[twin].y, atoms[twin].z];
            assert!(dist(atom.coordinates, expected) < 0.001);
        }
    }
    // A query spanning two label chains keeps one copy per operation.
    let pocket = structure
        .select(&MmcifSelectionQuery::new().component("BTN"))
        .unwrap()
        .union(
            &structure
                .select(
                    &MmcifSelectionQuery::new()
                        .residues(43..=43)
                        .label_chain("A"),
                )
                .unwrap(),
        );
    let paired = structure
        .environments(&pocket, &MmcifEnvironmentOptions::new(4.0).assembly("1"))
        .unwrap();
    assert_eq!(paired.len(), 4);
    for env in &paired {
        assert_eq!(env.residues.iter().filter(|r| r.in_query).count(), 2);
    }
    for i in 0..4 {
        for j in i + 1..4 {
            assert!(dist(query_centres[i], query_centres[j]) > 5.0);
        }
    }
}

#[test]
fn deposited_model_environment_reproduces_the_ap5_contacts() {
    let structure = read(include_bytes!("fixtures/mmcif_structure/1ake.cif.gz"));
    let document = structure.structure().document();
    let query = structure
        .select(
            &MmcifSelectionQuery::new()
                .label_chain("C")
                .alt_loc(MmcifAltLocFilter::Only("A".into())),
        )
        .unwrap();
    let contacts = structure.selection_contacts(&query, None, 4.0).unwrap();
    let [env] = structure
        .environments(&query, &MmcifEnvironmentOptions::new(4.0))
        .unwrap()
        .try_into()
        .unwrap();
    assert!(env.operation_ids.is_empty());
    assert_eq!(env.assembly_id, None);
    let neighbors: Vec<_> = env.residues.iter().filter(|r| !r.in_query).collect();
    assert_eq!(neighbors.len(), 50);
    for (residue, contact) in neighbors.iter().zip(&contacts) {
        assert_eq!(residue.residue_index, contact.residue_index);
        assert_eq!(
            residue.nearest,
            Some((
                contact.ligand_atom_index,
                contact.neighbor_atom_index,
                contact.distance_angstrom
            ))
        );
    }
    assert_eq!(env.residues.iter().filter(|r| r.in_query).count(), 1);
    // Whole residues: every row of each neighbor residue is present.
    let rows: BTreeSet<_> = env.atom_indices().into_iter().collect();
    for residue in &neighbors {
        for row in &document.residues[residue.residue_index].atom_indices {
            assert!(rows.contains(row));
        }
    }
    assert_eq!(env.atoms.iter().filter(|a| a.in_query).count(), query.len());

    let dry = structure
        .environments(&query, &MmcifEnvironmentOptions::new(4.0).water(false))
        .unwrap();
    let dry_neighbors: Vec<_> = dry[0].residues.iter().filter(|r| !r.in_query).collect();
    let waters = neighbors
        .iter()
        .filter(|r| r.kind == MmcifMoleculeKind::Water)
        .count();
    assert!(waters > 0);
    assert_eq!(dry_neighbors.len(), neighbors.len() - waters);

    // Atom mode: exactly the atoms within the cutoff, by exhaustive scan.
    let atoms_only = structure
        .environments(
            &query,
            &MmcifEnvironmentOptions::new(4.0).whole_residues(false),
        )
        .unwrap();
    let points: Vec<_> = query
        .atom_indices()
        .iter()
        .map(|&i| {
            let a = &document.parsed.atoms[i];
            [a.x, a.y, a.z]
        })
        .collect();
    let query_residue = structure.selection_residues(&query).unwrap()[0];
    let expected: BTreeSet<_> = document
        .parsed
        .atoms
        .iter()
        .enumerate()
        .filter(|(i, a)| {
            document.atom_to_residue[*i] != query_residue
                && points.iter().any(|&p| dist(p, [a.x, a.y, a.z]) <= 4.0)
        })
        .map(|(i, _)| i)
        .collect();
    let actual: BTreeSet<_> = atoms_only[0]
        .atoms
        .iter()
        .filter(|a| !a.in_query)
        .map(|a| {
            assert!(a.distance_angstrom <= 4.0);
            a.atom_index
        })
        .collect();
    assert_eq!(actual, expected);

    // Neighbor filter: protein only.
    let protein = structure
        .select(&MmcifSelectionQuery::new().kind(MmcifMoleculeKind::Polymer))
        .unwrap();
    let protein_env = structure
        .environments(
            &query,
            &MmcifEnvironmentOptions::new(4.0).neighbors(protein),
        )
        .unwrap();
    assert!(
        protein_env[0]
            .residues
            .iter()
            .all(|r| r.in_query || r.kind == MmcifMoleculeKind::Polymer)
    );
}

#[test]
fn reports_coordination_and_secondary_structure() {
    let insulin = read(include_bytes!("fixtures/mmcif_macromolecule/4ins.cif.gz"));
    let zinc = insulin
        .select(
            &MmcifSelectionQuery::new()
                .kind(MmcifMoleculeKind::MetalIon)
                .label_chain("E"),
        )
        .unwrap();
    assert_eq!(zinc.len(), 1);
    let env = &insulin
        .environments(&zinc, &MmcifEnvironmentOptions::new(3.0))
        .unwrap()[0];
    let by_id: BTreeMap<_, _> = env
        .connections
        .iter()
        .map(|c| (c.connection.id.as_str(), c))
        .collect();
    assert!(by_id["metalc1"].is_complete());
    assert_eq!(by_id["metalc1"].connection.kind, "metalc");
    for id in ["metalc2", "metalc3"] {
        assert_eq!(by_id[id].present, [false, true], "{id}");
        assert!(!by_id[id].is_complete());
    }
    assert!(by_id["metalc4"].is_complete());
    let dry = &insulin
        .environments(&zinc, &MmcifEnvironmentOptions::new(3.0).water(false))
        .unwrap()[0];
    let metalc4 = dry
        .connections
        .iter()
        .find(|c| c.connection.id == "metalc4")
        .unwrap();
    assert_eq!(metalc4.present, [true, false]);

    let crambin = read(include_bytes!("fixtures/mmcif_macromolecule/1crn.cif.gz"));
    let cys3 = crambin
        .select(&MmcifSelectionQuery::new().residues(3..=3))
        .unwrap();
    let env = &crambin
        .environments(&cys3, &MmcifEnvironmentOptions::new(4.0))
        .unwrap()[0];
    let annotated: Vec<_> = env
        .residues
        .iter()
        .filter(|r| !r.secondary_structure.is_empty())
        .collect();
    assert!(!annotated.is_empty());
    for residue in &env.residues {
        let id = &crambin.structure().document().residues[residue.residue_index].identity;
        let expected: Vec<_> = crambin
            .secondary_structure()
            .iter()
            .enumerate()
            .filter(|(_, r)| {
                r.contains(
                    id.label_asym_id.as_deref().unwrap(),
                    id.label_seq_id.unwrap(),
                )
            })
            .map(|(i, _)| i)
            .collect();
        assert_eq!(residue.secondary_structure, expected);
    }
    assert!(
        env.connections
            .iter()
            .any(|c| c.connection.kind == "disulf" && c.is_complete())
    );
}

#[test]
fn refuses_invalid_environment_requests() {
    let nmr = read(include_bytes!("fixtures/mmcif_macromolecule/1d3z.cif.gz"));
    let model_2 = nmr
        .select(&MmcifSelectionQuery::new().model(2).residues(1..=1))
        .unwrap();
    assert!(matches!(
        nmr.environments(&model_2, &MmcifEnvironmentOptions::new(4.0)),
        Err(MmcifStructureError::EmptySelection)
    ));
    assert_eq!(
        nmr.environments(&model_2, &MmcifEnvironmentOptions::new(4.0).model(2))
            .unwrap()
            .len(),
        1
    );
    let one = MmcifSelection::from_atom_indices([0]);
    let bad = MmcifSelection::from_atom_indices([usize::MAX - 1]);
    assert!(matches!(
        nmr.environments(&one, &MmcifEnvironmentOptions::new(0.0)),
        Err(MmcifStructureError::InvalidCutoff)
    ));
    assert!(matches!(
        nmr.environments(&bad, &MmcifEnvironmentOptions::new(4.0)),
        Err(MmcifStructureError::AtomIndex(_))
    ));
    assert!(matches!(
        nmr.environments(&one, &MmcifEnvironmentOptions::new(4.0).neighbors(bad)),
        Err(MmcifStructureError::AtomIndex(_))
    ));
    assert!(matches!(
        nmr.environments(&one, &MmcifEnvironmentOptions::new(4.0).assembly("99")),
        Err(MmcifStructureError::UnknownAssembly(_))
    ));
    assert!(matches!(
        nmr.environments(&one, &MmcifEnvironmentOptions::new(4.0).max_atoms(1)),
        Err(MmcifStructureError::ExpandedAtomLimit(1))
    ));
    let defaults = MmcifEnvironmentOptions::default();
    assert_eq!(defaults.cutoff_angstrom, 4.0);
    assert!(defaults.include_water && defaults.include_metals && defaults.whole_residues);
    assert!(
        !MmcifEnvironmentOptions::new(4.0)
            .metals(false)
            .include_metals
    );
}
