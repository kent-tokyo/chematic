use std::collections::BTreeSet;
use std::io::Read;

use chematic_core::Element;
use chematic_mol::{
    MmcifAltLocFilter, MmcifMacromolecule, MmcifMoleculeKind, MmcifPolymerKind, MmcifSelection,
    MmcifSelectionQuery, MmcifStructureError, parse_mmcif_macromolecule,
};
use flate2::read::GzDecoder;

fn read(bytes: &[u8]) -> MmcifMacromolecule {
    let mut input = String::new();
    GzDecoder::new(bytes).read_to_string(&mut input).unwrap();
    parse_mmcif_macromolecule(&input).unwrap()
}

fn one_ake() -> MmcifMacromolecule {
    read(include_bytes!("fixtures/mmcif_structure/1ake.cif.gz"))
}

fn kinds_of(structure: &MmcifMacromolecule, selection: &MmcifSelection) -> BTreeSet<&'static str> {
    structure
        .selection_residues(selection)
        .unwrap()
        .into_iter()
        .map(|residue| structure.molecule_kind(residue).unwrap().as_str())
        .collect()
}

#[test]
fn classifies_streptavidin_protein_biotin_and_water() {
    let structure = read(include_bytes!("fixtures/mmcif_macromolecule/1stp.cif.gz"));
    let document = structure.document_for_tests();
    let protein = structure
        .select(&MmcifSelectionQuery::new().polymer_kind(MmcifPolymerKind::Protein))
        .unwrap();
    let biotin = structure
        .select(&MmcifSelectionQuery::new().component("BTN"))
        .unwrap();
    let ligands = structure
        .select(&MmcifSelectionQuery::new().kind(MmcifMoleculeKind::Ligand))
        .unwrap();
    let water = structure
        .select(&MmcifSelectionQuery::new().kind(MmcifMoleculeKind::Water))
        .unwrap();
    assert_eq!(protein.len(), 901);
    assert_eq!(biotin.len(), 16);
    assert_eq!(ligands, biotin);
    assert_eq!(water.len(), 84);
    assert_eq!(structure.selection_residues(&water).unwrap().len(), 84);
    assert_eq!(
        protein.len() + biotin.len() + water.len(),
        document.parsed.atoms.len()
    );
    assert_eq!(kinds_of(&structure, &biotin), BTreeSet::from(["ligand"]));
    // All three share author chain A, but they are distinct label chains.
    let chain_a = structure
        .select(&MmcifSelectionQuery::new().chain("A"))
        .unwrap();
    assert_eq!(chain_a, structure.all_atoms());
    let label_b = structure
        .select(&MmcifSelectionQuery::new().label_chain("B"))
        .unwrap();
    assert_eq!(label_b, biotin);
    for &atom in biotin.atom_indices() {
        let residue = document.atom_to_residue[atom];
        assert_eq!(
            document.residues[residue].identity.label_comp_id.as_deref(),
            Some("BTN")
        );
    }
}

trait DocumentForTests {
    fn document_for_tests(&self) -> &chematic_mol::MmcifResidueDocument;
}

impl DocumentForTests for MmcifMacromolecule {
    fn document_for_tests(&self) -> &chematic_mol::MmcifResidueDocument {
        self.structure().document()
    }
}

#[test]
fn combines_filters_and_set_operations_on_source_rows() {
    let structure = read(include_bytes!("fixtures/mmcif_macromolecule/1stp.cif.gz"));
    let document = structure.document_for_tests();
    let alpha = structure
        .select(
            &MmcifSelectionQuery::new()
                .polymer_kind(MmcifPolymerKind::Protein)
                .residues(20..=30)
                .atom_name("CA"),
        )
        .unwrap();
    assert_eq!(alpha.len(), 11);
    for &atom in alpha.atom_indices() {
        let record = &document.parsed.atoms[atom];
        assert_eq!(record.atom_name, "CA");
        assert!((20..=30).contains(&record.res_seq));
    }
    let by_label = structure
        .select(
            &MmcifSelectionQuery::new()
                .label_seqs(20..=30)
                .atom_name("CA"),
        )
        .unwrap();
    assert_eq!(by_label, alpha, "1STP label and author numbers coincide");
    let sulfur = structure
        .select(&MmcifSelectionQuery::new().element(Element::S))
        .unwrap();
    let biotin = structure
        .select(&MmcifSelectionQuery::new().component("BTN"))
        .unwrap();
    let both = &sulfur & &biotin;
    assert_eq!(both.len(), 1);
    assert_eq!(&both | &alpha, alpha.union(&both));
    assert_eq!((&sulfur - &biotin).len(), sulfur.len() - 1);
    assert!((&alpha & &biotin).is_empty());
    assert!(both.contains(both.atom_indices()[0]));
    assert!(!both.contains(usize::MAX));
    assert_eq!(
        MmcifSelection::from_atom_indices([5, 1, 5, 3]).atom_indices(),
        [1, 3, 5]
    );
    let none = structure
        .select(&MmcifSelectionQuery::new().component("ZZZ"))
        .unwrap();
    assert!(none.is_empty());
}

#[test]
fn selection_contacts_reproduce_the_ap5_residue_contacts() {
    let structure = one_ake();
    let document = structure.document_for_tests();
    let query = structure
        .select(
            &MmcifSelectionQuery::new()
                .label_chain("C")
                .alt_loc(MmcifAltLocFilter::Only("A".into())),
        )
        .unwrap();
    assert_eq!(query.len(), 57);
    let residues = structure.selection_residues(&query).unwrap();
    assert_eq!(residues.len(), 1);
    let expected = structure
        .structure()
        .residue_contacts(residues[0], Some("A"), 4.0)
        .unwrap();
    let actual = structure.selection_contacts(&query, None, 4.0).unwrap();
    assert_eq!(actual.len(), 50);
    assert_eq!(actual, expected);
    let nearest = actual
        .iter()
        .min_by(|a, b| a.distance_angstrom.total_cmp(&b.distance_angstrom))
        .unwrap();
    assert_eq!(
        (nearest.ligand_atom_index, nearest.neighbor_atom_index),
        (3333, 1193)
    );
    // The first conformer is A for this residue.
    let first = structure
        .select(
            &MmcifSelectionQuery::new()
                .label_chain("C")
                .alt_loc(MmcifAltLocFilter::First),
        )
        .unwrap();
    assert_eq!(first, query);
    // Restricting neighbors to the protein drops waters and the other AP5.
    let protein = structure
        .select(&MmcifSelectionQuery::new().kind(MmcifMoleculeKind::Polymer))
        .unwrap();
    let restricted = structure
        .selection_contacts(&query, Some(&protein), 4.0)
        .unwrap();
    let polymer_only: Vec<_> = expected
        .iter()
        .copied()
        .filter(|contact| {
            structure.molecule_kind(contact.residue_index).unwrap() == MmcifMoleculeKind::Polymer
        })
        .collect();
    assert_eq!(restricted, polymer_only);
    assert!(restricted.len() < expected.len());
    assert!(
        restricted
            .iter()
            .all(|c| document.parsed.atoms[c.neighbor_atom_index].group_pdb == "ATOM")
    );
}

#[test]
fn selection_contacts_match_an_exhaustive_scan_for_a_multi_residue_query() {
    let structure = one_ake();
    let document = structure.document_for_tests();
    let atoms = &document.parsed.atoms;
    let query = structure
        .select(&MmcifSelectionQuery::new().component("AP5"))
        .unwrap();
    assert_eq!(kinds_of(&structure, &query), BTreeSet::from(["ligand"]));
    let excluded: BTreeSet<_> = structure
        .selection_residues(&query)
        .unwrap()
        .into_iter()
        .collect();
    assert_eq!(excluded.len(), 2);
    let cutoff = 4.5;
    let mut expected = std::collections::BTreeMap::new();
    for (neighbor, atom) in atoms.iter().enumerate() {
        let residue = document.atom_to_residue[neighbor];
        if excluded.contains(&residue) {
            continue;
        }
        for &ligand in query.atom_indices() {
            let other = &atoms[ligand];
            if other.model_num != atom.model_num {
                continue;
            }
            let distance = (other.x - atom.x)
                .hypot(other.y - atom.y)
                .hypot(other.z - atom.z);
            let key = (distance, ligand, neighbor);
            if distance <= cutoff {
                expected
                    .entry(residue)
                    .and_modify(|best: &mut (f64, usize, usize)| {
                        if key < *best {
                            *best = key;
                        }
                    })
                    .or_insert(key);
            }
        }
    }
    let actual = structure.selection_contacts(&query, None, cutoff).unwrap();
    assert_eq!(actual.len(), expected.len());
    for contact in actual {
        let (distance, ligand, neighbor) = expected[&contact.residue_index];
        assert_eq!(contact.distance_angstrom, distance);
        assert_eq!(contact.ligand_atom_index, ligand);
        assert_eq!(contact.neighbor_atom_index, neighbor);
    }
}

#[test]
fn classifies_nucleic_acids_and_filters_models() {
    let rna = read(include_bytes!("fixtures/mmcif_macromolecule/1ehz.cif.gz"));
    let rna_atoms = rna
        .select(&MmcifSelectionQuery::new().polymer_kind(MmcifPolymerKind::Rna))
        .unwrap();
    assert!(!rna_atoms.is_empty());
    let modified = rna
        .select(&MmcifSelectionQuery::new().component("2MG"))
        .unwrap();
    assert!(!modified.is_empty());
    assert_eq!(&modified - &rna_atoms, MmcifSelection::default());

    let complex = read(include_bytes!("fixtures/mmcif_macromolecule/1aay.cif.gz"));
    for kind in [MmcifPolymerKind::Dna, MmcifPolymerKind::Protein] {
        let selection = complex
            .select(&MmcifSelectionQuery::new().polymer_kind(kind))
            .unwrap();
        assert!(!selection.is_empty(), "{kind:?}");
        let residue = complex.selection_residues(&selection).unwrap()[0];
        assert_eq!(complex.polymer_kind(residue).unwrap(), Some(kind));
    }
    let metals = complex
        .select(&MmcifSelectionQuery::new().kind(MmcifMoleculeKind::MetalIon))
        .unwrap();
    assert!(!metals.is_empty());
    for &atom in metals.atom_indices() {
        assert_eq!(
            complex.document_for_tests().parsed.atoms[atom].element,
            Element::ZN
        );
    }

    let nmr = read(include_bytes!("fixtures/mmcif_macromolecule/1d3z.cif.gz"));
    let models = nmr.model_numbers();
    assert_eq!(models.first(), Some(&1));
    assert!(models.len() > 1);
    let model_2 = nmr.select(&MmcifSelectionQuery::new().model(2)).unwrap();
    let all = nmr.all_atoms();
    assert_eq!(all.len() % models.len(), 0);
    assert_eq!(model_2.len(), all.len() / models.len());
    assert!(matches!(
        nmr.select(&MmcifSelectionQuery::new().model(999)),
        Err(MmcifStructureError::UnknownModel(999))
    ));
    // Contacts never cross models.
    let query = nmr
        .select(&MmcifSelectionQuery::new().model(2).residues(1..=1))
        .unwrap();
    for contact in nmr.selection_contacts(&query, None, 5.0).unwrap() {
        let residue = &nmr.document_for_tests().residues[contact.residue_index];
        assert_eq!(residue.identity.model_num, 2);
    }
}

#[test]
fn refuses_invalid_selection_requests() {
    let structure = one_ake();
    let count = structure.all_atoms().len();
    let bad = MmcifSelection::from_atom_indices([count]);
    assert!(matches!(
        structure.selection_residues(&bad),
        Err(MmcifStructureError::AtomIndex(index)) if index == count
    ));
    let empty = MmcifSelection::default();
    assert!(matches!(
        structure.selection_contacts(&empty, None, 4.0),
        Err(MmcifStructureError::EmptySelection)
    ));
    let one = MmcifSelection::from_atom_indices([0]);
    assert!(matches!(
        structure.selection_contacts(&one, Some(&bad), 4.0),
        Err(MmcifStructureError::AtomIndex(_))
    ));
    assert!(matches!(
        structure.selection_contacts(&one, None, f64::NAN),
        Err(MmcifStructureError::InvalidCutoff)
    ));
    assert!(matches!(
        structure.molecule_kind(usize::MAX),
        Err(MmcifStructureError::ResidueIndex(_))
    ));
    assert!(matches!(
        structure.polymer_kind(usize::MAX),
        Err(MmcifStructureError::ResidueIndex(_))
    ));
    for error in [
        MmcifStructureError::AtomIndex(7),
        MmcifStructureError::EmptySelection,
    ] {
        assert!(!error.to_string().is_empty());
    }
}

#[test]
fn falls_back_to_component_names_without_entity_categories() {
    let input = "data_test
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM 1 C CA ALA A 1 1 0.0 0.0 0.0
ATOM 2 P P DA B 1 1 5.0 0.0 0.0
ATOM 3 P P A C 1 1 9.0 0.0 0.0
ATOM 4 C C1 XYZ D 1 1 12.0 0.0 0.0
HETATM 5 ZN ZN ZN E . 101 1.5 0.0 0.0
HETATM 6 O O HOH F . 201 3.0 0.0 0.0
HETATM 7 C C1 NAG G . 301 20.0 0.0 0.0
";
    let structure = parse_mmcif_macromolecule(input).unwrap();
    let expect = [
        (MmcifMoleculeKind::Polymer, Some(MmcifPolymerKind::Protein)),
        (MmcifMoleculeKind::Polymer, Some(MmcifPolymerKind::Dna)),
        (MmcifMoleculeKind::Polymer, Some(MmcifPolymerKind::Rna)),
        (MmcifMoleculeKind::Polymer, Some(MmcifPolymerKind::Other)),
        (MmcifMoleculeKind::MetalIon, None),
        (MmcifMoleculeKind::Water, None),
        (MmcifMoleculeKind::Ligand, None),
    ];
    for (residue, (kind, polymer)) in expect.into_iter().enumerate() {
        assert_eq!(structure.molecule_kind(residue).unwrap(), kind);
        assert_eq!(structure.polymer_kind(residue).unwrap(), polymer);
        assert_eq!(MmcifMoleculeKind::parse(kind.as_str()), Some(kind));
        if let Some(polymer) = polymer {
            assert_eq!(MmcifPolymerKind::parse(polymer.as_str()), Some(polymer));
        }
    }
    assert_eq!(MmcifMoleculeKind::parse("protein"), None);
    assert_eq!(
        MmcifPolymerKind::parse("hybrid"),
        Some(MmcifPolymerKind::Hybrid)
    );
    assert_eq!(MmcifPolymerKind::parse("ligand"), None);
    let zinc = structure
        .select(&MmcifSelectionQuery::new().kind(MmcifMoleculeKind::MetalIon))
        .unwrap();
    let contacts = structure.selection_contacts(&zinc, None, 2.0).unwrap();
    let neighbors: Vec<_> = contacts.iter().map(|c| c.residue_index).collect();
    assert_eq!(neighbors, [0, 5]);
}

#[test]
fn entity_types_drive_classification_when_present() {
    let input = "data_test
loop_
_entity.id
_entity.type
1 polymer
2 non-polymer
3 branched
4 water
5 non-polymer
6 polymer
loop_
_entity_poly.entity_id
_entity_poly.type
1 'polydeoxyribonucleotide/polyribonucleotide hybrid'
6 'peptide nucleic acid'
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM 1 P P DA A 1 1 1 0.0 0.0 0.0
HETATM 2 MG MG MG B 2 . 101 1.0 0.0 0.0
HETATM 3 C C1 NAG C 3 . 201 2.0 0.0 0.0
HETATM 4 O O XYZ D 4 . 301 3.0 0.0 0.0
HETATM 5 O O HOH E 5 . 401 4.0 0.0 0.0
ATOM 6 C C1 XXX F 6 1 1 5.0 0.0 0.0
";
    let structure = parse_mmcif_macromolecule(input).unwrap();
    let kinds: Vec<_> = (0..5)
        .map(|residue| structure.molecule_kind(residue).unwrap())
        .collect();
    assert_eq!(
        kinds,
        [
            MmcifMoleculeKind::Polymer,
            MmcifMoleculeKind::MetalIon,
            MmcifMoleculeKind::Branched,
            MmcifMoleculeKind::Water,
            MmcifMoleculeKind::Water,
        ]
    );
    assert_eq!(
        structure.polymer_kind(0).unwrap(),
        Some(MmcifPolymerKind::Hybrid)
    );
    assert_eq!(
        structure.polymer_kind(5).unwrap(),
        Some(MmcifPolymerKind::Other)
    );
    let missing_id = input.replacen("_entity.id\n", "_entity.code\n", 1);
    assert!(matches!(
        parse_mmcif_macromolecule(&missing_id),
        Err(MmcifStructureError::Syntax(_))
    ));
}
