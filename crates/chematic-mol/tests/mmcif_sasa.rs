//! Shrake-Rupley SASA of mmCIF selections. Reference totals are FreeSASA
//! 2.2.1 (`freesasa.calcCoord`, Shrake-Rupley, 100 points, probe 1.4 Å)
//! on the same atoms and ProtOr radii.

use std::io::Read;

use chematic_mol::{
    MmcifAltLocFilter, MmcifMacromolecule, MmcifMoleculeKind, MmcifSasaOptions,
    MmcifSasaRadiusSource, MmcifSelection, MmcifSelectionQuery, MmcifStructureError,
    parse_mmcif_macromolecule,
};
use flate2::read::GzDecoder;

fn read(bytes: &[u8]) -> MmcifMacromolecule {
    let mut input = String::new();
    GzDecoder::new(bytes).read_to_string(&mut input).unwrap();
    parse_mmcif_macromolecule(&input).unwrap()
}

fn polymer(structure: &MmcifMacromolecule) -> MmcifSelection {
    structure
        .select(
            &MmcifSelectionQuery::new()
                .kind(MmcifMoleculeKind::Polymer)
                .model(1)
                .alt_loc(MmcifAltLocFilter::First),
        )
        .unwrap()
}

fn close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-9 * expected.abs(),
        "{actual} vs {expected}"
    );
}

#[test]
fn totals_equal_freesasa_on_the_same_atoms_and_radii() {
    for (bytes, atoms, total) in [
        (
            &include_bytes!("fixtures/mmcif_macromolecule/1crn.cif.gz")[..],
            327,
            3001.1318072867543,
        ),
        (
            &include_bytes!("fixtures/mmcif_structure/1ake.cif.gz")[..],
            3312,
            21230.971519677878,
        ),
        (
            &include_bytes!("fixtures/mmcif_macromolecule/1ehz.cif.gz")[..],
            1652,
            12726.404940062097,
        ),
    ] {
        let structure = read(bytes);
        let sasa = structure
            .sasa(&polymer(&structure), &MmcifSasaOptions::default())
            .unwrap();
        assert_eq!(sasa.atoms.len(), atoms);
        close(sasa.total, total);
        close(sasa.polar + sasa.apolar + sasa.unclassified, sasa.total);
        close(
            sasa.residues.iter().map(|r| r.total).sum::<f64>(),
            sasa.total,
        );
        close(sasa.atoms.iter().map(|a| a.area).sum::<f64>(), sasa.total);
    }
}

#[test]
fn crambin_splits_polar_and_apolar_with_protor_radii() {
    let structure = read(include_bytes!("fixtures/mmcif_macromolecule/1crn.cif.gz"));
    let sasa = structure
        .sasa(&polymer(&structure), &MmcifSasaOptions::default())
        .unwrap();
    close(sasa.polar, 1018.4158333455739);
    close(sasa.apolar, 1982.715973941178);
    assert_eq!(sasa.unclassified, 0.0);
    assert!(
        sasa.atoms
            .iter()
            .all(|a| a.radius_source == MmcifSasaRadiusSource::ProtOr)
    );
    let first = &sasa.residues[0];
    assert_eq!(first.residue_index, 0);
    close(first.total, 77.20300583378929);
}

#[test]
fn modified_nucleotides_use_element_radii_and_stay_unclassified() {
    let structure = read(include_bytes!("fixtures/mmcif_macromolecule/1ehz.cif.gz"));
    let sasa = structure
        .sasa(&polymer(&structure), &MmcifSasaOptions::default())
        .unwrap();
    let element = sasa
        .atoms
        .iter()
        .filter(|a| a.radius_source == MmcifSasaRadiusSource::Element)
        .count();
    assert_eq!(element, 323);
    assert!(sasa.unclassified > 0.0);
}

#[test]
fn a_chain_alone_is_more_exposed_than_in_its_complex() {
    let structure = read(include_bytes!("fixtures/mmcif_structure/1ake.cif.gz"));
    let options = MmcifSasaOptions::default();
    let both = polymer(&structure);
    let chain_a = structure
        .select(
            &MmcifSelectionQuery::new()
                .kind(MmcifMoleculeKind::Polymer)
                .chain("A")
                .alt_loc(MmcifAltLocFilter::First),
        )
        .unwrap();
    let alone = structure.sasa(&chain_a, &options).unwrap();
    let complex = structure.sasa(&both, &options).unwrap();
    let in_complex: f64 = complex
        .atoms
        .iter()
        .filter(|a| chain_a.contains(a.atom_index))
        .map(|a| a.area)
        .sum();
    assert!(alone.total > in_complex, "{} vs {in_complex}", alone.total);
}

#[test]
fn refusals_name_the_problem() {
    let nmr = read(include_bytes!("fixtures/mmcif_macromolecule/1d3z.cif.gz"));
    let options = MmcifSasaOptions::default();
    let every_model = nmr.all_atoms();
    assert!(matches!(
        nmr.sasa(&every_model, &options),
        Err(MmcifStructureError::MultipleModels(models)) if models.len() > 1
    ));
    // Hydrogens are left out by default and listed.
    let model_one = nmr.select(&MmcifSelectionQuery::new().model(1)).unwrap();
    let without = nmr.sasa(&model_one, &options).unwrap();
    assert_eq!(without.skipped_hydrogens.len(), 629);
    let with = nmr
        .sasa(&model_one, &options.clone().include_hydrogens(true))
        .unwrap();
    assert!(with.skipped_hydrogens.is_empty());
    assert_eq!(with.atoms.len(), without.atoms.len() + 629);

    let insulin = read(include_bytes!("fixtures/mmcif_macromolecule/4ins.cif.gz"));
    assert!(matches!(
        insulin.sasa(&insulin.all_atoms(), &options),
        Err(MmcifStructureError::AlternateLocationRequired(_))
    ));
    let first_alt = insulin
        .select(&MmcifSelectionQuery::new().alt_loc(MmcifAltLocFilter::First))
        .unwrap();
    assert!(matches!(
        insulin.sasa(&first_alt, &options),
        Err(MmcifStructureError::SasaRadius(_))
    ));
    assert!(matches!(
        insulin.sasa(&MmcifSelection::from_atom_indices([]), &options),
        Err(MmcifStructureError::EmptySelection)
    ));
    assert!(matches!(
        insulin.sasa(&MmcifSelection::from_atom_indices([usize::MAX]), &options),
        Err(MmcifStructureError::AtomIndex(_))
    ));
    assert!(matches!(
        insulin.sasa(&first_alt, &MmcifSasaOptions::new().sphere_points(0)),
        Err(MmcifStructureError::InvalidSasaOptions(_))
    ));
    for error in [
        MmcifStructureError::MultipleModels(vec![1, 2]),
        MmcifStructureError::SasaRadius(3),
        MmcifStructureError::InvalidSasaOptions("x"),
    ] {
        assert!(!error.to_string().is_empty());
    }
}
