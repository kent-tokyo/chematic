//! MOL2 output: explicit hydrogens and SYBYL types. Our own molecules.

use super::*;

fn o() -> HubOptions {
    HubOptions::default()
}

fn types(smiles: &str) -> Vec<String> {
    let s = hub_read("smi", &format!("{smiles} x\n"), &o()).unwrap();
    let text = hub_write("mol2", &s, &o()).unwrap();
    let rec = crate::parse_mol2_record(&text).unwrap_or_else(|e| panic!("{e}\n{text}"));
    rec.atoms
        .iter()
        .filter(|a| a.atom_type != "H")
        .map(|a| a.atom_type.clone())
        .collect()
}

#[test]
fn sybyl_types_of_common_groups() {
    for (smiles, want) in [
        ("CC(=O)[O-]", &["C.3", "C.2", "O.co2", "O.co2"][..]),
        ("CC(=O)O", &["C.3", "C.2", "O.2", "O.3"]),
        ("CC(=O)NC", &["C.3", "C.2", "O.2", "N.am", "C.3"]),
        (
            "c1ccncc1",
            &["C.ar", "C.ar", "C.ar", "N.ar", "C.ar", "C.ar"],
        ),
        (
            "Nc1ccccc1",
            &["N.pl3", "C.ar", "C.ar", "C.ar", "C.ar", "C.ar", "C.ar"],
        ),
        ("C[N+](C)(C)C", &["C.3", "N.4", "C.3", "C.3", "C.3"]),
        ("C[N+](=O)[O-]", &["C.3", "N.pl3", "O.2", "O.3"]),
        ("CC#N", &["C.3", "C.1", "N.1"]),
        ("C=C=C", &["C.2", "C.1", "C.2"]),
        ("CN=C", &["C.3", "N.2", "C.2"]),
        ("CNC", &["C.3", "N.3", "C.3"]),
        ("CS(C)=O", &["C.3", "S.O", "C.3", "O.2"]),
        ("CS(C)(=O)=O", &["C.3", "S.O2", "C.3", "O.2", "O.2"]),
        ("CSC", &["C.3", "S.3", "C.3"]),
        ("C=S", &["C.2", "S.2"]),
        ("c1ccsc1", &["C.ar", "C.ar", "C.ar", "S.2", "C.ar"]),
        ("c1ccoc1", &["C.ar", "C.ar", "C.ar", "O.2", "C.ar"]),
        ("CP(C)C", &["C.3", "P.3", "C.3", "C.3"]),
        ("NC(N)=[NH2+]", &["N.pl3", "C.cat", "N.pl3", "N.pl3"]),
        ("C[CH2+]", &["C.3", "C.cat"]),
        ("[Na+].[Cl-]", &["Na", "Cl"]),
    ] {
        assert_eq!(types(smiles), want, "{smiles}");
    }
}

#[test]
fn mol2_has_every_hydrogen_kekule_bonds_and_amide_bonds() {
    let s = hub_read("smi", "CC(=O)Nc1ccccc1 acetanilide\n", &o()).unwrap();
    let text = hub_write("mol2", &s, &o()).unwrap();
    let rec = crate::parse_mol2_record(&text).unwrap();
    assert_eq!(rec.name, "acetanilide");
    assert_eq!(rec.atoms.iter().filter(|a| a.atom_type == "H").count(), 9);
    let bond_types: Vec<&str> = rec.bonds.iter().map(|b| b.bond_type.as_str()).collect();
    assert!(
        bond_types.contains(&"am") && !bond_types.contains(&"ar"),
        "{text}"
    );
    // A drawing stays flat, hydrogens 1 Å from their parent.
    assert!(rec.coords.iter().all(|c| c.2 == 0.0));
    let back = hub_read("mol2", &text, &o()).unwrap();
    assert_eq!(
        hub_write("can", &back, &o())
            .unwrap()
            .split('\t')
            .next()
            .unwrap(),
        hub_write("can", &s, &o())
            .unwrap()
            .split('\t')
            .next()
            .unwrap()
    );
    // Carboxylate bonds are `ar`, and hydrogens of 3D input go out of plane.
    let sdf = hub_write("sdf", &hub_read("smi", "CC(=O)[O-]\n", &o()).unwrap(), &o()).unwrap();
    let mut s3 = hub_read("sdf", &sdf, &o()).unwrap();
    for p in s3[0].positions.as_mut().unwrap().iter_mut() {
        p[2] = p[0] * 0.1;
    }
    s3[0].two_dimensional = false;
    let text = hub_write("mol2", &s3, &o()).unwrap();
    let rec = crate::parse_mol2_record(&text).unwrap();
    assert_eq!(
        rec.bonds.iter().filter(|b| b.bond_type == "ar").count(),
        2,
        "{text}"
    );
    assert_eq!(rec.name, "chematic");
    // A lone atom's hydrogens spread around it.
    let methane = hub_write("mol2", &hub_read("smi", "C\n", &o()).unwrap(), &o()).unwrap();
    let rec = crate::parse_mol2_record(&methane).unwrap();
    assert_eq!(rec.atoms.len(), 5);
    let hs: Vec<_> = rec.coords[1..].to_vec();
    for (i, a) in hs.iter().enumerate() {
        for b in &hs[i + 1..] {
            assert!((a.0 - b.0).hypot(a.1 - b.1) > 0.5, "{methane}");
        }
    }
}

fn read_fixture(text: &str) -> String {
    let s = hub_read("mol2", text, &o()).unwrap();
    hub_write("smi", &s, &o()).unwrap()
}

#[test]
fn open_babel_mol2_charges_and_flat_stereo_are_repaired() {
    // A sulfoxide typed S.3 + O.co2 with single bonds and no charges.
    let sulfoxide = read_fixture(include_str!("../../tests/data/hub/sulfoxide.ob.mol2"));
    assert!(sulfoxide.starts_with("C[S+]([O-])CC"), "{sulfoxide}");
    // In 3D the repaired sulfur is a stereocentre again.
    let sulfoxide_3d = read_fixture(include_str!("../../tests/data/hub/sulfoxide-3d.ob.mol2"));
    assert!(sulfoxide_3d.contains("[S@@+]"), "{sulfoxide_3d}");
    // A neutral guanidine typed C.cat stays neutral.
    let guanidine = read_fixture(include_str!("../../tests/data/hub/guanidine.ob.mol2"));
    assert!(!guanidine.contains(['+', '-']), "{guanidine}");
    // Flat coordinates set no polyhedral stereo at phosphorus.
    let phosphonic = read_fixture(include_str!("../../tests/data/hub/phosphonic.ob.mol2"));
    assert!(!phosphonic.contains('@'), "{phosphonic}");
}

#[test]
fn mol2_zwitterion_pair_becomes_neutral_amidine() {
    // `[N-]-C=[NH2+]` as RDKit makes of a C.cat amidine with explicit H.
    let mut m = chematic_smiles::parse("[H][N-]C(=[N+]([H])[H])C").unwrap();
    super::mol2_charges::repair(&mut m, &[]);
    assert_eq!(
        chematic_smiles::canonical_smiles(&m),
        chematic_smiles::canonical_smiles(&chematic_smiles::parse("[H]N=C(N([H])[H])C").unwrap())
    );
    // With 3D coordinates the E/Z marks of the old double bond are dropped
    // and the new one is perceived.
    let mut marked = chematic_smiles::parse("[H]/[N-]C(=[N+](/[H])[H])C#C").unwrap();
    let coords: Vec<[f64; 3]> = (0..marked.atom_count())
        .map(|i| [i as f64, (i * i % 5) as f64, (i % 3) as f64 + 0.5])
        .collect();
    super::mol2_charges::repair(&mut marked, &coords);
    assert!(marked.atoms().all(|(_, a)| a.charge == 0));
    // A trimethylphosphine oxide drawn with a P-O single bond.
    let mut oxide =
        chematic_smiles::parse("[H]C([H])([H])P(C([H])([H])[H])(C([H])([H])[H])O").unwrap();
    super::mol2_charges::repair(&mut oxide, &[]);
    assert_eq!(oxide.atoms().map(|(_, a)| a.charge).sum::<i8>(), 0);
    assert!(oxide.atoms().any(|(_, a)| a.charge == 1));
    // A file without explicit hydrogens is left alone.
    let mut bare = chematic_smiles::parse("C[S](C)[O]").unwrap();
    super::mol2_charges::repair(&mut bare, &[]);
    assert!(bare.atoms().all(|(_, a)| a.charge == 0));
}

#[test]
fn mol2_charge_repair_skips_centres_it_cannot_charge() {
    let charges = |smiles: &str| {
        let mut m = chematic_smiles::parse(smiles).unwrap();
        super::mol2_charges::repair(&mut m, &[]);
        m.atoms().map(|(_, a)| a.charge).collect::<Vec<_>>()
    };
    // A nitrile N-oxide drawn with an N-O single bond: four valences at N.
    assert_eq!(charges("[H]C#NO"), [0, 0, 1, -1]);
    // An oxygen on carbon is an alkoxide; carbon takes no charge.
    assert_eq!(charges("[H]C([H])([H])O"), [0, 0, 0, 0, -1]);
    // A sulfur at its normal valence after the oxide stays neutral.
    assert_eq!(charges("[H]SO"), [0, 0, -1]);
    // A lone amide anion has no cation partner to neutralise.
    assert_eq!(charges("[H][N-]C([H])([H])[H]"), [0, -1, 0, 0, 0, 0]);
}
