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
