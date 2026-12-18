use super::*;

const WATER_XYZ: &str =
    "3\nwater\nO 0.000 0.000 0.117\nH 0.000 0.757 -0.467\nH 0.000 -0.757 -0.467\n";

#[test]
fn sdf_preserves_dative_bond_direction_in_2d_and_3d() {
    use chematic_core::BondOrder;
    for smiles in ["[NH3]->[Pt]", "[Pt]<-[15NH3]", "[15NH3]->[Pt+2]"] {
        for flat in [true, false] {
            let mol = chematic_smiles::parse(smiles).unwrap();
            let original_bond = mol.bonds().next().unwrap().1.clone();
            let atoms: Vec<_> = mol
                .atoms()
                .map(|(_, atom)| (atom.element, atom.charge, atom.isotope))
                .collect();
            let mut s =
                HubStructure::from_molecule(mol, Some(vec![[0., 0., 0.], [2., 0., 0.]]), "dative");
            s.two_dimensional = flat;
            let out = hub_write("sdf", &[s], &HubOptions::default()).unwrap();
            assert!(out.contains("V3000"), "{out}");
            let read = hub_read("sdf", &out, &HubOptions::default()).unwrap();
            let graph = read[0].molecule.as_ref().unwrap();
            let bond = graph.bonds().next().unwrap().1;
            assert_eq!(
                (bond.atom1, bond.atom2, bond.order),
                (original_bond.atom1, original_bond.atom2, BondOrder::Dative)
            );
            assert_eq!(
                atoms,
                graph
                    .atoms()
                    .map(|(_, atom)| (atom.element, atom.charge, atom.isotope))
                    .collect::<Vec<_>>()
            );
        }
    }
}

#[test]
fn sdf_without_dative_bonds_stays_v2000() {
    let out = hub_convert("CCO\n", "smi", "sdf", &HubOptions::default()).unwrap();
    assert!(out.contains("V2000"), "{out}");
}

#[test]
fn sdf_dative_layout_does_not_assign_unspecified_alkene_stereo() {
    let options = HubOptions::default();
    for (smiles, unspecified) in [
        ("CC=CC[NH2]->[Pt]", true),
        ("C/C=C/C[NH2]->[Pt]", false),
        (r"C/C=C\C[NH2]->[Pt]", false),
    ] {
        let input = format!("{smiles}\n");
        let out = hub_convert(&input, "smi", "sdf", &options).unwrap();
        assert!(out.contains("V3000"), "{out}");
        let double = out
            .lines()
            .find(|line| {
                let fields: Vec<_> = line.split_whitespace().collect();
                fields.len() >= 6 && fields[0] == "M" && fields[1] == "V30" && fields[3] == "2"
            })
            .unwrap();
        assert_eq!(double.contains("CFG=2"), unspecified, "{out}");
        let expected = hub_convert(&input, "smi", "can", &options).unwrap();
        let actual = hub_convert(&out, "sdf", "can", &options).unwrap();
        assert_eq!(actual.trim(), expected.trim(), "{smiles}\n{out}");
    }
}

#[test]
fn same_sdf_conversion_retains_annotated_records_and_properties() {
    let v2 = include_str!("../../tests/fixtures/annotated/sgroups_v2000.mol");
    let v3 = include_str!("../../tests/fixtures/annotated/sgroups_v3000.mol");
    let text = format!("{v2}> <note>\nfirst\n\n> <note>\nsecond\n\n$$$$\n{v3}$$$$\n");
    let out = hub_convert(&text, "sdf", "sdf", &HubOptions::default()).unwrap();
    assert_eq!(out, text);
}

#[test]
fn same_sdf_conversion_finishes_unterminated_mol_and_checks_input() {
    let mol = include_str!("../../tests/fixtures/rdkit_sru_v2000.mol");
    let expected = format!("{mol}$$$$\n");
    assert_eq!(
        hub_convert(mol, "mol", "sd", &HubOptions::default()).unwrap(),
        expected
    );
    let no_newline = mol.trim_end_matches('\n');
    assert_eq!(
        hub_convert(no_newline, "sdf", "sdf", &HubOptions::default()).unwrap(),
        format!("{no_newline}\n$$$$\n")
    );
    assert!(hub_convert("not a mol", "sdf", "sdf", &HubOptions::default()).is_err());
    let options = HubOptions {
        max_input_bytes: 1,
        ..HubOptions::default()
    };
    assert!(matches!(
        hub_convert(mol, "sdf", "sdf", &options),
        Err(HubError::TooLarge { .. })
    ));
}

#[test]
fn same_sdf_conversion_retains_crlf_and_terminates_only_the_last_record() {
    let mol = include_str!("../../tests/fixtures/rdkit_sru_v2000.mol").replace('\n', "\r\n");
    let terminated = format!("{mol}$$$$\r\n\r\n");
    assert_eq!(
        hub_convert(&terminated, "sdf", "sdf", &HubOptions::default()).unwrap(),
        terminated
    );
    let two = format!("{mol}$$$$\r\n{mol}");
    let expected = format!("{two}$$$$\n");
    assert_eq!(
        hub_convert(&two, "sdf", "sdf", &HubOptions::default()).unwrap(),
        expected
    );
}

#[test]
fn sdf_3d_roundtrip_retains_explicit_zero_valence() {
    let input = include_str!("../../tests/data/mdff-openbabel-ions-integer.sdf");
    let out = hub_convert(input, "sdf", "sdf", &HubOptions::default()).unwrap();
    let first_atom = out.lines().nth(4).unwrap();
    assert_eq!(&first_atom[48..51], " 15", "{first_atom}");
    let mol = crate::SdfRecordReader::new(&out)
        .next()
        .unwrap()
        .unwrap()
        .mol;
    assert_eq!(mol.atom(chematic_core::AtomIdx(0)).charge, -1);
    assert_eq!(mol.implicit_hydrogen_count(chematic_core::AtomIdx(0)), 0);
}

#[test]
fn registry_is_sorted_and_unique() {
    let ids: Vec<&str> = HUB_FORMATS.iter().map(|f| f.id).collect();
    let mut sorted = ids.clone();
    sorted.sort_unstable();
    sorted.dedup();
    assert_eq!(ids, sorted);
    let mut names: Vec<String> = HUB_FORMATS
        .iter()
        .flat_map(|f| std::iter::once(f.id).chain(f.aliases.iter().copied()))
        .map(str::to_ascii_lowercase)
        .collect();
    let total = names.len();
    names.sort();
    names.dedup();
    assert_eq!(total, names.len(), "an alias is registered twice");
}

#[test]
fn xyz_to_sdf_perceives_bonds() {
    let sdf = hub_convert(WATER_XYZ, "xyz", "sdf", &HubOptions::default()).unwrap();
    let back = hub_read("sdf", &sdf, &HubOptions::default()).unwrap();
    let m = back[0].molecule.as_ref().unwrap();
    assert_eq!(m.atom_count(), 3);
    assert_eq!(m.bond_count(), 2);
    assert_eq!(back[0].title, "water");
}

#[test]
fn xyz_to_smiles() {
    let smi = hub_convert(WATER_XYZ, "xyz", "can", &HubOptions::default()).unwrap();
    assert_eq!(smi, "O\twater\n");
}

#[test]
fn benzene_kekule_from_coordinates() {
    let mut xyz = String::from("12\nbenzene\n");
    for k in 0..6 {
        let a = std::f64::consts::PI / 3.0 * k as f64;
        xyz.push_str(&format!(
            "C {:.4} {:.4} 0.0\n",
            1.39 * a.cos(),
            1.39 * a.sin()
        ));
        xyz.push_str(&format!(
            "H {:.4} {:.4} 0.0\n",
            2.47 * a.cos(),
            2.47 * a.sin()
        ));
    }
    let smi = hub_convert(&xyz, "xyz", "can", &HubOptions::default()).unwrap();
    assert_eq!(smi.split('\t').next().unwrap(), "c1ccccc1");
}

#[test]
fn heavy_atom_pdb_gets_implicit_hydrogens_but_xyz_does_not() {
    // Acetonitrile without hydrogens: C-C 1.46, C#N 1.16, linear.
    let xyz = "3\n\nC 0 0 0\nC 1.46 0 0\nN 2.62 0 0\n";
    let o = HubOptions::default();
    assert_eq!(
        hub_convert(xyz, "xyz", "can", &o).unwrap().trim(),
        "C([C])#N"
    );
    let mut heavy = hub_read("xyz", xyz, &o).unwrap();
    heavy[0].implicit_hydrogens = true;
    assert_eq!(hub_write("can", &heavy, &o).unwrap().trim(), "CC#N");
}

#[test]
fn smiles_to_sdf_gets_2d_layout() {
    let sdf = hub_convert("CCO ethanol\n", "smi", "sdf", &HubOptions::default()).unwrap();
    assert!(sdf.starts_with("ethanol\n"));
    let back = hub_read("mol", &sdf, &HubOptions::default()).unwrap();
    assert_eq!(back[0].molecule.as_ref().unwrap().atom_count(), 3);
    assert!(back[0].two_dimensional);
}

#[test]
fn three_d_only_writer_refuses_smiles() {
    let err = hub_convert("CCO\n", "smi", "xyz", &HubOptions::default()).unwrap_err();
    assert!(err.to_string().contains("no coordinates"), "{err}");
}

#[test]
fn unknown_and_direction_errors() {
    let o = HubOptions::default();
    assert!(matches!(
        hub_convert("", "nope", "xyz", &o),
        Err(HubError::UnknownFormat(_))
    ));
    assert!(matches!(
        hub_convert("", "xyz", "orca", &o),
        Err(HubError::NotWritable(_))
    ));
    assert!(matches!(
        hub_read("xyz", "", &o),
        Err(HubError::Read { .. }) | Err(HubError::Empty { .. })
    ));
}

#[test]
fn detection_by_name_and_content() {
    assert_eq!(hub_detect_format(Some("a/b/water.XYZ"), ""), Some("xyz"));
    assert_eq!(hub_detect_format(Some("coord"), ""), Some("tmol"));
    assert_eq!(hub_detect_format(Some("x.mol"), ""), Some("sdf"));
    assert_eq!(
        hub_detect_format(Some("job.log"), " Entering Gaussian System, Link 0=g16\n"),
        Some("g09")
    );
    assert_eq!(hub_detect_format(None, WATER_XYZ), Some("xyz"));
    assert_eq!(hub_detect_format(None, "@<TRIPOS>MOLECULE\n"), Some("mol2"));
}

#[test]
fn round_trips_between_coordinate_formats() {
    let o = HubOptions::default();
    for fmt in [
        "xyz", "tmol", "mop", "dmol", "fhiaims", "gjf", "exyz", "pdb", "mol2", "sdf", "cml",
        "cjson",
    ] {
        let text = hub_convert(WATER_XYZ, "xyz", fmt, &o).unwrap_or_else(|e| panic!("{fmt}: {e}"));
        let back = hub_read(fmt, &text, &o).unwrap_or_else(|e| panic!("{fmt}: {e}\n{text}"));
        assert_eq!(back.len(), 1, "{fmt}");
        assert_eq!(back[0].atomic_numbers, vec![8, 1, 1], "{fmt}");
        let p = back[0].positions.as_ref().unwrap();
        assert!((p[1][1] - 0.757).abs() < 1e-3, "{fmt}: {p:?}");
    }
}

#[test]
fn every_writable_format_round_trips_water() {
    let o = HubOptions::default();
    let skip_read_back = ["smi", "can", "inchi"];
    // FASTA holds only peptide and nucleic-acid chains; MDFF and VASP need a cell;
    // reaction formats need reaction components;
    // InChI output (and `k`, which compares InChIs) needs the native library.
    let native_inchi = cfg!(feature = "native-inchi");
    for f in HUB_FORMATS.iter().filter(|f| {
        f.write
            && ![
                "fasta", "mdff", "vasp", "fract", "lpmd", "rsmi", "rxn", "cmlr", "rinchi",
            ]
            .contains(&f.id)
            && (native_inchi || !(f.id.starts_with("inchi") || f.id == "k"))
    }) {
        let text =
            hub_convert(WATER_XYZ, "xyz", f.id, &o).unwrap_or_else(|e| panic!("{}: {e}", f.id));
        if !f.read || skip_read_back.contains(&f.id) {
            continue;
        }
        let back = hub_read(f.id, &text, &o).unwrap_or_else(|e| panic!("{}: {e}\n{text}", f.id));
        assert_eq!(back.len(), 1, "{}", f.id);
        let mut z = back[0].atomic_numbers.clone();
        z.sort_unstable();
        assert_eq!(z, vec![1, 1, 8], "{}", f.id);
        let can = hub_write("can", &back, &o).unwrap_or_else(|e| panic!("{}: {e}", f.id));
        assert!(can.starts_with("O"), "{}: {can}", f.id);
    }
}

#[test]
fn reads_mopac_and_psi4_outputs() {
    let o = HubOptions::default();
    let mopac = " ** MOPAC2012, James J. P. Stewart **\n          CHARGE ON SYSTEM =     0\n\n          CARTESIAN COORDINATES\n\n    NO.       ATOM         X         Y         Z\n\n     1         O        0.0000    0.0000    0.1170\n     2         H        0.0000    0.7570   -0.4670\n     3         H        0.0000   -0.7570   -0.4670\n\n";
    assert_eq!(hub_detect_format(Some("w.out"), mopac), Some("mopout"));
    assert_eq!(hub_convert(mopac, "mopout", "can", &o).unwrap(), "O\n");
    let psi4 = "    Geometry (in Bohr), charge = -1, multiplicity = 1:\n\n       Center              X                  Y                   Z               Mass\n    ------------   -----------------  -----------------  -----------------  -----------------\n         O            0.000000000000     0.000000000000     0.000000000000    15.994914619570\n         H            0.000000000000     0.000000000000     1.832000000000     1.007825032230\n\n";
    let s = hub_read("psi4", psi4, &o).unwrap();
    assert_eq!(s[0].atomic_numbers, vec![8, 1]);
    assert_eq!(s[0].charge, Some(-1));
    assert!((s[0].positions.as_ref().unwrap()[1][2] - 0.9694).abs() < 1e-3);
}

const AZIDE_XYZ: &str = "7\nazide\nC -0.8246 0.0414 0.1464\nN 0.4247 0.7975 0.1786\nN 1.4624 0.1153 0.1104\nN 2.4108 -0.5133 0.0478\nH -0.9181 -0.5228 -0.7874\nH -1.6691 0.7335 0.2118\nH -0.8860 -0.6516 0.9920\n";
const ISONITRILE_XYZ: &str = "6\nisonitrile\nC -0.4848 0.0077 -0.0107\nN 0.9405 -0.0150 0.0207\nC 2.1112 -0.0336 0.0465\nH -0.8504 -0.6938 -0.7655\nH -0.8820 -0.2792 0.9668\nH -0.8344 1.0138 -0.2579\n";
const METHYLPYRIDINIUM_XYZ: &str = "15\nmethylpyridinium\nC -2.1682 0.0963 0.0460\nN -0.6980 0.0303 0.0051\nC 0.0201 1.1735 -0.0829\nC 1.4094 1.1347 -0.1126\nC 2.0580 -0.0915 -0.0457\nC 1.3067 -1.2554 0.0527\nC -0.0806 -1.1711 0.0793\nH -2.5805 -0.8113 -0.4024\nH -2.4629 0.1813 1.0948\nH -2.5042 0.9657 -0.5251\nH -0.5258 2.1117 -0.1273\nH 1.9842 2.0556 -0.1858\nH 3.1462 -0.1398 -0.0673\nH 1.8004 -2.2233 0.1101\nH -0.7048 -2.0565 0.1610\n";
const ACETATE_XYZ: &str = "7\nacetate\nC -0.6360 -0.0778 -0.0011\nC 0.8723 0.1001 0.0008\nO 1.5408 -0.9635 -0.1223\nO 1.2646 1.2942 0.1258\nH -1.0540 0.2927 0.9397\nH -0.9133 -1.1305 -0.1121\nH -1.0745 0.4847 -0.8308\n";

fn xyz_smiles(xyz: &str, charge: Option<i32>) -> String {
    let o = HubOptions::default();
    let mut s = hub_read("xyz", xyz, &o).unwrap();
    if charge.is_some() {
        s[0].charge = charge;
    }
    hub_write("can", &s, &o)
        .unwrap()
        .split('\t')
        .next()
        .unwrap()
        .to_string()
}

fn can(smiles: &str) -> String {
    chematic_smiles::canonical_smiles(&chematic_smiles::parse(smiles).unwrap())
}

#[test]
fn azide_and_isonitrile_get_charge_separated_centres() {
    assert_eq!(xyz_smiles(AZIDE_XYZ, None), can("CN=[N+]=[N-]"));
    assert_eq!(xyz_smiles(ISONITRILE_XYZ, None), can("[C-]#[N+]C"));
}

#[test]
fn stated_positive_charge_makes_pyridinium() {
    // Without a charge the ring is left with a radical.
    assert_ne!(xyz_smiles(METHYLPYRIDINIUM_XYZ, None), can("C[n+]1ccccc1"));
    assert_eq!(
        xyz_smiles(METHYLPYRIDINIUM_XYZ, Some(1)),
        can("C[n+]1ccccc1")
    );
}

#[test]
fn xyz_glycine_preserves_both_formal_charges_in_sdf() {
    // All ten atoms of zwitterionic glycine, including the five hydrogens.
    const XYZ: &str = "10
glycine
N     -1.038110   -0.320117   -0.325997
C     -0.026916    0.487308    0.353678
C      1.347777   -0.025484    0.053715
O      1.975882    0.397368   -0.952198
O      1.913875   -1.007712    0.856276
H     -0.980765   -1.313610   -0.003109
H     -1.986489    0.056196   -0.097470
H     -0.896331   -0.275672   -1.361595
H     -0.110032    1.546847    0.024813
H     -0.198892    0.454875    1.451888
";
    let options = HubOptions::default();
    for (comment, oxygen_charge) in [("glycine", -1), ("glycine charge=1", 0)] {
        let input = XYZ.replace("glycine", comment);
        let sdf = hub_convert(&input, "xyz", "sdf", &options).unwrap();
        let records = hub_read("sdf", &sdf, &options).unwrap();
        let molecule = records[0].molecule.as_ref().unwrap();
        assert_eq!(molecule.atom_count(), 10);
        assert_eq!(molecule.atom(chematic_core::AtomIdx(0)).charge, 1);
        let oxygen_charges: Vec<_> = molecule
            .atoms()
            .filter(|(_, atom)| atom.element == chematic_core::Element::O)
            .map(|(_, atom)| atom.charge)
            .collect();
        assert_eq!(oxygen_charges.iter().copied().sum::<i8>(), oxygen_charge);
    }
    // An isolated carboxyl radical still requires an explicit charge.
    assert_ne!(xyz_smiles(ACETATE_XYZ, None), can("CC(=O)[O-]"));
}

#[test]
fn xyz_comment_charge_key_is_read() {
    let with_key = ACETATE_XYZ.replace("\nacetate\n", "\nacetate charge=-1\n");
    let s = hub_read("xyz", &with_key, &HubOptions::default()).unwrap();
    assert_eq!(s[0].charge, Some(-1));
    assert_eq!(xyz_smiles(&with_key, None), can("CC(=O)[O-]"));
    let plain = hub_read("xyz", ACETATE_XYZ, &HubOptions::default()).unwrap();
    assert_eq!(plain[0].charge, None);
    let mol2 =
        METHYLPYRIDINIUM_XYZ.replace("\nmethylpyridinium\n", "\nPyridinium \"total_charge=1\"\n");
    assert_eq!(xyz_smiles(&mol2, None), can("C[n+]1ccccc1"));
}
