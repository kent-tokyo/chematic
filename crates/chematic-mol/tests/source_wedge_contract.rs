//! A crowded centre the writers cannot re-wedge keeps the wedge the source
//! file drew, so converting a MOL file does not lose it.
use chematic_mol::{HubOptions, hub_convert, parse_mol};
use chematic_smiles::parse;
use chematic_smiles::rdkit::rdkit_smiles;

const CAGE: &str = r#"
     RDKit          2D

 23 27  0  0  0  0  0  0  0  0999 V2000
   -1.2933   -3.9566    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.9387   -2.4991    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.1870   -1.6674    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.6086   -0.2278    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
   -3.9824    0.3745    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -5.3797   -0.1710    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
   -3.3801    1.7482    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.4840    1.0814    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.8795    1.0605    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0739    0.3622    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.9280    0.2121    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.4226    0.3402    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    4.1974    1.6245    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    4.0062   -1.0416    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.8724   -2.0237    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5880   -1.2489    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.5522   -2.3338    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0124    0.0513    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.9789    1.0055    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    0.7956    1.4565    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.3739    2.8960    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.6619    1.8111    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.0063    1.1459    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  2  1  1  6
  2  3  1  0
  3  4  1  0
  4  5  1  0
  5  6  2  0
  5  7  1  0
  7  8  1  1
  8  9  1  0
  9 10  1  0
 10 11  2  3
 11 12  1  0
 12 13  2  0
 12 14  1  0
 14 15  1  0
 15 16  1  0
 16 17  1  0
 16 18  1  6
 18 19  2  0
 18 20  1  0
 20 21  1  0
 21 22  1  0
 22 23  1  0
 17  2  1  0
 22 20  1  0
 23  4  1  0
 23  7  1  0
 16 11  1  0
M  END"#;

#[test]
fn crowded_centre_keeps_its_wedge_in_every_writer() {
    let rdkit =
        |mol: &chematic_core::Molecule| rdkit_smiles(mol, &Default::default()).expect("rdkit");
    let expected =
        rdkit(&parse("C[C@@H]1CN2C(=O)[C@H]3CCC=C4C(=O)CC[C@]4(C1)C(=O)C1CC1C32").expect("smiles"));
    let options = HubOptions::default();
    for format in ["mrv", "cdxml", "ket"] {
        let written = hub_convert(CAGE, "mol", format, &options).expect(format);
        let smiles = hub_convert(&written, format, "smi", &options).expect(format);
        let back = parse(smiles.split_whitespace().next().unwrap_or("")).expect("smiles");
        assert_eq!(rdkit(&back), expected, "{format}");
    }
    assert_eq!(rdkit(&parse_mol(CAGE).expect("molfile").0), expected);
}
