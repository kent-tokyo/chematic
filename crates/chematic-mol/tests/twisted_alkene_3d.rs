//! A double bond of a distorted crystal structure (PDB ligand MVH in 4TUN,
//! CC0): one substituent sticks 80 degrees out of the alkene plane. The E/Z
//! reading must not depend on whether that substituent comes first.

const PERMUTED: &str = r"

  referee         3D

 13 12  0  0  1  0  0  0  0  0999 V2000
   -7.5640   14.8480    0.5090 O   0  0  0  0  0  0  0  0  0  0  0  0
   -6.5130   13.8940    3.3750 C   0  0  0  0  0  0  0  0  0  0  0  0
   -4.4970   17.1650    5.3780 O   0  0  0  0  0  0  0  0  0  0  0  0
   -3.6140   17.6260    6.3840 C   0  0  0  0  0  0  0  0  0  0  0  0
   -8.6280   16.8760    0.5550 N   0  0  0  0  0  0  0  0  0  0  0  0
   -6.0620   15.2890    2.8990 C   0  0  0  0  0  0  0  0  0  0  0  0
   -3.9500   16.0450    4.2510 P   0  0  0  0  0  0  0  0  0  0  0  0
   -7.2600   16.1590    2.4700 C   0  0  0  0  0  0  0  0  0  0  0  0
   -9.2560   16.7680   -0.7590 C   0  0  0  0  0  0  0  0  0  0  0  0
   -5.5010   15.9420    4.0220 O   0  0  0  0  0  0  0  0  0  0  0  0
   -4.3050   14.5320    4.6260 O   0  0  0  0  0  0  0  0  0  0  0  0
   -3.9680   16.4930    2.8170 O   0  0  0  0  0  0  0  0  0  0  0  0
   -7.8280   15.8930    1.0650 C   0  0  0  0  0  0  0  0  0  0  0  0
  1 13  2  0
  2  6  1  0
  3  4  1  0
  3  7  1  0
  5  9  1  0
  5 13  1  0
  6  8  2  0
  6 10  1  0
  7 10  1  0
  7 11  1  0
  7 12  2  0
  8 13  1  0
M  END
";

#[test]
fn twisted_alkene_keeps_its_geometry() {
    let (mol, _) = chematic_mol::parse_mol(&PERMUTED[1..]).unwrap();
    let smiles = chematic_smiles::canonical_smiles(&mol);
    assert!(smiles.contains('/') || smiles.contains('\\'), "{smiles}");
}
