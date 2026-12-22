//! Arsenic stereo and the P=N configuration next to P=S, read from molblocks.

use chematic_smiles::{canonical_smiles, parse};

// MOL blocks written by RDKit 2026.09 from the SMILES named above each one.
/// `C[As@](CC)c1ccccc1`
const ARSINE_V2000: &str = r#"
     RDKit          2D

 10 10  0  0  0  0  0  0  0  0999 V2000
    1.9660   -1.7051    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.3951   -0.3180    0.0000 As  0  0  0  0  0  3  0  0  0  0  0  0
    2.3110    0.8699    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.7977    0.6707    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.0916   -0.1188    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.6624    1.2683    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.1491    1.4676    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -3.0650    0.2796    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.4942   -1.1075    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0075   -1.3067    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  2  1  1  1
  2  3  1  0
  3  4  1  0
  2  5  1  0
  5  6  2  0
  6  7  1  0
  7  8  2  0
  8  9  1  0
  9 10  2  0
 10  5  1  0
M  END
"#;
/// `C[As@](CC)c1ccccc1`
const ARSINE_V3000: &str = r#"
     RDKit          2D

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 10 10 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 1.965954 -1.705147 0.000000 0
M  V30 2 As 1.395124 -0.318008 0.000000 0 VAL=3
M  V30 3 C 2.311006 0.869914 0.000000 0
M  V30 4 C 3.797718 0.670698 0.000000 0
M  V30 5 C -0.091588 -0.118792 0.000000 0
M  V30 6 C -0.662418 1.268346 0.000000 0
M  V30 7 C -2.149130 1.467562 0.000000 0
M  V30 8 C -3.065012 0.279640 0.000000 0
M  V30 9 C -2.494183 -1.107499 0.000000 0
M  V30 10 C -1.007470 -1.306715 0.000000 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 2 1 CFG=1
M  V30 2 1 2 3
M  V30 3 1 3 4
M  V30 4 1 2 5
M  V30 5 2 5 6
M  V30 6 1 6 7
M  V30 7 2 7 8
M  V30 8 1 8 9
M  V30 9 2 9 10
M  V30 10 1 10 5
M  V30 END BOND
M  V30 END CTAB
M  END
"#;
/// `C[As@@](CC)c1ccccc1`
const ARSINE_ENANTIOMER_V2000: &str = r#"
     RDKit          2D

 10 10  0  0  0  0  0  0  0  0999 V2000
    1.9660   -1.7051    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.3951   -0.3180    0.0000 As  0  0  0  0  0  3  0  0  0  0  0  0
    2.3110    0.8699    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.7977    0.6707    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.0916   -0.1188    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.6624    1.2683    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.1491    1.4676    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -3.0650    0.2796    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.4942   -1.1075    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0075   -1.3067    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  2  1  1  6
  2  3  1  0
  3  4  1  0
  2  5  1  0
  5  6  2  0
  6  7  1  0
  7  8  2  0
  8  9  1  0
  9 10  2  0
 10  5  1  0
M  END
"#;
/// `C[As@@](CC)c1ccccc1`
const ARSINE_ENANTIOMER_V3000: &str = r#"
     RDKit          2D

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 10 10 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 1.965954 -1.705147 0.000000 0
M  V30 2 As 1.395124 -0.318008 0.000000 0 VAL=3
M  V30 3 C 2.311006 0.869914 0.000000 0
M  V30 4 C 3.797718 0.670698 0.000000 0
M  V30 5 C -0.091588 -0.118792 0.000000 0
M  V30 6 C -0.662418 1.268346 0.000000 0
M  V30 7 C -2.149130 1.467562 0.000000 0
M  V30 8 C -3.065012 0.279640 0.000000 0
M  V30 9 C -2.494183 -1.107499 0.000000 0
M  V30 10 C -1.007470 -1.306715 0.000000 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 2 1 CFG=3
M  V30 2 1 2 3
M  V30 3 1 3 4
M  V30 4 1 2 5
M  V30 5 2 5 6
M  V30 6 1 6 7
M  V30 7 2 7 8
M  V30 8 1 8 9
M  V30 9 2 9 10
M  V30 10 1 10 5
M  V30 END BOND
M  V30 END CTAB
M  END
"#;
/// `S=P(=N\C)/C`
const PHOSPHINIMIDE_V2000: &str = r#"
     RDKit          2D

  5  4  0  0  0  0  0  0  0  0999 V2000
    0.5196    1.5000    0.0000 S   0  0  0  0  0  0  0  0  0  0  0  0
    0.5196    0.0000    0.0000 P   0  0  0  0  0  0  0  0  0  0  0  0
   -0.7794   -0.7500    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
   -2.0785   -0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.8187   -0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  2  0
  2  3  2  0
  3  4  1  0
  2  5  1  0
M  END
"#;
/// `S=P(=N\C)/C`
const PHOSPHINIMIDE_V3000: &str = r#"
     RDKit          2D

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 5 4 0 0 0
M  V30 BEGIN ATOM
M  V30 1 S 0.519615 1.500000 0.000000 0
M  V30 2 P 0.519615 0.000000 0.000000 0
M  V30 3 N -0.779423 -0.750000 0.000000 0
M  V30 4 C -2.078461 -0.000000 0.000000 0
M  V30 5 C 1.818653 -0.750000 0.000000 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 2 1 2
M  V30 2 2 2 3
M  V30 3 1 3 4
M  V30 4 1 2 5
M  V30 END BOND
M  V30 END CTAB
M  END
"#;

fn aromatic(molecule: &chematic_core::Molecule) -> String {
    canonical_smiles(&chematic_perception::apply_aromaticity(molecule))
}

fn read_v2000(block: &str) -> String {
    aromatic(&chematic_mol::parse_mol(block).unwrap().0)
}

fn read_v3000(block: &str) -> String {
    aromatic(&chematic_mol::parse_mol_v3000(block).unwrap().0)
}

fn canonical(smiles: &str) -> String {
    aromatic(&parse(smiles).unwrap())
}

/// The expected strings are what RDKit reads from the same blocks, checked
/// with its canonical SMILES.
#[test]
fn rdkit_molblocks_keep_arsine_and_phosphinimide_stereo() {
    for (v2000, v3000, smiles) in [
        (ARSINE_V2000, ARSINE_V3000, "[As@](C)(CC)c1ccccc1"),
        (
            ARSINE_ENANTIOMER_V2000,
            ARSINE_ENANTIOMER_V3000,
            "[As@@](C)(CC)c1ccccc1",
        ),
        (PHOSPHINIMIDE_V2000, PHOSPHINIMIDE_V3000, "C/N=P(/C)=S"),
    ] {
        assert_eq!(read_v2000(v2000), canonical(smiles), "V2000 {smiles}");
        assert_eq!(read_v3000(v3000), canonical(smiles), "V3000 {smiles}");
    }
}
