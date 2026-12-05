use chematic_smiles::{RdkitSmilesError, parse, rdkit_mol_block_2d};

#[test]
fn mol_block_refuses_partial_conjugated_stereo_that_would_be_invented() {
    for input in [r"F/C=C/C=CF", r"C/C=C/C=CC"] {
        let error = rdkit_mol_block_2d(&parse(input).unwrap()).unwrap_err();
        assert!(matches!(&error, RdkitSmilesError::Unsupported(_)));
        assert!(
            error.to_string().contains(
                "an unspecified double bond next to directed bonds would read back with stereo"
            ),
            "{input}: {error}"
        );
    }
    assert!(rdkit_mol_block_2d(&parse(r"F/C=C/C=C/F").unwrap()).is_ok());
}

#[test]
fn unspecified_double_bond_next_to_dative_is_crossed() {
    let mol = parse("C=COC(=O)n1c([S+]([O-])CC2=NC=CC(SCC)=C->2C)nc2ccccc21").unwrap();
    let block = rdkit_mol_block_2d(&mol).unwrap();
    assert!(block.contains("M  V30 18 2 15 19 CFG=2\n"));
}
