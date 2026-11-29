use chematic_smiles::{parse, rdkit_mol_block, rdkit_pdb_block};

#[test]
fn quadruple_bonds_use_rdkit_writer_codes() {
    let mol = parse("[Cr]$[Cr]").unwrap();
    let block = rdkit_mol_block(&mol).unwrap();
    assert_eq!(block.bonds.len(), 1);
    assert_eq!(block.bonds[0].bond_type, 0);
    let pdb = rdkit_pdb_block(&mol, None).unwrap();
    assert!(pdb.contains("CONECT    1    2    2    2    2"), "{pdb}");
}
