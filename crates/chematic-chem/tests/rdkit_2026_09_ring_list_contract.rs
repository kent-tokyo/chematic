//! RDKit 2026.09 stores RingDecomposerLib's relevant cycles as its ring
//! information. Ring-class counts and MQN read that list, so a ring system
//! with equally short alternative paths counts every relevant cycle.
//! Expected values: RDKit 2026.09.3 (`rdMolDescriptors`).

use chematic_chem::{
    mqn, num_aliphatic_heterocycles, num_aliphatic_rings, rdkit_aromatic_ring_count,
    rdkit_num_rings,
};

/// A bis-quinolinium macrocycle: the two 30-membered paths through the
/// para-phenylene linkers have equally short alternatives.
const BIS_QUINOLINIUM: &str =
    "c1ccc2c(c1)c1cc[n+]2Cc2ccc(cc2)-c2ccc(cc2)C[n+]2ccc(c3ccccc32)NCCCCCCCCCCN1";

#[test]
fn ring_classes_count_every_relevant_cycle() {
    let m = chematic_smiles::parse(BIS_QUINOLINIUM).unwrap();
    assert_eq!(rdkit_num_rings(&m), 22);
    assert_eq!(rdkit_aromatic_ring_count(&m), 6);
    assert_eq!(num_aliphatic_rings(&m), 16);
    assert_eq!(num_aliphatic_heterocycles(&m), 16);
    // MQN 40-42: rings of size 3..10 not counted here; the last three are
    // the ring-membership counts over RDKit's ring list.
    assert_eq!(&mqn(&m)[39..], &[16, 38, 42]);
}

#[test]
fn simple_ring_systems_keep_the_symmetrized_sssr() {
    // Below eleven ring atoms the legacy symmetrized SSSR and the relevant
    // cycles coincide (cubane keeps its six faces).
    let cubane = chematic_smiles::parse("C12C3C4C1C5C2C3C45").unwrap();
    assert_eq!(rdkit_num_rings(&cubane), 6);
    assert_eq!(num_aliphatic_rings(&cubane), 6);
    let naphthalene = chematic_smiles::parse("c1ccc2ccccc2c1").unwrap();
    assert_eq!(rdkit_aromatic_ring_count(&naphthalene), 2);
    assert_eq!(num_aliphatic_rings(&naphthalene), 0);
}
