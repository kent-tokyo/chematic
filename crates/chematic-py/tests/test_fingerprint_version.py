import pytest

import chematic


def test_versions_tell_changed_fingerprints_apart():
    assert chematic.fingerprint_version("rdkit_ecfp4") == 0x0001_0309
    for name in ("ecfp4", "ecfp4_chiral", "mhfp", "layered_fp", "erg"):
        assert chematic.fingerprint_version(name) == 0x0001_0401
    with pytest.raises(ValueError):
        chematic.fingerprint_version("unknown")


def test_kekule_and_aromatic_spellings_share_their_bits():
    kekule = chematic.from_smiles("OC1=CC=CC=C1")
    aromatic = chematic.from_smiles("Oc1ccccc1")
    block = chematic.from_mol_block(aromatic.to_mol_block())
    for mol in (kekule, block):
        assert mol.ecfp4() == aromatic.ecfp4()
        mcs = chematic.find_mcs([mol, aromatic])
        assert mcs.smiles == chematic.find_mcs([aromatic, aromatic]).smiles
