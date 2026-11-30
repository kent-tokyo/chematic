"""chematic.SaltRemover: RDKit SaltRemover semantics plus removed-fragment counts."""
import pytest

import chematic


def test_default_list_matches_rdkit_salts_txt():
    remover = chematic.SaltRemover()
    assert len(remover) == 15
    assert remover.salts[0] == ("[Cl,Br,I]", "")
    assert remover.salts[-1] == ("C1CCCCC1[NH]C1CCCCC1", "Dicylcohexylammonium")


def test_strip_with_counts():
    remover = chematic.SaltRemover(defn_data="[Cl,Br]")
    mol, deleted = remover.strip_mol_with_deleted(chematic.from_smiles("CN(C)C.Cl.Cl.Br"))
    assert mol.smiles == chematic.from_smiles("CN(C)C").smiles
    assert deleted == [
        {"smarts": "[Cl,Br]", "label": "", "count": 3, "fragments": [("Br", 1), ("Cl", 2)]}
    ]


def test_dont_remove_everything():
    remover = chematic.SaltRemover()
    mol = chematic.from_smiles("CC(=O)O.[Na]")
    assert remover.strip_mol(mol).atom_count == 0
    assert remover.strip_mol(mol, dont_remove_everything=True).atom_count == 4
    assert remover.strip_mol(chematic.from_smiles("Cl.Cl"), True).atom_count == 2


def test_invalid_definition():
    with pytest.raises(ValueError):
        chematic.SaltRemover(defn_data="[Cl,fail]")
