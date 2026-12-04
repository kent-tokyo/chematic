import chematic


def test_bridgehead_nitrogen_cip_survives_smiles_writes():
    smiles = 'Cn1cc(C2=NC[C@@]3(C[N@@]4CC[C@@H]3C4)O2)c2ccccc21'
    for text, expected in [(smiles, 'S'), (smiles.replace('[N@@]', '[N@]'), 'R')]:
        mol = chematic.from_smiles(text)
        assert {row['atom_idx']: row['descriptor'] for row in mol.cip_stereo()}[9] == expected
        for source in (mol, mol.rdkit_parsed()):
            for seed in range(1, 33):
                result = chematic.from_smiles(source.random_smiles(seed))
                nitrogen_labels = [row['descriptor'] for row in result.cip_stereo()
                                   if result.atom_table[row['atom_idx']][1] == 7]
                assert nitrogen_labels == [expected]


def test_unrelated_edit_preserves_bridgehead_nitrogen():
    smiles = 'Cn1cc(C2=NC[C@@]3(C[N@@]4CC[C@@H]3C4)O2)c2ccccc21.C.C'
    source = chematic.from_smiles(smiles)
    editable = chematic.RWMol(source)
    editable.RemoveAtom(len(source.atom_table) - 1)
    editable.RemoveAtom(len(source.atom_table) - 2)
    result = editable.GetMol()
    for molecule in (result, result.rdkit_parsed()):
        assert {row['atom_idx']: row['descriptor'] for row in molecule.cip_stereo()}[9] == 'S'


def test_nitrogen_with_h_keeps_label_when_hydrogens_are_expanded():
    for smiles, expected in [('[N@H]1C(F)C1Cl', 'S'), ('[N@@H]1C(F)C1Cl', 'R')]:
        mol = chematic.from_smiles(smiles)
        with_h = mol.add_hydrogens()
        for graph in (mol, with_h, with_h.remove_hydrogens()):
            assert {row['atom_idx']: row['descriptor'] for row in graph.cip_stereo()}[0] == expected
