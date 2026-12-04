"""ReactionTemplateSet: many reaction templates against many molecules."""

import pytest

import chematic

TEMPLATES = [
    "[C:1](=[O:2])[OH].[N;H2:3]>>[C:1](=[O:2])[N:3]",
    "[c:1][Br].[c:2]B(O)O>>[c:1][c:2]",
    "[C@H:1]([OH:2])([CH3:3])[CH2:4]>>[C:1]([O:2])([C:3])[C:4]",
    "[#7:1][#6:2]=[#8:3]>>[#7:1].[#6:2]=[#8:3]",
]
SMILES = ["CC(=O)O", "CCN", "Brc1ccccc1", "C[C@@H](O)CC", "CC(=O)NC", "OB(O)c1ccccc1"]


def test_reactant_slots_and_pool():
    s = chematic.ReactionTemplateSet(TEMPLATES)
    assert len(s) == 4
    assert s.num_reactant_templates(1) == 2
    mols = [chematic.from_smiles(x) for x in SMILES]
    assert s.get_reactant_slots(mols[0]) == [(0, 0)]
    assert s.get_reactant_of(mols[4]) == [3]
    assert s.get_reactant_slots_many(mols, n_threads=2) == [
        s.get_reactant_slots(m) for m in mols
    ]
    assert s.get_reactant_slots_smiles(SMILES + ["not a smiles"])[-1] is None
    pool = dict(s.get_applicable_to_pool(mols))
    assert pool[0] == [[0], [1]]
    assert pool[1] == [[2], [5]]
    assert 3 in pool


def test_profiles_and_errors():
    mol = chematic.from_smiles("C[C@@H](O)CC")
    native = chematic.ReactionTemplateSet(TEMPLATES, profile="native")
    rdkit = chematic.ReactionTemplateSet(TEMPLATES, profile="rdkit")
    assert 2 in rdkit.get_reactant_of(mol)
    assert isinstance(native.get_reactant_of(mol), list)
    with pytest.raises(ValueError):
        chematic.ReactionTemplateSet(TEMPLATES, profile="other")
    with pytest.raises(ValueError):
        chematic.ReactionTemplateSet(["[C:1"])


def test_matches_rdkit_is_molecule_reactant():
    Chem = pytest.importorskip("rdkit.Chem")
    from rdkit.Chem import rdChemReactions

    s = chematic.ReactionTemplateSet(TEMPLATES, profile="rdkit")
    rxns = [rdChemReactions.ReactionFromSmarts(t) for t in TEMPLATES]
    for r in rxns:
        r.Initialize()
    for smi in SMILES:
        rd = Chem.MolFromSmiles(smi)
        want = [
            (t, k)
            for t, r in enumerate(rxns)
            for k in range(r.GetNumReactantTemplates())
            if rd.HasSubstructMatch(r.GetReactantTemplate(k), r.GetSubstructParams())
        ]
        assert s.get_reactant_slots(chematic.from_smiles(smi)) == want, smi
