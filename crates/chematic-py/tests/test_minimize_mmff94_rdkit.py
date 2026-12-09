"""Python minimize_mmff94 uses the RDKit-compatible MMFF94 optimizer."""

import chematic


def test_minimize_mmff94_is_rdkit_mmff_optimize():
    mh = chematic.from_smiles("CC(=O)Nc1ccc(O)cc1").add_hydrogens()
    start = mh.rdkit_embed_multiple_confs(1, random_seed=7)[0]
    out = mh.minimize_mmff94(start)
    status, energy, expected = mh.rdkit_mmff_optimize(start, max_iters=200)
    assert out == [list(p) for p in expected]
    # Untyped by MMFF94 (boron): the generic minimizer still returns coordinates.
    mb = chematic.from_smiles("OB(O)c1ccccc1").add_hydrogens()
    coords = mb.rdkit_embed_multiple_confs(1, random_seed=7)[0]
    assert len(mb.minimize_mmff94(coords)) == mb.atom_count
