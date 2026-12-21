"""The optional triangle representation does not change the RDKit default."""
import chematic


def test_triangle_torsions_are_invariant_to_equivalent_smiles():
    first = chematic.from_smiles("CN1CC1")
    second = chematic.from_smiles("C1CN1C")
    assert first.invariant_torsion_sparse_counts() == second.invariant_torsion_sparse_counts()
    assert first.rdkit_torsion_sparse_counts() != second.rdkit_torsion_sparse_counts()


def test_non_triangle_torsions_keep_existing_codes():
    molecule = chematic.from_smiles("CCCCO")
    assert molecule.invariant_torsion_sparse_counts() == molecule.rdkit_torsion_sparse_counts()
