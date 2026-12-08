"""Failed embeddings must not become force-field errors in the 3D driver."""
import unittest
from unittest.mock import patch, Mock

from scripts.benchmarks.bench_published_3d_unseen import worker


class EmptyEmbeddingTests(unittest.TestCase):
    def test_rdkit_empty_embedding_does_not_call_optimizer(self):
        from rdkit.Chem import AllChem

        with patch.object(AllChem, "EmbedMultipleConfs", return_value=[]), \
             patch.object(AllChem, "MMFFOptimizeMoleculeConfs") as optimize:
            result = worker("rdkit", {"smiles": "CCO", "confs": 2})
        self.assertEqual(result["embedded"], [])
        optimize.assert_not_called()

    def test_chematic_empty_embedding_does_not_call_optimizer(self):
        import chematic

        molecule = Mock()
        molecule.add_hydrogens.return_value = molecule
        molecule.rdkit_embed_multiple_confs.return_value = []
        with patch.object(chematic, "from_smiles", return_value=molecule):
            result = worker("chematic", {"smiles": "CCO", "confs": 2})
        self.assertEqual(result["embedded"], [])
        molecule.rdkit_mmff_optimize.assert_not_called()
        molecule.rdkit_uff_optimize.assert_not_called()


if __name__ == "__main__":
    unittest.main()
