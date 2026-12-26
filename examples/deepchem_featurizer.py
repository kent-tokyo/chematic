"""Use chematic as a DeepChem featurizer.

    pip install "deepchem>=2.8" chematic   # DeepChem 2.8 supports Python 3.11
    python examples/deepchem_featurizer.py
"""

import deepchem as dc
import numpy as np

import chematic


class ChematicMorgan(dc.feat.Featurizer):
    """RDKit-compatible Morgan bits (radius 2, 2048) computed by chematic."""

    def _featurize(self, datapoint, **kwargs):
        return chematic.from_smiles(datapoint).rdkit_ecfp4_numpy()


smiles = ["CCO", "not a smiles", "c1ccccc1O", "CC(=O)O"]
target = np.array([0.1, 0.2, 0.3, 0.4])

# A featurizer that raises on one row would return ragged output, so select
# the readable rows first and apply the same mask to the target.
valid = np.array([m is not None for m in chematic.bulk.parse(smiles)])
ids = np.array(smiles)[valid]
dataset = dc.data.NumpyDataset(X=ChematicMorgan().featurize(ids), y=target[valid], ids=ids)

print(dataset.X.shape, dataset.y.shape)
reference = dc.feat.CircularFingerprint(size=2048, radius=2).featurize(ids)
print("same bits as DeepChem's RDKit featurizer:", bool((dataset.X == reference).all()))
assert dataset.X.shape == (3, 2048)
