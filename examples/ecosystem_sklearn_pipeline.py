"""chematic features inside a scikit-learn Pipeline, with rows kept aligned.

    pip install chematic scikit-learn numpy
    python examples/ecosystem_sklearn_pipeline.py
"""

import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import cross_val_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import FunctionTransformer

import chematic


def morgan(smiles):
    """RDKit-compatible Morgan bits (radius 2, 2048), one row per SMILES."""
    mols = chematic.bulk.parse(list(smiles))
    return np.stack([m.rdkit_ecfp4_numpy() for m in mols])


acids = ["CC(=O)O", "CCC(=O)O", "CCCC(=O)O", "OC(=O)c1ccccc1", "CC(C)C(=O)O", "OC(=O)CC(=O)O"]
amines = ["CCN", "CCCN", "CCCCN", "Nc1ccccc1", "CC(C)N", "NCCN"]
smiles = acids + ["not a smiles"] + amines
target = np.array([1] * len(acids) + [0] + [0] * len(amines))

# Drop unreadable rows from the inputs and the target together.
valid = np.array([m is not None for m in chematic.bulk.parse(smiles)])
x, y = np.array(smiles)[valid], target[valid]

model = make_pipeline(
    FunctionTransformer(morgan, validate=False),
    RandomForestClassifier(n_estimators=100, random_state=0),
)
scores = cross_val_score(model, x, y, cv=3)
model.fit(x, y)
print(f"rows: {len(smiles)} read: {valid.sum()} accuracy: {scores.mean():.2f}")
print(model.predict(["CCCCCC(=O)O", "CCCCCCN"]))
assert valid.sum() == len(smiles) - 1
