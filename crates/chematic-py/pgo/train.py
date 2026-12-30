"""Training run for the profile-guided build of the Linux wheels.

``maturin build --pgo`` installs an instrumented wheel and runs this file (see
``pgo-command`` in pyproject.toml). It needs only chematic and reads molecules
from the repository. The release builds skip numpy (see uv-overrides.txt), so a
stand-in lets chematic be imported; nothing here returns an array. It exercises the paths people run in volume:
SMILES reading and writing, fingerprints, descriptors, SDF and 3D embedding.
"""

from pathlib import Path
import sys
import tempfile
from unittest.mock import MagicMock

try:
    import numpy  # noqa: F401
except ImportError:
    sys.modules["numpy"] = MagicMock()

import chematic

ROOT = Path(__file__).resolve().parents[3]
CORPUS = ROOT / "scripts/fixtures/chembl_accuracy_corpus_4999.smi"


def main() -> None:
    lines = CORPUS.read_text(encoding="utf-8").splitlines()
    smiles = [line.split()[0] for line in lines if line.strip() and not line.startswith("#")]
    molecules = [chematic.from_smiles(s) for s in smiles]
    for mol in molecules:
        mol.smiles
        mol.ecfp4()
        mol.maccs()
        mol.descriptors()
        try:
            mol.rdkit_smiles
            mol.rdkit_ecfp4()
        except ValueError:
            pass  # a molecule the RDKit-compatible path refuses

    with tempfile.TemporaryDirectory() as directory:
        sdf = Path(directory) / "train.sdf"
        sdf.write_text("".join(m.to_mol_block() + "$$$$\n" for m in molecules), encoding="utf-8")
        for _ in range(3):
            read = sum(1 for _ in chematic.iter_sdf(str(sdf)))
        assert read == len(molecules), (read, len(molecules))

    for text in [s for s in smiles if len(s) < 60][:40]:
        try:
            chematic.from_smiles(text).add_hydrogens().rdkit_embed(random_seed=42)
        except ValueError:
            pass


if __name__ == "__main__":
    main()
